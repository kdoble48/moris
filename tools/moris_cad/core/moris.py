"""Run Moris on an input file and record the outcome in ``run.json``."""

from __future__ import annotations

import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import time
import uuid
import xml.etree.ElementTree as ElementTree
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from .design import write_text_atomic

LOG_NAME = "moris.log"
RUN_NAME = "run.json"
MESHGEN_ROOT = "MeshGenerationParameterList"

NOT_FOUND, TIMED_OUT = 127, 124  # the shell's exit codes for the same events

# mesh.exo, mesh.e, mesh.exo.4.0 (one file per process) and mesh.exo.e-s.0012 (step 12)
_EXODUS = re.compile(r"\.(exo|e)(\.\d+\.\d+)?$|\.e-s\.\d+(\.\d+\.\d+)?$")
_ITERATION = re.compile(r"\.e-s\.(\d+)")


def run_moris(
    xml: str | os.PathLike,
    workdir: str | os.PathLike,
    *,
    command: list[str] | None = None,
    docker_image: str | None = None,
    meshgen: bool | None = None,
    timeout: float | None = None,
    options: Sequence[str] = (),
) -> dict[str, Any]:
    """Run Moris on ``xml`` inside ``workdir`` and return what was written to ``run.json``.

    ``xml`` can also be a compiled input, a shared object (``.so``). It has to be in ``workdir`` already, with
    everything it reads.

    Failures of the run itself, including a missing executable and a timeout, are reported in
    the result and do not raise. A bad input file does raise. The console output goes to
    ``moris.log``.

    ``command`` is the executable with any leading arguments, by default ``MORIS_BIN`` or
    ``moris``. ``docker_image``, by default ``MORIS_DOCKER_IMAGE``, runs ``command`` in a
    container instead, with only ``workdir`` mounted. ``meshgen`` is detected from the file.
    ``options`` go before the input file, such as ``--check-geometry``.

    What Moris itself reports in ``run.json``, such as its criteria and design variables, is kept.
    """
    xml, workdir = Path(xml).resolve(), Path(workdir).resolve()
    compiled = xml.suffix == ".so"
    if compiled and not (xml.is_file() and xml.parent == workdir):
        raise FileNotFoundError(f"the compiled input {xml.name} is not in {workdir}")
    root = None if compiled else ElementTree.parse(xml).getroot()
    if root is None:
        meshgen = False
    elif meshgen is None:
        meshgen = root.tag == MESHGEN_ROOT
    workdir.mkdir(parents=True, exist_ok=True)
    (workdir / RUN_NAME).unlink(missing_ok=True)  # an old result must not pass for this run's
    if root is not None:
        _stage_inputs(xml, root, workdir)

    if command is None:
        command = shlex.split(os.environ.get("MORIS_BIN", "")) or ["moris"]
    if docker_image is None:
        docker_image = os.environ.get("MORIS_DOCKER_IMAGE") or None
    command = [*command, *(["--meshgen"] if meshgen else []), *options, f"./{xml.name}" if compiled else xml.name]
    container = None
    if docker_image:
        container = f"moris-cad-{uuid.uuid4().hex[:12]}"
        command = _docker_command(docker_image, container, workdir) + command

    before = _snapshot(workdir)
    started = time.monotonic()
    exit_code, message = _execute(command, workdir, timeout, container)
    reported = _report_of_moris(workdir)
    outputs = collect_outputs(workdir, before)
    if exit_code == 0 and meshgen and not any(o["kind"] == "exodus" for o in outputs):
        message = "Moris reported success but wrote no Exodus mesh"

    if message and reported.get("error"):
        message = f"{message}: {reported['error']}"
    run = {
        "criteria": [],
        **reported,
        "status": "failed" if message else "ok",
        "exit_code": exit_code,
        "outputs": outputs,
        "command": command,
        "log": LOG_NAME,
        "seconds": round(time.monotonic() - started, 3),
    }
    if message:
        run["message"] = message
    write_text_atomic(workdir / RUN_NAME, json.dumps(run, indent=2) + "\n")
    return run


def _report_of_moris(workdir: Path) -> dict[str, Any]:
    """What Moris wrote to ``run.json``. Older versions, and runs that crash, write nothing."""
    try:
        report = json.loads((workdir / RUN_NAME).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return report if isinstance(report, dict) else {}


def collect_outputs(
    workdir: str | os.PathLike, before: dict[str, tuple[int, int]] | None = None
) -> list[dict[str, Any]]:
    """List the result files in ``workdir``, leaving out those unchanged since ``before``.

    Paths are relative to ``workdir``. Files without an iteration in their name count as 0.
    """
    before = before or {}
    outputs = []
    for name, state in _snapshot(Path(workdir)).items():
        if before.get(name) == state:
            continue
        if _EXODUS.search(name):
            kind = "exodus"
        elif name.endswith((".hdf5", ".h5")):
            kind = "hdf5"
        else:
            continue
        step = _ITERATION.search(name)
        outputs.append({"kind": kind, "path": name, "iteration": int(step[1]) if step else 0})
    return sorted(outputs, key=lambda o: (o["kind"], o["iteration"], o["path"]))


def _snapshot(workdir: Path) -> dict[str, tuple[int, int]]:
    return {
        path.name: (path.stat().st_mtime_ns, path.stat().st_size)
        for path in workdir.iterdir()
        if path.is_file()
    }


def _stage_inputs(xml: Path, root: ElementTree.Element, workdir: Path) -> None:
    """Copy the input and the geometry files it names into ``workdir``.

    Moris looks for geometry files relative to the folder it runs in, not to the input file.
    Files elsewhere are refused, because a container only sees ``workdir``.
    """
    names = {(element.text or "").strip() for element in root.iter("FileName")} - {""}
    for name in sorted(names):
        if os.path.isabs(name) or os.path.normpath(name).startswith(".."):
            raise ValueError(f"{xml.name} refers to '{name}', which is outside its own folder")
        if not (xml.parent / name).is_file():
            raise FileNotFoundError(f"{xml.name} refers to '{name}', which is not in {xml.parent}")
    if xml.parent == workdir:
        return
    for name in [xml.name, *names]:
        target = workdir / name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(xml.parent / name, target)


def _docker_command(image: str, container: str, workdir: Path) -> list[str]:
    return [
        "docker", "run", "--rm", "--init", "--name", container, "--network", "none",
        # Without this, results would belong to root.
        "--user", f"{os.getuid()}:{os.getgid()}",
        "--mount", f"type=bind,source={workdir},target=/work", "--workdir", "/work",
        "--env", "PWD=/work",  # Docker does not set it, and Moris needs it
        image,
    ]  # fmt: skip


def _execute(
    command: list[str], workdir: Path, timeout: float | None, container: str | None
) -> tuple[int, str]:
    """Return the exit code and, if the run failed, one line that says why."""
    with open(workdir / LOG_NAME, "wb") as output:
        try:
            process = subprocess.Popen(
                command,
                cwd=workdir,
                env=os.environ | {"PWD": str(workdir)},  # Moris finds its files through PWD
                stdin=subprocess.DEVNULL,
                stdout=output,
                stderr=subprocess.STDOUT,
                start_new_session=True,  # so that a timeout can also stop MPI's child processes
            )
        except OSError as error:
            return NOT_FOUND, f"cannot start '{command[0]}': {error.strerror}"
        try:
            exit_code = process.wait(timeout)
        except BaseException as error:
            if container:
                subprocess.run(["docker", "kill", container], capture_output=True, check=False)
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            if isinstance(error, subprocess.TimeoutExpired):
                return TIMED_OUT, f"stopped after the time limit of {timeout:g} s"
            raise
    if exit_code < 0:
        return exit_code, f"Moris was stopped by {signal.Signals(-exit_code).name}"
    return exit_code, f"Moris exited with code {exit_code}; see {LOG_NAME}" if exit_code else ""
