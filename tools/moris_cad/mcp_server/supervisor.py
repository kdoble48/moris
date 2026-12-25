"""Runs one Moris process, enforces its limits, and records the result.

The server starts this file as a separate process for each run, so the limits
hold and the result is recorded even if the server exits first. It is started
with `python -I`, so it uses the standard library only.

A run folder holds:
    request.json    what to run, written by the server
    state.json      current state, written here
    heartbeat       touched while this process is alive
    cancel          created by the server to ask for a stop
    log.txt         everything Moris printed
    run.json        the result, in the form the project contract defines
    work/           the folder Moris runs in
"""

import json
import math
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

POLL_S = 0.2
SIZE_CHECK_S = 1.0
GRACE_S = 5.0
LOG_SCAN_BYTES = 1024 * 1024
MAX_OUTPUTS = 1000

OUTPUT_KINDS = (
    ("exodus", re.compile(r"\.(exo|e)(-s)?(\.\d+)*$")),
    ("hdf5", re.compile(r"\.(hdf5|h5)(\.\d+)*$")),
    ("mesh", re.compile(r"\.(obj|stl)$")),
    ("xml", re.compile(r"\.xml$")),
)
# Newton and time solvers log iterations in the same form, so name the optimizers
# (see the Tracer calls in projects/OPT/src).
ITERATION = re.compile(r"_(?:Sweep|GCMMA|MMA|LBFGS|SQP) - Iteration: (\d+)\s*$", re.MULTILINE)
# "IQI values" comes from a single analysis, "Criteria" from an optimization.
CRITERIA = re.compile(r" - (?:IQI values|Criteria): [\[(](.*)[\])]\s*$", re.MULTILINE)


def write_json(path: Path, value: dict) -> None:
    """Replace a file in one step, so that a reader never sees half of it."""
    temporary = path.with_name(path.name + ".new")
    temporary.write_text(json.dumps(value, indent=2), encoding="utf-8")
    os.replace(temporary, path)


def read_tail(path: Path, limit: int) -> str:
    try:
        with path.open("rb") as file:
            file.seek(max(0, file.seek(0, os.SEEK_END) - limit))
            return file.read(limit).decode("utf-8", "replace")
    except FileNotFoundError:
        return ""


def last_iteration(log: str) -> int | None:
    """The last iteration of the optimizer, or None if nothing is being optimized."""
    found = ITERATION.findall(log)
    return int(found[-1]) if found else None


def last_criteria(log: str) -> list[float | None]:
    """The last criteria Moris printed. None stands for NaN or infinity, which JSON lacks.

    A run that only makes a mesh prints NaN, because it computes no criteria.
    """
    found = CRITERIA.findall(log)
    try:
        values = [float(word) for word in re.split(r"[,;\s]+", found[-1].strip()) if word] if found else []
    except ValueError:
        return []
    return [value if math.isfinite(value) else None for value in values]


def walk_files(folder: Path):
    """Regular files below `folder`. Symbolic links are skipped, not followed."""
    for parent, _, names in os.walk(folder):
        for name in sorted(names):
            path = Path(parent, name)
            if not path.is_symlink() and path.is_file():
                yield path


def folder_bytes(folder: Path) -> int:
    total = 0
    for path in walk_files(folder):
        try:
            total += path.stat().st_size
        except FileNotFoundError:
            pass
    return total


def output_kind(name: str) -> str:
    return next((kind for kind, pattern in OUTPUT_KINDS if pattern.search(name)), "other")


def find_outputs(folder: Path, inputs: list[str]) -> list[dict]:
    """Files in the run folder's `work` that were not put there as inputs."""
    outputs = []
    for path in walk_files(folder / "work"):
        if path.relative_to(folder / "work").as_posix() in inputs:
            continue
        # Optimization output is numbered like name.e-s.0003.
        step = re.search(r"\.e-s\.(\d+)", path.name)
        outputs.append(
            {
                "kind": output_kind(path.name),
                "path": path.relative_to(folder).as_posix(),
                "iteration": int(step.group(1)) if step else 0,
                "bytes": path.stat().st_size,
            }
        )
    outputs.sort(key=lambda output: (output["iteration"], output["path"]))
    return outputs[:MAX_OUTPUTS]


def signal_tree(process: subprocess.Popen, force: bool) -> None:
    """Stop the process together with everything it started."""
    if os.name == "nt":
        command = ["taskkill", "/T", "/PID", str(process.pid)] + (["/F"] if force else [])
        subprocess.run(command, stdin=subprocess.DEVNULL, capture_output=True, check=False)
        return
    try:
        os.killpg(process.pid, signal.SIGKILL if force else signal.SIGTERM)
    except (ProcessLookupError, PermissionError):
        pass


def stop(process: subprocess.Popen, stop_command: list[str] | None) -> None:
    if stop_command:
        # Ending the docker client does not end the container.
        try:
            subprocess.run(stop_command, stdin=subprocess.DEVNULL, capture_output=True, check=False, timeout=30)
        except (OSError, subprocess.TimeoutExpired):
            pass
    signal_tree(process, force=False)
    try:
        process.wait(GRACE_S)
    except subprocess.TimeoutExpired:
        signal_tree(process, force=True)
        process.wait()
    if stop_command:
        # The container may have been created after the first attempt.
        try:
            subprocess.run(stop_command, stdin=subprocess.DEVNULL, capture_output=True, check=False, timeout=30)
        except (OSError, subprocess.TimeoutExpired):
            pass


def supervise(folder: Path) -> None:
    request = json.loads((folder / "request.json").read_text(encoding="utf-8"))
    interrupted = []
    signal.signal(signal.SIGTERM, lambda *_: interrupted.append(True))

    started = time.time()
    state = {"state": "running", "started_at": started}
    heartbeat = folder / "heartbeat"
    heartbeat.touch()
    write_json(folder / "state.json", state)

    def finish(name: str, reason: str, exit_code: int | None) -> None:
        log = read_tail(folder / "log.txt", LOG_SCAN_BYTES)
        ok = name == "succeeded"
        result = {
            "status": "ok" if ok else "failed",
            "exit_code": exit_code,
            "outputs": find_outputs(folder, request["inputs"]),
            "criteria": last_criteria(log),
            "reason": reason,
        }
        write_json(folder / "run.json", result)
        state.update(state=name, reason=reason, exit_code=exit_code, finished_at=time.time())
        write_json(folder / "state.json", state)

    clock = time.monotonic()
    group = {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP} if os.name == "nt" else {"start_new_session": True}
    with (folder / "log.txt").open("wb") as log:
        try:
            process = subprocess.Popen(
                request["command"],
                cwd=folder / "work",
                env={**os.environ, **request["environment"]},
                stdin=subprocess.DEVNULL,
                stdout=log,
                stderr=subprocess.STDOUT,
                **group,
            )
        except OSError as error:
            finish("failed", f"could not start: {error}", None)
            return

    next_size_check = 0.0
    ending = None
    while process.poll() is None:
        heartbeat.touch()
        elapsed = time.monotonic() - clock
        if (folder / "cancel").exists():
            ending = ("cancelled", "cancelled on request")
        elif interrupted:
            ending = ("failed", "the supervisor was told to stop")
        elif elapsed > request["time_limit_s"]:
            ending = ("failed", f"stopped at the time limit of {request['time_limit_s']} s")
        elif elapsed >= next_size_check:
            next_size_check = elapsed + SIZE_CHECK_S
            if folder_bytes(folder) > request["max_run_bytes"]:
                ending = ("failed", f"stopped because it wrote more than {request['max_run_bytes']} bytes")
        if ending:
            stop(process, request["stop_command"])
            break
        time.sleep(POLL_S)

    if ending:
        finish(*ending, process.returncode)
    elif process.returncode < 0 and os.name != "nt":
        finish("failed", f"ended by {signal.Signals(-process.returncode).name}", process.returncode)
    elif process.returncode == 0:
        finish("succeeded", "finished", 0)
    else:
        finish("failed", f"exit code {process.returncode}", process.returncode)


if __name__ == "__main__":
    supervise(Path(sys.argv[1]))
