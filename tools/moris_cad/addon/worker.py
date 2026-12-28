"""Runs Moris for the Blender add-on: ``python -m moris_cad.addon.worker <folder>``.

The folder has the ``design.json`` and the ``part.obj`` that the add-on wrote. Every line this prints is one JSON
object: ``{"stage": ...}`` before a step, ``{"warning": ...}``, ``{"part": ...}`` with the numbers of the whole part and
``{"design": ...}`` for each design of an optimization, and at the end ``{"done": ...}`` or ``{"error": ...}``.
The result goes to ``result.npz``, which Blender reads with numpy alone.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shlex
import shutil
import signal
import subprocess
import sys
import threading
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from pathlib import Path, PurePosixPath, PureWindowsPath

import numpy as np

from moris_cad.cases import CaseError, build_case
from moris_cad.core import run_moris
from moris_cad.export.checks import check_mesh
from moris_cad.export.obj import read_obj

from .surface import part_surface

# Larger differences between the mesh of Moris and the part get a warning.
VOLUME_LIMIT, AREA_LIMIT = 0.02, 0.02
RESULT = "result.npz"


class WorkerError(Exception):
    """The run ended without a result, with a message for the user."""


class MorisError(WorkerError):
    """Moris started and failed."""


@dataclass(frozen=True)
class Place:
    """Where Moris is, and how to start it there.

    ``where`` is ``program`` for Moris on this computer, ``docker`` for a container, or ``wsl`` for a container of the
    Docker inside WSL, whose paths differ from those of Windows.
    """

    where: str = "program"
    program: str = "moris"
    image: str = ""
    distribution: str = ""
    processes: int = 1

    def moris(self, folder: Path) -> list[str]:
        """How to start Moris with ``folder`` as its working folder."""
        command = shlex.split(self.program) if self.where == "program" else ["moris"]
        if self.processes > 1:
            command = ["mpirun", "-np", str(self.processes), *command]
        return self.start(folder, command)

    def start(self, folder: Path, command: Sequence[str]) -> list[str]:
        """How to start ``command`` next to Moris, with ``folder`` as its working folder."""
        if self.where == "program":
            return list(command)
        source = wsl_path(folder) if self.where == "wsl" else str(folder)
        # Without this, the results on Linux would belong to root.
        user = ["--user", f"{os.getuid()}:{os.getgid()}", "--env", "HOME=/tmp"] if hasattr(os, "getuid") else []
        # Moris finds its files through PWD, which Docker does not set.
        return [*self.docker(), "run", "--rm", "--init", "--name", container_name(folder), "--mount",
                f"type=bind,source={source},target=/work", "--workdir", "/work", "--env", "PWD=/work",
                "--env", "OMPI_ALLOW_RUN_AS_ROOT=1", "--env", "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1", "--shm-size=2g", *user,
                self.image, *command]

    def docker(self) -> list[str]:
        """How to call Docker. Without ``-e``, a shell of WSL would take the command apart."""
        prefix = ["wsl", *(["-d", self.distribution] if self.distribution else []), "-e"] if self.where == "wsl" else []
        return [*prefix, "docker"]

    def clear(self, folder: Path) -> None:
        """End the container that works in ``folder``. One that was left behind would keep the name."""
        if self.where != "program":
            subprocess.run([*self.docker(), "rm", "--force", container_name(folder)], capture_output=True, check=False)


def container_name(folder: Path) -> str:
    """One name for each working folder, so that a container is found again. It outlives the program that started it."""
    return "moris-blender-" + hashlib.sha256(str(folder).encode()).hexdigest()[:12]


def wsl_path(folder: Path | PureWindowsPath) -> str:
    """The path that WSL has for a folder of Windows: ``C:\\runs`` is ``/mnt/c/runs``."""
    path = PureWindowsPath(folder)
    if len(path.drive) != 2:
        raise WorkerError(f"WSL cannot reach {folder}. Save the .blend file on a drive such as C:.")
    return str(PurePosixPath("/mnt", path.drive[0].lower(), *path.parts[1:]))


def say(**line: object) -> None:
    print(json.dumps(line), flush=True)


def check(folder: Path) -> float:
    """Check the part of ``folder``, and return its volume."""
    say(stage="Checking the part")
    report = check_mesh(*read_obj(folder / "part.obj"))
    if not report.ok:
        raise WorkerError("Moris needs a closed surface. The part has " + "; ".join(report.messages()))
    return report.volume


def write_input(folder: Path, design_file: Path, case_name: str) -> tuple[dict, dict]:
    """Write the Moris input of a design into ``folder/case_name``. Returns the design and the case."""
    design = json.loads(design_file.read_text(encoding="utf-8"))
    try:
        case = build_case("linear_elasticity", design_file, folder / case_name, design["options"], xml=True)
    except CaseError as error:
        raise WorkerError(str(error)) from error
    _warn(case["warnings"])
    return design, case


def analyse(folder: Path, place: Place) -> dict:
    """Check the part of ``folder``, write the Moris input, run it, and write the result."""
    return _solve(folder, folder / "design.json", "case", check(folder), place, RESULT)


def _solve(folder: Path, design_file: Path, case_name: str, volume: float, place: Place, result: str) -> dict:
    """Analyse one design in ``folder/case_name``, and return its numbers. ``volume`` is what the mesh should have."""
    design, case = write_input(folder, design_file, case_name)

    say(stage="Checking the mesh")
    source = folder / case_name / case["source"]
    try:
        measured = _moris(source, place, ["--check-geometry"])
    except MorisError as error:
        if place.processes == 1:
            raise
        # Moris can fail at cells that are cut on the border between two processes, and work with one.
        say(warning=f"Moris failed with {place.processes} processes, so it runs with one, which takes longer. {error}")
        place = replace(place, processes=1)
        measured = _moris(source, place, ["--check-geometry"])
    if "geometry" not in measured:
        raise WorkerError("This Moris is too old for the add-on. It needs a build of the develop branch.")
    for warning in _compare(measured["geometry"], volume, case):
        say(warning=warning)

    say(stage="Running Moris")
    run = _moris(source, place)

    say(stage="Reading the result")
    surface = part_surface(source.parent / case["outputs"][0]["path"], design["domain"])
    np.savez(folder / result, **surface.arrays)
    criteria = dict(zip(case["criteria"], run["criteria"]))
    return {
        "result": result,
        "deck": source.relative_to(folder).as_posix(),
        "name": design["title"],
        # N mm to J. The compliance is the work of the loads, twice the strain energy.
        "compliance_J": 2 * criteria["IQIStrainEnergy"] / 1000,
        "volume_mm3": criteria["IQIVolume"],
        "largest_stress_MPa": surface.largest_stress,
        "largest_displacement_mm": surface.largest_displacement,
        "cell_size_mm": design["domain"]["size"][0] / design["domain"]["elements"][0],
        "seconds": run["seconds"],
        "regions": [{key: region.get(key) for key in ("id", "kind", "value")} for region in design["regions"]],
    }


def optimize(folder: Path, place: Place) -> dict:
    """Analyse the part, look for a stiffer shape with less material, and analyse that too.

    The report is that of the part, with ``optimized`` for the new shape.
    """
    try:
        from .shape import ShapeError, compiler, find_shape, prepare
    except ImportError as error:
        raise WorkerError(f"An optimization needs the packages of tools/moris_cad/run/requirements.txt: {error}") from error
    try:
        # Without these the full part would be solved for nothing.
        compiler(place, folder)
        planned = prepare(folder)
    except ShapeError as error:
        raise WorkerError(str(error)) from error
    full = analyse(folder, place)
    say(part=full)
    say(stage="Preparing the optimization")
    try:
        found = find_shape(folder, place, planned, full, lambda source, options: _moris(source, place, options), say)
    except ShapeError as error:
        raise WorkerError(str(error)) from error
    _warn(found["warnings"])
    if found["design"] is None:
        raise WorkerError("The optimization gave no shape: " + "; ".join(found["unfinished"]))
    say(stage="Analysing the new shape")
    try:
        shape = _solve(folder, found["design"], "optimized", found["volume"], place, "optimized.npz")
    except WorkerError as error:
        raise WorkerError(f"The new shape is in {found['design'].parent}, but its analysis failed. {error}") from error
    shape |= {"designs": len(found["history"]), "seconds_optimization": round(found["seconds"]["optimization"], 1),
              "unfinished": found["unfinished"], "files": {kind: str(path) for kind, path in found["files"].items()}}
    return full | {"optimized": shape}


def _warn(warnings: Sequence[str]) -> None:
    for warning in warnings:
        if "which the cut only approximates" not in warning:  # _compare measures those areas.
            say(warning=warning)


def _moris(source: Path, place: Place, options: Sequence[str] = ()) -> dict:
    run = run_moris(source, source.parent, command=place.moris(source.parent), options=options)
    if run["status"] != "ok":
        raise MorisError(f"{run['message']}. The log is {source.parent / run['log']}")
    return run


def _compare(measured: dict, volume: float, case: dict) -> list[str]:
    """What Moris made of the part and its faces, where it differs from Blender."""
    phase = next(int(number) for number, name in case["phases"].items() if name != "void")
    found = next((entry["measure"] for entry in measured["phases"] if entry["phase"] == phase), 0.0)
    if found <= 0:
        raise WorkerError("The part is not in the mesh. Use smaller cells.")
    warnings = list(measured.get("findings", []))
    if abs(found / volume - 1) > VOLUME_LIMIT:
        warnings.append(f"The part in the mesh has {found / volume - 1:+.1%} volume. Use smaller cells.")
    sizes = {entry["name"]: entry["measure"] for entry in measured["sets"]}
    for region in case["regions"]:
        area, expected = sum(sizes.get(name, 0.0) for name in region["mesh_set_names"]), region.get("expected_area")
        if area <= 0:
            raise WorkerError(f"{region['id']} is not in the mesh. Use smaller cells.")
        if expected and abs(area / expected - 1) > AREA_LIMIT:
            warnings.append(f"{region['id']} has {area / expected - 1:+.1%} area in the mesh. Use smaller cells.")
    return warnings


def _end_with_parent(clear: Callable[[], None]) -> None:
    """End everything once the standard input closes: the program that started this one asks for it that way, or is gone."""
    def wait() -> None:
        while os.read(0, 1024):
            pass
        if os.name == "nt":  # signals do not interrupt a waiting program there, and Moris is in a container anyway
            clear()
            os._exit(1)
        signal.pthread_kill(threading.main_thread().ident, signal.SIGTERM)

    if os.name != "nt":
        signal.signal(signal.SIGTERM, lambda *_: sys.exit(1))  # core.run_moris ends the program it started on the way out
    threading.Thread(target=wait, daemon=True).start()


def main(arguments: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m moris_cad.addon.worker")
    parser.add_argument("folder", type=Path)
    parser.add_argument("--where", choices=("program", "docker", "wsl"), default="program")
    parser.add_argument("--program", default="moris")
    parser.add_argument("--image", default="")
    parser.add_argument("--distribution", default="")
    parser.add_argument("--processes", type=int, default=1)
    parser.add_argument("--optimize", action="store_true", help="also look for a stiffer shape, as the design file says")
    parser.add_argument("--deck", action="store_true", help="only write the Moris input, and do not run it")
    parser.add_argument("--with-parent", action="store_true", help="end Moris and this program when the standard input closes")
    args = parser.parse_args(arguments)
    folder = args.folder.resolve()
    place = Place(args.where, args.program, args.image, args.distribution, args.processes)

    def clear() -> None:
        for name in ("case", "shape", "optimized"):
            place.clear(folder / name)

    if args.with_parent:
        _end_with_parent(clear)
    clear()
    for name in ("case", "shape", "clean", "optimized"):
        shutil.rmtree(folder / name, ignore_errors=True)  # files of an earlier run would pass for those of this one
    try:
        if args.deck:
            check(folder)
            say(done={"deck": str(folder / "case" / write_input(folder, folder / "design.json", "case")[1]["source"])})
        else:
            say(done=(optimize if args.optimize else analyse)(folder, place))
    except WorkerError as error:
        say(error=str(error))
        return 1
    except SystemExit:
        clear()
        raise
    return 0


if __name__ == "__main__":
    sys.exit(main())
