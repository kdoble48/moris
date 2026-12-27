"""The shape optimization of the add-on: the steps of ``moris_cad.run``, and every design as a surface for Blender on the way."""

from __future__ import annotations

import json
import shlex
import shutil
import subprocess
import threading
from collections.abc import Callable
from contextlib import contextmanager
from pathlib import Path

import numpy as np

from moris_cad.results.exodus import find_steps
from moris_cad.run.job import JobError
from moris_cad.run.optimize import STATUS_NAME, optimize, plan, read_history
from moris_cad.run.symmetry import grid, mirror_axes

from .surface import mirrored, part_surface

DESIGNS, MODEL = "designs", "model/design.json"
# Seconds between two looks for a new design.
_PAUSE = 1.0
# Prints the command that compiled the input file of the Moris build, with all its flags.
_ASK_BUILD = 'cd "{build}" && ninja -t compdb'
_IN_IMAGE = "$MORISROOT/${MORISBUILDOPT:-build_opt}"


class ShapeError(Exception):
    """The optimization ended without a shape, with a message for the user."""


def compiler(place, folder: Path) -> list[str]:
    """The compiler that Moris was built with and all its flags, to compile the input in ``folder``.

    An optimization needs it, because its first design is a C++ function.
    """
    if place.where == "program":
        build = _build_folder(place.program)
        ask = ["sh", "-c", _ASK_BUILD.format(build=build)]
    else:
        ask = [*place.docker(), "run", "--rm", place.image, "sh", "-c", _ASK_BUILD.format(build=_IN_IMAGE)]
    answer = subprocess.run(ask, capture_output=True, text=True, check=False)
    if answer.returncode:
        raise ShapeError(f"The build of Moris does not say how it was compiled: {answer.stderr.strip()[-300:]}")
    return place.start(folder, compile_command(answer.stdout))


def _build_folder(program: str) -> Path:
    """The build folder of a Moris on this computer, which is above ``projects/mains/moris``."""
    found = shutil.which(shlex.split(program)[-1])
    for folder in Path(found).resolve().parents if found else ():
        if (folder / "build.ninja").is_file():
            return folder
    raise ShapeError(f"An optimization needs the build folder of Moris, and {program} is not in one that Ninja built.")


def compile_command(database: str) -> list[str]:
    """The compiler and the flags of a Moris input from the output of ``ninja -t compdb``."""
    entries = [entry for entry in json.loads(database) if entry["file"].endswith(".cpp") and "/projects/mains/" in entry["file"]]
    if not entries:
        raise ShapeError("The build of Moris does not compile its main program.")
    entry = next((e for e in entries if e["file"].endswith("/input_file.cpp")), entries[0])
    words, kept = iter(shlex.split(entry["command"])), []
    for word in words:
        if word in ("-o", "-MT", "-MF"):
            next(words)
        elif word not in ("-c", "-MD", entry["file"]) and not (word.endswith("ccache") and not kept):
            kept.append(word)
    return kept


def prepare(folder: Path) -> dict:
    """Write what ``moris_cad.run.optimize`` needs of the part in ``folder``, and return its plan. Parts that cannot work are refused
    here, before Moris has run at all."""
    design = json.loads((folder / "design.json").read_text(encoding="utf-8"))
    options, kept = design.pop("optimize"), design.pop("keep")
    design["regions"] += kept
    # In a folder beside the others, because the design of the new shape refers to its files from there.
    design_file = folder / MODEL
    design_file.parent.mkdir(exist_ok=True)
    shutil.copy(folder / "part.obj", design_file.parent)
    design_file.write_text(json.dumps(design, indent=1) + "\n", encoding="utf-8")
    with _faults():
        return plan(design_file, options)


@contextmanager
def _faults():
    try:
        yield
    except JobError as error:
        raise ShapeError(str(error)[:1].upper() + str(error)[1:]) from error


def find_shape(folder: Path, place, planned: dict, full: dict, moris: Callable[[Path, list[str]], dict], say: Callable[..., None]) -> dict:
    """Optimize the part of ``folder`` as ``planned``. ``full`` is the report of the whole part.

    Every design goes to ``designs/`` as soon as Moris has written it, and ``say`` gets its numbers. The result is that of
    ``moris_cad.run.optimize``.
    """
    for old in (folder / DESIGNS).glob("*.npz"):
        old.unlink()
    follower = _Follower(folder, json.loads((folder / MODEL).read_text(encoding="utf-8")), say)
    with _faults(), follower:
        found = optimize(folder / MODEL, folder, planned, compiler(place, folder / "shape"), 1000 * full["compliance_J"] / 2, moris)
    if found["design"] is not None:
        # What had to stay has no meaning for the analysis of the new shape.
        shape = json.loads(found["design"].read_text(encoding="utf-8"))
        shape["regions"] = [region for region in shape["regions"] if region["kind"] != "keep"]
        found["design"].write_text(json.dumps(shape, indent=1) + "\n", encoding="utf-8")
    if follower.fault is not None:
        found["warnings"].append(f"Some designs cannot be shown: {follower.fault}")
    return found


class _Follower:
    """Turns the designs into surfaces while Moris is still running."""

    def __init__(self, folder: Path, design: dict, say: Callable[..., None]):
        self.folder, self.say = folder, say
        self.fault: Exception | None = None
        mirrors = mirror_axes(design, folder)
        solved = grid(design, folder, mirrors)
        self.domain, self.copies = solved["domain"], 2 ** len(mirrors)
        self.planes = [(axis, self.domain["origin"][axis] + self.domain["size"][axis]) for axis in mirrors]
        self._ended = threading.Event()
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._done = 0

    def __enter__(self) -> _Follower:
        (self.folder / DESIGNS).mkdir(exist_ok=True)
        self._thread.start()
        return self

    def __exit__(self, *_: object) -> None:
        self._ended.set()
        self._thread.join()
        try:
            self._look(last=True)
        except (OSError, ValueError, KeyError, JobError) as error:
            self.fault = error

    def _run(self) -> None:
        while not self._ended.wait(_PAUSE):
            try:
                self._look()
            except (OSError, ValueError, KeyError, JobError):
                pass  # a file that Moris is still writing. The next look finds it complete

    def _look(self, last: bool = False) -> None:
        """Show the designs that are new. The newest file may be incomplete until Moris has ended."""
        files = sorted((self.folder / "shape").glob("*.exo.e-s.*")) or sorted((self.folder / "shape").glob("*.exo.*.e-s.*"))
        if not files:
            return
        base = files[0].name.split(".exo")[0] + ".exo"
        steps = find_steps(self.folder / "shape" / base)
        history = read_history(self.folder / "shape" / STATUS_NAME, 0.0, self.copies)
        for number in range(self._done, min(len(steps) - (not last), len(history))):
            surface = part_surface(steps[number], self.domain)
            arrays = surface.arrays
            for axis, plane in self.planes:
                arrays = mirrored(arrays, axis, plane)
            name = f"{DESIGNS}/{number + 1:04d}.npz"
            np.savez(self.folder / name, **arrays)
            self._done = number + 1
            entry = history[number]
            self.say(design={"number": number + 1, "file": name, "compliance_J": 2 * entry["strain_energy"] / 1000,
                             "share": entry["volume"] / entry["whole"]})
