"""The optimization step: a stiff shape with a part of the material, made into a solid that can be analysed again."""

from __future__ import annotations

import json
import time
from collections.abc import Callable, Mapping
from pathlib import Path

from moris_cad.cases import CaseError, build_case
from moris_cad.cases.build import compile_case
from moris_cad.reconstruct.exodus import ReconstructError, read_exodus, write_exodus
from moris_cad.reconstruct.surface import extract
from moris_cad.results.exodus import find_steps, read_step

from .finish import finish
from .job import JobError
from .keep import RING, hole_regions, kept_share
from .solids import cell_edges
from .symmetry import grid, mirror_axes, whole
from .walls import too_thin

TEMPLATE = "compliance_minimization"
STATUS_NAME = "status.jsonl"
# A part that has come apart hangs on weak springs, with millions of times the energy of the full part.
# Real designs stay far below this.
BROKEN = 1000.0
# A shape is finished when the energy moved by no more than SETTLED over the last WINDOW designs, the volume is within VOLUME_ERROR of
# the limit, no place that holds the part together is narrower than NARROWEST cells, and no more than THIN of its surface has a wall
# of less than a cell behind it.
WINDOW, SETTLED, VOLUME_ERROR, NARROWEST, THIN = 10, 0.005, 0.01, 1.5, 0.01
# What helps against thin places, which often are the lips of a groove.
REMEDY = "use a higher perimeter_penalty, smaller cells or a larger volume_fraction"


def plan(design: Path, options: Mapping[str, object]) -> dict:
    """What an optimization of the part of ``design`` with ``options`` has to leave. Raises :class:`JobError` if that cannot work, so it
    is worth calling before anything else runs."""
    options = {"volume_fraction": 0.5} | dict(options)
    whole_design = json.loads(design.read_text(encoding="utf-8"))
    ring = options.pop("keep_holes", RING)
    holes = hole_regions(whole_design, design.parent, ring)
    whole_design["regions"] += holes
    kept = kept_share(whole_design, design.parent, options.get("keep_thickness"))
    if kept >= options["volume_fraction"]:
        raise JobError(f"the material that has to stay at loads, supports and holes is already {kept:.0%} of the part, so "
                       f"volume_fraction {options['volume_fraction']:g} is too small; keep_holes sets how much stays around holes")
    warnings = []
    if options.get("start") != "holes":
        refused, text = too_thin(whole_design, design.parent, options.get("keep_thickness"), options.get("filter_radius"))
        if refused:
            raise JobError(text)
        warnings = [text] if text else []
    return {"design": whole_design, "options": options, "kept": kept, "ring": ring if holes else 0, "warnings": warnings}


def optimize(design: Path, out: Path, planned: dict, compiler: list[str], full_energy: float,
             moris: Callable[[Path, list[str]], dict]) -> dict:
    """Optimize the part of ``design`` in ``out/shape`` as ``planned``, and make a solid of the result in ``out/clean``.

    ``full_energy`` is the strain energy of the whole part, in newton times length unit. ``moris`` runs an input with options and
    returns its report. The result has ``history`` with the strain energy in the same unit and the volume of every design, ``skin``,
    ``kept``, the share of the part that had to stay, ``ring``, the width of the rings around holes in hole diameters, ``mirrors``,
    ``warnings``, ``seconds``, ``unfinished``, the reasons why the shape must not be used, and ``design``, or None if there is no shape.
    """
    seconds: dict[str, float] = {}
    started = time.monotonic()
    folder, whole_design, options = out / "shape", planned["design"], dict(planned["options"])
    # With mirror planes, everything below is solved for one half or quarter.
    mirrors = mirror_axes(whole_design, design.parent) if options.pop("symmetry", True) else []
    copies = 2 ** len(mirrors)
    solved = design.with_name("solved.json")
    solved_design = grid(whole_design, design.parent, mirrors)
    solved.write_text(json.dumps(solved_design, indent=2) + "\n", encoding="utf-8")
    try:
        case = build_case(TEMPLATE, solved, folder, options)
        library = compile_case(folder, compiler)
    except (CaseError, OSError) as error:
        raise JobError(f"the optimization cannot be compiled: {error}") from error
    seconds["compile"] = time.monotonic() - started
    warnings = [*planned["warnings"], *case["warnings"]]

    (folder / STATUS_NAME).unlink(missing_ok=True)
    seconds["optimization"] = moris(library, ["--status", STATUS_NAME])["seconds"]
    skin = options.get("skin", 0.0) * min(cell_edges(solved_design))
    history = read_history(folder / STATUS_NAME, skin, copies)
    unfinished = _unsettled(history, options["volume_fraction"] * history[0]["whole"])
    found = {"history": history, "skin": skin, "kept": planned["kept"], "ring": planned["ring"], "warnings": warnings,
             "mirrors": ["xyz"[axis] for axis in mirrors], "seconds": seconds, "unfinished": unfinished, "design": None}
    if history[-1]["strain_energy"] > BROKEN * full_energy:
        unfinished.insert(0, "the part came apart during the optimization; use smaller cells or a larger volume_fraction")
        return found

    started = time.monotonic()
    solid = next(int(number) for number, name in case["phases"].items() if name not in ("void", "removed material"))
    try:
        # Every design has files of its own, one for each process.
        mesh = read_step(find_steps(folder / f"{case['name']}.exo")[-1])
        joined = write_exodus(folder / "last-design.exo", mesh.coords, [(b.name, b.elem_type, b.conn) for b in mesh.blocks])
        last = read_exodus(joined)
        raw = extract(last, last.select_blocks([f"HMR_dummy_*_p{solid}"]))
        shape = finish(whole(raw, solved_design, mirrors), design, out / "clean", skin)
    except (ReconstructError, ValueError) as error:
        unfinished.append(f"no solid could be made of the last design: {error}")
        return found
    seconds["clean"] = time.monotonic() - started
    if shape["pieces"] > 1:
        unfinished.append(f"it has {shape['pieces']} loose pieces")
    if shape["neck"] < NARROWEST:
        unfinished.append(f"its narrowest neck is {shape['neck']:g} cells wide, and the grid needs {NARROWEST:g}; {REMEDY}")
    if shape["thin"] > THIN:
        unfinished.append(f"{shape['thin']:.0%} of its surface has walls thinner than a cell; {REMEDY}")
    # The name of the file says it too, because it travels without the report.
    name = "unfinished" if unfinished else "optimized"
    return found | shape | {"files": {path.suffix[1:]: path.rename(path.with_stem(name)) for path in shape["files"]}}


def _unsettled(history: list[dict], limit: float) -> list[str]:
    """Why the optimization is not done yet, or nothing if it is."""
    reasons, energies = [], [entry["strain_energy"] for entry in history[-WINDOW:]]
    change = (max(energies) - min(energies)) / energies[-1]
    if len(energies) < WINDOW or change > SETTLED:
        reasons.append(f"the strain energy still moved by {change:.1%} over the last {len(energies)} designs; use more iterations")
    if history[-1]["volume"] > (1 + VOLUME_ERROR) * limit:
        reasons.append(f"it has {history[-1]['volume'] / limit - 1:.0%} more material than asked for; use more iterations")
    return reasons


def read_history(path: Path, skin: float = 0.0, copies: int = 1) -> list[dict]:
    """Strain energy and volume of every design, from the status lines of Moris. The last evaluation of an iteration counts.

    The volume is that of the part to be made, which is thicker by ``skin`` at every free face. ``whole`` is that of the full part.
    ``copies`` is how many times the part is larger than what was solved.
    """
    found = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        entry = json.loads(line)
        if entry.get("event") == "criteria":
            values = dict(zip(entry["names"], entry["values"]))
            found[entry["iteration"]] = {"strain_energy": copies * values["IQIStrainEnergy"],
                                         "volume": copies * (values["IQIVolume"] + skin * values["IQIPerimeter"]),
                                         "whole": copies * (values["IQIVolume"] + values["IQIVolumeRemoved"])}
    if not found:
        raise JobError(f"Moris reported no designs in {path}")
    return [found[iteration] for iteration in sorted(found)]
