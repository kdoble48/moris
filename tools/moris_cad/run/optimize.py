"""The optimization step: the stiffest shape with a part of the material, cleaned up so that it can be analysed again."""

from __future__ import annotations

import json
import time
from collections.abc import Callable, Mapping
from pathlib import Path

from moris_cad.cases import CaseError, build_case
from moris_cad.cases.build import compile_case
from moris_cad.reconstruct.exodus import ReconstructError, write_exodus
from moris_cad.reconstruct.pipeline import Options, reconstruct
from moris_cad.results.exodus import find_steps, read_step

from .job import JobError

TEMPLATE = "compliance_minimization"
STATUS_NAME = "status.jsonl"
# A part that has come apart hangs on weak springs, with millions of times the energy of the full part.
# Real designs stay far below this.
BROKEN = 1000.0


def optimize(design: Path, out: Path, options: Mapping[str, object], compiler: list[str], units: str, full_energy: float,
             moris: Callable[[Path, list[str]], dict]) -> dict:
    """Optimize the part of ``design`` in ``out/shape`` and clean the result up in ``out/clean``.

    ``full_energy`` is the strain energy of the whole part, in newton times length unit. ``moris`` runs an input with options and
    returns its report. The result has ``history`` with the strain energy in the same unit and the volume of every design,
    ``warnings``, ``seconds``, and ``design``, the cleaned part, or None if there is none.
    """
    seconds: dict[str, float] = {}
    started = time.monotonic()
    folder = out / "shape"
    try:
        case = build_case(TEMPLATE, design, folder, options)
        library = compile_case(folder, compiler)
    except (CaseError, OSError) as error:
        raise JobError(f"the optimization cannot be compiled: {error}") from error
    seconds["compile"] = time.monotonic() - started
    warnings = list(case["warnings"])

    (folder / STATUS_NAME).unlink(missing_ok=True)
    seconds["optimization"] = moris(library, ["--status", STATUS_NAME])["seconds"]
    history = read_history(folder / STATUS_NAME)
    found = {"history": history, "warnings": warnings, "seconds": seconds, "design": None}
    if history[-1]["strain_energy"] > BROKEN * full_energy:
        warnings.append("the part came apart during the optimization, so there is no optimized shape; use smaller cells or a larger "
                        "volume_fraction")
        return found

    started = time.monotonic()
    solid = next(int(number) for number, name in case["phases"].items() if name not in ("void", "removed material"))
    try:
        # Every design has files of its own, one for each process.
        mesh = read_step(find_steps(folder / f"{case['name']}.exo")[-1])
        joined = write_exodus(folder / "last-design.exo", mesh.coords, [(b.name, b.elem_type, b.conn) for b in mesh.blocks])
        clean = reconstruct(joined, out / "clean", design, Options(blocks=[f"HMR_dummy_*_p{solid}"], units=units), "optimized")
    except (ReconstructError, ValueError) as error:
        warnings.append(f"the optimized shape could not be cleaned up: {error}")
        return found
    seconds["clean"] = time.monotonic() - started
    warnings += [f"clean-up: {warning}" for warning in clean["warnings"]]
    warnings += [f"clean-up: the limit for {name} was missed" for name, passed in clean["checks"].items() if not passed]
    return found | {"design": Path(clean["files"]["design"]), "volume": clean["volume"], "stl": Path(clean["files"]["stl"])}


def read_history(path: Path) -> list[dict]:
    """Strain energy and volume of every design, from the status lines of Moris. The last evaluation of an iteration counts."""
    found = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        entry = json.loads(line)
        if entry.get("event") == "criteria":
            values = dict(zip(entry["names"], entry["values"]))
            found[entry["iteration"]] = {"strain_energy": values["IQIStrainEnergy"], "volume": values["IQIVolume"]}
    if not found:
        raise JobError(f"Moris reported no designs in {path}")
    return [found[iteration] for iteration in sorted(found)]
