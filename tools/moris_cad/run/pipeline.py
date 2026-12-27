"""The steps between a STEP file and a report: import, pick faces, build the case, check the mesh, run, and draw."""

from __future__ import annotations

import json
import math
import os
import shlex
import shutil
import time
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import numpy as np

from moris_cad.cases import CaseError, build_case
from moris_cad.cases.materials import UNITS
from moris_cad.core import run_moris
from moris_cad.step.errors import StepError
from moris_cad.step.importer import import_step, select_faces

from .job import FACE_FILTERS, Job, JobError, load_job
from .optimize import optimize
from .report import write_report
from .results import Result, read_result

TEMPLATE = "linear_elasticity"
# The marker is written first and has the job in it. It is what tells a folder of this command from a person's own.
SCHEMA, MARKER_NAME, REPORT_NAME = "moris-cad-run/1", "moris-cad-run.json", "report.json"
# Larger differences between the mesh and the CAD part get a warning.
VOLUME_LIMIT, AREA_LIMIT = 0.02, 0.01


def run_part(step: str | Path, job: str | Path | Mapping | Job, out: str | Path, *, command: Sequence[str] | None = None,
             compiler: Sequence[str] | None = None, processes: int = 1, overwrite: bool = False, timeout: float | None = None,
             say: Callable[[str], None] = lambda text: None) -> dict:
    """Analyse the part in ``step`` as ``job`` says, and return the report that is written to ``out``.

    With ``optimize`` in the job, the stiffest shape with a part of the material is found, cleaned up, and analysed in the same way.
    ``command`` starts Moris, by default ``$MORIS_BIN`` or ``moris``. ``compiler`` is only needed to optimize: the compiler with
    every flag that Moris was built with, by default ``$MORIS_COMPILER``. ``say`` gets a line before each step.
    A fault in the job, the part or the run raises :class:`JobError`.
    """
    job = job if isinstance(job, Job) else load_job(job)
    if processes < 1:
        raise JobError("processes must be at least 1")
    command = list(command or shlex.split(os.environ.get("MORIS_BIN", "")) or ["moris"])
    if processes > 1:
        command = ["mpirun", "-np", str(processes), *command]
    compiler = list(compiler or shlex.split(os.environ.get("MORIS_COMPILER", "")))
    if job.optimize is not None and not compiler:
        raise JobError("an optimization needs the compiler that Moris was built with, and its flags: set MORIS_COMPILER")
    out = Path(out).resolve()
    _prepare(out, overwrite)
    (out / MARKER_NAME).write_text(json.dumps({"schema": SCHEMA, "part": Path(step).name, "job": vars(job)}, indent=2) + "\n",
                                   encoding="utf-8")

    def moris(source: Path, options: Sequence[str] = ()) -> dict:
        return _moris(source, command, timeout, options)

    say("Reading the STEP file")
    started = time.monotonic()
    try:
        model = import_step(step, out / "model", grid_size=job.cell_size, units=job.units)
    except StepError as error:
        raise JobError(str(error)) from error
    design, regions = _add_job(out / "model", model, job)
    seconds = {"import": time.monotonic() - started}
    # Bodies that touch or overlap share volume, so only a single one can be compared.
    volume = model["bodies"][0]["exact_volume"] if len(model["bodies"]) == 1 else None
    numbers, result = _analyse(out / "model" / "design.json", out / "case", job, volume, moris, say)
    report = {
        "schema": SCHEMA,
        "part": Path(step).name,
        "name": design["name"],
        "material": job.material,
        "units": job.units,
        "cell_size": model["grid_size"],
        "elements": design["domain"]["elements"],
        "processes": processes,
        "regions": regions,
        **numbers,
        "seconds": seconds | numbers["seconds"],
        "warnings": [*model["warnings"], *numbers["warnings"]],
        "files": {"design": "model/design.json", **numbers["files"]},
    }
    better = None
    if job.optimize is not None:
        report["optimized"], better = _optimize(out, job, compiler, numbers, moris, say)
    say("Writing the report")
    write_report(report, result, out, better)
    (out / REPORT_NAME).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def _analyse(design: Path, folder: Path, job: Job, volume: float | None, moris: Callable[..., dict],
             say: Callable[[str], None]) -> tuple[dict, Result]:
    """Write the case of a design to ``folder``, check its mesh and run it. ``volume`` is that of the CAD part."""
    say("Writing the Moris input")
    started = time.monotonic()
    try:
        case = build_case(TEMPLATE, design, folder, job.options, xml=True)
    except CaseError as error:
        raise JobError(str(error)) from error
    seconds = {"case": time.monotonic() - started}

    say("Checking the mesh")
    source, metres = folder / case["source"], UNITS[job.units]
    checked = moris(source, ["--check-geometry"])
    if "geometry" not in checked:
        raise JobError("this Moris cannot check a geometry; it needs a build of the develop branch")
    geometry, found = _compare(checked["geometry"], volume, case)
    warnings = [*case["warnings"], *found]
    for warning in warnings:
        say(f"  warning: {warning}")

    say("Running the analysis")
    run = moris(source)
    seconds |= {"check": checked["seconds"], "analysis": run["seconds"]}
    result = read_result(folder / case["outputs"][0]["path"], metres)
    return {
        "geometry": geometry,
        "strain_energy_J": dict(zip(case["criteria"], run["criteria"]))["IQIStrainEnergy"] * metres,
        "largest_displacement_mm": result.largest_displacement,
        "largest_stress_MPa": result.largest_stress,
        "seconds": {name: round(value, 2) for name, value in seconds.items()},
        "warnings": warnings,
        "files": {"input": f"{folder.name}/{case['source']}", "result": f"{folder.name}/{case['outputs'][0]['path']}"},
    }, result


def _optimize(out: Path, job: Job, compiler: list[str], full: dict, moris: Callable[..., dict],
              say: Callable[[str], None]) -> tuple[dict, Result | None]:
    """The optimized part: its numbers, as in ``full`` for the part itself, and its result, or None if no usable shape was found."""
    say("Optimizing, which takes many times longer than one analysis")
    metres = UNITS[job.units]
    found = optimize(out / "model" / "design.json", out, dict(job.optimize), compiler, job.units,
                     full["strain_energy_J"] / metres, moris)
    entry = {
        "history": [{"strain_energy_J": step["strain_energy"] * metres, "volume": step["volume"]} for step in found["history"]],
        "seconds": {name: round(value, 2) for name, value in found["seconds"].items()},
        "warnings": found["warnings"],
        "files": {},
    }
    result = None
    if found["design"]:
        say("Analysing the optimized shape")
        try:
            numbers, result = _analyse(found["design"], out / "optimized", job, found["volume"]["after"], moris, say)
        except JobError as error:
            entry["warnings"].append(f"the optimized shape could not be analysed: {error}")
        else:
            entry |= numbers | {"seconds": entry["seconds"] | numbers["seconds"],
                                "warnings": entry["warnings"] + numbers["warnings"] + _changed_faces(numbers, full, job)}
        entry["files"]["stl"] = str(found["stl"].relative_to(out))
    return entry, result


def _changed_faces(numbers: dict, full: dict, job: Job) -> list[str]:
    """A warning for each loaded or held face that has another area than in the full part."""
    warnings, kinds = [], {region["id"]: region["kind"] for region in job.regions}
    for name, area in numbers["geometry"]["areas"].items():
        before, after = full["geometry"]["areas"][name]["mesh"], area["mesh"]
        if not math.isclose(after, before, rel_tol=AREA_LIMIT):
            load = {"force": "; the total force is the same", "fixed": ""}.get(kinds[name], ", and its load changes with it")
            warnings.append(f"region {name!r} has {after / before - 1:+.1%} area compared with the full part{load}")
    return warnings


def _prepare(out: Path, overwrite: bool) -> None:
    """Make ``out`` ready. Only the files of an earlier run, which left its marker there, are ever deleted."""
    if out.exists() and any(out.iterdir()):
        if not _is_marker(out / MARKER_NAME):
            raise JobError(f"{out} has other files in it; choose a new folder")
        if not overwrite:
            raise JobError(f"{out} has the results of an earlier run; choose a new folder or allow overwriting")
        for name in ("model", "case", "shape", "clean", "optimized"):
            shutil.rmtree(out / name, ignore_errors=True)
        for name in (REPORT_NAME, "report.md", "result.png", "optimized.png", "history.png"):
            (out / name).unlink(missing_ok=True)
    out.mkdir(parents=True, exist_ok=True)


def _is_marker(path: Path) -> bool:
    try:
        return json.loads(path.read_text(encoding="utf-8")).get("schema") == SCHEMA
    except (OSError, ValueError, AttributeError):
        return False


def _add_job(folder: Path, model: dict, job: Job) -> tuple[dict, list[dict]]:
    """Put the material and the regions into the design file. Returns the design, and the regions with their CAD faces."""
    path = folder / "design.json"
    design = json.loads(path.read_text(encoding="utf-8"))
    bodies = {body["id"]: body for body in model["bodies"]}
    for solid in design["solids"]:
        solid["material"] = job.material
    if job.materials:
        design["materials"] = job.materials
    summary = []
    for region in job.regions:
        name = region.get("body") or (next(iter(bodies)) if len(bodies) == 1 else None)
        if name not in bodies:
            raise JobError(f"region {region['id']!r}: body must be one of {', '.join(bodies)}")
        filters = {FACE_FILTERS[key]: value for key, value in region["faces"].items()}
        try:
            picked = select_faces(bodies[name]["faces"], **filters)
        except StepError as error:
            raise JobError(f"region {region['id']!r}: {error}") from error
        if not picked["faces"]:
            raise JobError(f"region {region['id']!r}: no face of {name} matches {json.dumps(region['faces'])}; "
                           f"python -m moris_cad.step inspect {design['source']['file']} --units {job.units} lists them")
        entry = {"id": region["id"], "kind": region["kind"], "solid": name, "selector": picked["selector"]}
        if "value" in region:
            entry["value"] = region["value"]
        design["regions"].append(entry)
        places = [_place(Path(bodies[name]["obj"]), select_faces(bodies[name]["faces"], face_ids=[face])["selector"]["ids"])
                  for face in picked["faces"]]
        summary.append({"id": region["id"], "kind": region["kind"], "value": region.get("value"), "faces": picked["faces"],
                        "places": places})
    path.write_text(json.dumps(design, indent=2) + "\n", encoding="utf-8")
    return design, summary


def _place(obj: Path, triangles: list[int]) -> dict:
    """Area, middle and mean outward normal of some triangles."""
    lines = [line.split() for line in obj.read_text(encoding="utf-8").splitlines()]
    vertices = np.array([line[1:4] for line in lines if line[0] == "v"], float)
    corners = vertices[np.array([line[1:4] for line in lines if line[0] == "f"], int)[triangles] - 1]
    normals = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]) / 2
    areas = np.linalg.norm(normals, axis=1)
    return {"area": float(areas.sum()), "center": (areas @ corners.mean(axis=1) / areas.sum()).tolist(),
            "normal": (normals.sum(axis=0) / areas.sum()).tolist()}


def _moris(source: Path, command: list[str], timeout: float | None, options: Sequence[str] = ()) -> dict:
    run = run_moris(source, source.parent, command=command, timeout=timeout, options=options)
    if run["status"] != "ok":
        raise JobError(f"{run['message']}\nThe log is {source.parent / run['log']}")
    return run


def _compare(measured: dict, exact: float | None, case: dict) -> tuple[dict, list[str]]:
    """Volume and loaded areas in the mesh against the CAD part, and what deserves a warning."""
    phase = next(int(number) for number, name in case["phases"].items() if name != "void")
    volume = next((entry["measure"] for entry in measured["phases"] if entry["phase"] == phase), 0.0)
    if volume <= 0:
        raise JobError("the part is not in the mesh; use smaller cells")
    warnings = list(measured.get("findings", []))
    if exact and abs(volume / exact - 1) > VOLUME_LIMIT:
        warnings.append(f"the part in the mesh has {volume / exact - 1:+.1%} volume compared with the CAD part; use smaller cells")
    areas, sizes = {}, {entry["name"]: entry["measure"] for entry in measured["sets"]}
    for region in case["regions"]:
        area = sum(sizes.get(name, 0.0) for name in region["mesh_set_names"])
        areas[region["id"]] = {"mesh": area, "cad": region.get("expected_area")}
        if area <= 0:
            raise JobError(f"region {region['id']!r} is not in the mesh; use smaller cells")
        expected = region.get("expected_area")
        if expected and not math.isclose(area, expected, rel_tol=AREA_LIMIT):
            warnings.append(f"region {region['id']!r} has {area / expected - 1:+.1%} area in the mesh compared with the CAD face")
    return {"volume": {"mesh": volume, "cad": exact}, "areas": areas}, warnings
