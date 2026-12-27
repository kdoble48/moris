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
from .report import write_report
from .results import read_result

TEMPLATE = "linear_elasticity"
# The marker is written first and has the job in it. It is what tells a folder of this command from a person's own.
SCHEMA, MARKER_NAME, REPORT_NAME = "moris-cad-run/1", "moris-cad-run.json", "report.json"
# Larger differences between the mesh and the CAD part get a warning.
VOLUME_LIMIT, AREA_LIMIT = 0.02, 0.01


def run_part(step: str | Path, job: str | Path | Mapping | Job, out: str | Path, *, command: Sequence[str] | None = None,
             processes: int = 1, overwrite: bool = False, timeout: float | None = None,
             say: Callable[[str], None] = lambda text: None) -> dict:
    """Analyse the part in ``step`` as ``job`` says, and return the report that is written to ``out``.

    ``command`` starts Moris, by default ``$MORIS_BIN`` or ``moris``. ``say`` gets a line before each step.
    A fault in the job, the part or the run raises :class:`JobError`.
    """
    job = job if isinstance(job, Job) else load_job(job)
    if processes < 1:
        raise JobError("processes must be at least 1")
    command = list(command or shlex.split(os.environ.get("MORIS_BIN", "")) or ["moris"])
    if processes > 1:
        command = ["mpirun", "-np", str(processes), *command]
    out = Path(out).resolve()
    _prepare(out, overwrite)
    (out / MARKER_NAME).write_text(json.dumps({"schema": SCHEMA, "part": Path(step).name, "job": vars(job)}, indent=2) + "\n",
                                   encoding="utf-8")
    seconds: dict[str, float] = {}

    try:
        say("Reading the STEP file")
        started = time.monotonic()
        model = import_step(step, out / "model", grid_size=job.cell_size, units=job.units)
        design, regions = _add_job(out / "model", model, job)
        seconds["import"] = time.monotonic() - started

        say("Writing the Moris input")
        started = time.monotonic()
        case = build_case(TEMPLATE, out / "model" / "design.json", out / "case", job.options, xml=True)
        seconds["case"] = time.monotonic() - started
    except (StepError, CaseError) as error:
        raise JobError(str(error)) from error
    warnings = [*model["warnings"], *case["warnings"]]

    say("Checking the mesh")
    source = out / "case" / case["source"]
    checked = _moris(source, command, timeout, ["--check-geometry"])
    seconds["check"] = checked["seconds"]
    geometry, found = _compare(checked["geometry"], model, case)
    warnings += found
    for warning in warnings:
        say(f"  warning: {warning}")

    say(f"Running Moris on {processes} process{'es' if processes > 1 else ''}")
    run = _moris(source, command, timeout)
    seconds["analysis"] = run["seconds"]

    say("Writing the report")
    result = read_result(source.parent / case["outputs"][0]["path"], UNITS[job.units])
    criteria = dict(zip(case["criteria"], run["criteria"]))
    report = {
        "schema": SCHEMA,
        "part": Path(step).name,
        "name": design["name"],
        "material": job.material,
        "units": job.units,
        "cell_size": model["grid_size"],
        "elements": design["domain"]["elements"],
        "processes": processes,
        "geometry": geometry,
        "regions": regions,
        "strain_energy_J": criteria["IQIStrainEnergy"] * UNITS[job.units],
        "largest_displacement_mm": result.largest_displacement,
        "largest_stress_MPa": result.largest_stress,
        "seconds": {name: round(value, 2) for name, value in seconds.items()},
        "warnings": warnings,
        "files": {"design": "model/design.json", "input": f"case/{case['source']}",
                  "result": f"case/{case['outputs'][0]['path']}"},
    }
    write_report(report, result, out)
    (out / REPORT_NAME).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def _prepare(out: Path, overwrite: bool) -> None:
    """Make ``out`` ready. Only the files of an earlier run, which left its marker there, are ever deleted."""
    if out.exists() and any(out.iterdir()):
        if not _is_marker(out / MARKER_NAME):
            raise JobError(f"{out} has other files in it; choose a new folder")
        if not overwrite:
            raise JobError(f"{out} has the results of an earlier run; choose a new folder or allow overwriting")
        for name in ("model", "case"):
            shutil.rmtree(out / name, ignore_errors=True)
        for name in (REPORT_NAME, "report.md", "result.png"):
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
    if options and "geometry" not in run:
        raise JobError("this Moris cannot check a geometry; it needs a build of the develop branch")
    return run


def _compare(measured: dict, model: dict, case: dict) -> tuple[dict, list[str]]:
    """Volume and loaded areas in the mesh against the CAD part, and what deserves a warning."""
    phase = next(int(number) for number, name in case["phases"].items() if name != "void")
    volume = next((entry["measure"] for entry in measured["phases"] if entry["phase"] == phase), 0.0)
    if volume <= 0:
        raise JobError("the part is not in the mesh; use smaller cells")
    exact = sum(body["exact_volume"] for body in model["bodies"])
    warnings = list(measured.get("findings", []))
    # Bodies that touch or overlap share volume, so only a single one can be compared.
    if len(model["bodies"]) == 1 and abs(volume / exact - 1) > VOLUME_LIMIT:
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
