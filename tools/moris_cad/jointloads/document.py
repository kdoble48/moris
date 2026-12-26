"""The joints file that goes in, the joint loads file that comes out, and the checks on both."""

import hashlib
import json
import re
from pathlib import Path

import jsonschema
import numpy as np

from ..results import exodus
from . import __version__, field, loads

SCHEMAS = Path(__file__).parent / "schemas"
ENERGY_GLOBAL, VOLUME_GLOBAL = "STRAIN_ENERGY", "VOLUME"
FIELD_TOLERANCE = 0.01  # share by which energy and volume may differ from Moris's own before a warning

CONVENTION = [
    "Every force and moment is that of the joint on the part, for the whole part: mirror images at symmetry planes are listed.",
    "Positions and directions use the axes of the Moris model. Positions are in metres.",
    "A moment is taken about the position of its joint.",
    "The axis of a joint points from the surface the part is mounted on into the part. "
    "tension_N is the force that pulls the part against the axis, toward that surface. "
    "A negative tension_N means that the surface pushes on the part.",
    "The forces come from a linear elastic model. They hold no preload, slip, prying or contact unless the model has them.",
]


class JointsError(ValueError):
    """The joints file, the result or an option is wrong."""


def _schema(name: str) -> dict:
    return json.loads((SCHEMAS / name).read_text())


def _problems(document, schema_name: str) -> list[str]:
    validator = jsonschema.Draft202012Validator(_schema(schema_name))
    found = sorted(validator.iter_errors(document), key=lambda error: list(error.absolute_path))
    return [f"{'/'.join(str(part) for part in error.absolute_path) or 'file'}: {error.message}" for error in found]


def _digest(path: Path) -> dict:
    data = Path(path).read_bytes()
    return {"file": Path(path).name, "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}


def _numbers(values, scale: float = 1.0) -> list[float]:
    """Plain floats for JSON, with the noise of the last digits removed and no negative zero."""
    return [float(f"{value * scale:.10g}") + 0.0 for value in values]


def _number(value: float, scale: float = 1.0) -> float:
    return float(f"{value * scale:.10g}") + 0.0


def load_joints(path) -> dict:
    """Read a joints file and check it."""
    try:
        joints = json.loads(Path(path).read_text())
    except (OSError, json.JSONDecodeError) as error:
        raise JointsError(f"cannot read the joints file {path}: {error}") from error
    problems = _problems(joints, "joints.schema.json")
    if not problems:
        names = [joint["name"] for joint in joints["joints"]]
        problems += [f"joint name {name!r} is used twice" for name in sorted(set(names)) if names.count(name) > 1]
        suffixes = [plane.get("mirror_suffix", "_mirror") for plane in joints.get("symmetry", [])]
        if len(set(suffixes)) < len(suffixes):
            problems.append("two symmetry planes need two different values of mirror_suffix")
    if problems:
        raise JointsError(f"the joints file {path} is not valid:\n  " + "\n  ".join(problems))
    return joints


def read_moris_log(path) -> dict:
    """Version and wall time from the log that Moris prints."""
    text = Path(path).read_text(errors="replace")
    revision = re.search(r"GIT revision\s*:\s*([0-9a-f]{7,40})", text)
    branch = re.search(r"GIT branch\s*:\s*(\S+)", text)
    seconds = re.findall(r"ElapsedWallTime\s*=\s*([0-9.eE+-]+)", text)
    version = None
    if revision:
        version = revision.group(1) + (f" ({branch.group(1)})" if branch else "")
    return {"moris_version": version, "seconds": float(seconds[-1]) if seconds else None}


def _step(result, iteration):
    try:
        steps = exodus.find_steps(result)
    except (OSError, ValueError) as error:
        raise JointsError(f"cannot read the result {result}: {error}") from error
    if not steps:
        raise JointsError(f"no result found at {result}")
    if iteration is None:
        return steps[-1]
    chosen = [step for step in steps if step.iteration == iteration]
    if not chosen:
        raise JointsError(f"the result has no iteration {iteration}; it has {sorted({s.iteration for s in steps})}")
    return chosen[-1]


def _whole_part(totals: field.Totals, planes: list[dict]) -> tuple[float, float, np.ndarray, int]:
    """Volume, strain energy and center of the whole part, and how many copies of the model it is."""
    center = totals.first_moment / totals.volume
    copies = 1
    for plane in planes:
        point, normal = np.asarray(plane["point"], dtype=float), loads.regions._unit(plane["normal"])
        center = center - ((center - point) @ normal) * normal
        copies *= 2
    return totals.volume * copies, totals.strain_energy * copies, center, copies


def export(
    joints_path,
    result,
    *,
    iteration: int | None = None,
    run_json=None,
    moris_input=None,
    moris_log=None,
    moris_version: str | None = None,
    run_seconds: float | None = None,
    tolerance: float | None = None,
) -> dict:
    """Read the joint loads of one load case from a Moris result. Returns the joint loads document."""
    joints = load_joints(joints_path)
    length, force_unit = joints["model_units"]["length_m"], joints["model_units"]["force_N"]
    moment_unit, material = force_unit * length, joints["material"]
    planes = joints.get("symmetry", [])
    tolerance = joints.get("tolerance", 0.001) if tolerance is None else tolerance
    load_tolerance = joints.get("applied_load_tolerance", 0.01)

    step = _step(result, iteration)
    mesh = exodus.read_step(step)
    try:
        fld = field.build(
            mesh,
            young=material["youngs_modulus_Pa"] * length**2 / force_unit,
            poisson=material["poisson_ratio"],
            blocks=tuple(joints.get("blocks", ["*"])),
            displacement=joints.get("displacement"),
            thickness=joints.get("thickness", 1.0),
            plane=joints.get("plane", "stress"),
            grid=joints.get("grid"),
        )
        weights = loads.site_weights(joints["joints"], fld)
    except ValueError as error:
        raise JointsError(str(error)) from error
    size = float(np.ptp(fld.sites[fld.used_sites()], axis=0).max())
    errors, warnings = loads.region_problems(joints["joints"], weights, fld, planes)
    modeled, totals = loads.integrate(joints["joints"], fld, weights)
    whole = loads.unfold(modeled, joints["joints"], planes, size)
    names = [load.name for load in whole]
    twice = sorted({name for name in names if names.count(name) > 1})
    if twice:
        raise JointsError(
            f"the mirror image of a joint gets the name {twice[0]!r}, which another joint already has; "
            "rename a joint or set mirror_suffix on the symmetry plane"
        )
    balance = loads.balance(whole, tolerance)
    volume, energy, center, copies = _whole_part(totals, planes)

    if fld.quadratic_blocks:
        warnings.append(f"blocks {fld.quadratic_blocks} have midside nodes; only their corner nodes were used")
    if fld.skipped_no_value:
        warnings.append(f"{fld.skipped_no_value} elements of the chosen blocks have no displacement and were left out")
    if fld.cells_not_rebuilt:
        warnings.append(
            f"{fld.cells_not_rebuilt} cut cells could not be rebuilt and were read element by element, which is less exact"
        )
    if fld.grid is None and fld.elements_by_mode("element") and any(g.rule.nodes == fld.dim + 1 for g in fld.groups):
        warnings.append("the background grid is not known, so cut cells were read element by element; give 'grid' in the joints file")
    for name, mine in ((ENERGY_GLOBAL, totals.strain_energy), (VOLUME_GLOBAL, totals.volume)):
        theirs = mesh.globals.get(name)
        if theirs and abs(mine / theirs - 1.0) > FIELD_TOLERANCE:
            warnings.append(
                f"{name} read from the stress is {mine:.6g} in model units and Moris reports {theirs:.6g} "
                f"({100.0 * (mine / theirs - 1.0):+.1f} %); check the material, the blocks and what Moris counts"
            )

    specs = {joint["name"]: joint for joint in joints["joints"]}
    listed = []
    for load in whole:
        entry = {
            "name": load.name,
            "kind": load.kind,
            "position_m": _numbers(load.position, length),
            "axis": None if load.axis is None else _numbers(load.axis),
            "force_N": _numbers(load.force, force_unit),
            "moment_Nm": _numbers(load.moment, moment_unit),
        }
        if load.axis is not None:
            along, about = float(load.force @ load.axis), float(load.moment @ load.axis)
            entry["tension_N"] = _number(-along, force_unit)
            entry["shear_N"] = _number(np.linalg.norm(load.force - along * load.axis), force_unit)
            entry["torsion_Nm"] = _number(about, moment_unit)
            entry["bending_Nm"] = _number(np.linalg.norm(load.moment - about * load.axis), moment_unit)
        entry["mirror_of"] = load.mirror_of
        entry["halves_added"] = load.copies
        if "notes" in specs[load.mirror_of or load.name]:
            entry["notes"] = specs[load.mirror_of or load.name]["notes"]
        listed.append(entry)

    applied = []
    for load in whole:
        spec = specs.get(load.name, {})
        if load.mirror_of is None and "applied_force_N" in spec:
            meant = np.asarray(spec["applied_force_N"], dtype=float)
            found = load.force * force_unit
            difference = float(np.linalg.norm(found - meant))
            ratio = difference / float(np.linalg.norm(meant)) if np.linalg.norm(meant) > 0.0 else float(difference > 0.0)
            applied.append(
                {
                    "joint": load.name,
                    "applied_force_N": _numbers(meant),
                    "joint_force_N": _numbers(found),
                    "difference_N": _number(difference),
                    "ratio": _number(ratio),
                    "tolerance": load_tolerance,
                    "within_tolerance": bool(ratio <= load_tolerance),
                }
            )

    run = None
    if run_json is not None:
        try:
            record = json.loads(Path(run_json).read_text())
        except (OSError, json.JSONDecodeError) as error:
            raise JointsError(f"cannot read the run record {run_json}: {error}") from error
        run = {"status": record.get("status"), "exit_code": record.get("exit_code"), "seconds": record.get("seconds")}
    if moris_log is not None:
        try:
            log = read_moris_log(moris_log)
        except OSError as error:
            raise JointsError(f"cannot read the Moris log {moris_log}: {error}") from error
        moris_version = moris_version or log["moris_version"]
        run_seconds = log["seconds"] if run_seconds is None else run_seconds
    if run_seconds is not None:
        run = {**(run or {"status": None, "exit_code": None}), "seconds": float(run_seconds)}

    checks = [
        {
            "name": "regions",
            "passed": not errors,
            "detail": "; ".join(errors) or "every joint region holds part of the model and stays clear of the other joints",
        },
        {
            "name": "balance",
            "passed": balance["balanced"],
            "detail": (
                (
                    f"the joint forces fail to balance by {100.0 * balance['force_ratio']:.3g} % of the force passing "
                    f"through the part and the moments by {100.0 * balance['moment_ratio']:.3g} %; "
                    f"the limit is {100.0 * tolerance:g} %"
                )
                if balance["loaded"]
                else "every joint force is zero: no load passes through the part, so there is nothing to hand on"
            ),
        },
    ]
    for entry in applied:
        checks.append(
            {
                "name": f"applied_load:{entry['joint']}",
                "passed": entry["within_tolerance"],
                "detail": (
                    f"the force at {entry['joint']} differs from the load meant to act there by "
                    f"{100.0 * entry['ratio']:.3g} %; the limit is {100.0 * load_tolerance:g} %"
                ),
            }
        )
    if run is not None and run["status"] is not None:
        passed = run["status"] == "ok" and run["exit_code"] in (0, None)
        checks.append({"name": "run", "passed": passed, "detail": f"Moris reported status {run['status']!r}, exit code {run['exit_code']}"})

    document = {
        "schema": "moris-joint-loads/1",
        "name": joints["name"],
        **({"load_case": joints["load_case"]} if "load_case" in joints else {}),
        "created_by": f"moris_cad.jointloads {__version__}",
        "units": {"force": "N", "length": "m", "moment": "N m", "mass": "kg", "energy": "J"},
        "convention": CONVENTION,
        "status": "ok" if all(check["passed"] for check in checks) else "failed",
        "joints": listed,
        "balance": {
            "force_residual_N": _numbers(balance["force_residual"], force_unit),
            "force_scale_N": _number(balance["force_scale"], force_unit),
            "force_ratio": _number(balance["force_ratio"]),
            "moment_point_m": _numbers(balance["moment_point"], length),
            "moment_residual_Nm": _numbers(balance["moment_residual"], moment_unit),
            "moment_scale_Nm": _number(balance["moment_scale"], moment_unit),
            "moment_ratio": _number(balance["moment_ratio"]),
            "tolerance": tolerance,
            "balanced": balance["balanced"],
        },
        "applied_loads": applied,
        "part": {
            "volume_m3": _number(volume, length**3),
            "mass_kg": _number(volume * length**3 * material["density_kg_m3"]) if "density_kg_m3" in material else None,
            "center_of_mass_m": _numbers(center, length),
            "strain_energy_J": _number(energy, moment_unit),
            "symmetry_copies": copies,
        },
        "checks": checks,
        "warnings": warnings,
        "fingerprint": {
            "result_files": [_digest(path) for path in step.files],
            "iteration": step.iteration,
            "time": float(step.time),
            "joints_file": _digest(joints_path),
            "moris_input": None if moris_input is None else _digest(moris_input),
            "moris_version": moris_version,
            "run": run,
            "grid": {
                "nodes": int(len(mesh.coords)),
                "elements": int(fld.elements),
                "cell_size_m": None if fld.grid is None else _numbers(fld.grid.size, length),
                "cut_cells_rebuilt": fld.cells_rebuilt,
                "cut_cells_read_by_element": fld.cells_not_rebuilt,
            },
            "moris_globals": {name: float(value) for name, value in sorted(mesh.globals.items())},
            "material": material,
            "model_units": joints["model_units"],
        },
    }
    problems = _problems(document, "joint_loads.schema.json")
    if problems:  # a fault of this tool, not of the input
        raise RuntimeError("the joint loads document does not match its schema:\n  " + "\n  ".join(problems))
    return document


def _derived_problems(joint: dict) -> list[str]:
    """Faults in the values worked out from force, moment and axis."""
    if joint.get("axis") is None:
        return []
    keys = ("tension_N", "shear_N", "torsion_Nm", "bending_Nm")
    missing = [key for key in keys if key not in joint]
    if missing:
        return [f"joint {joint['name']} has an axis but no {missing[0]}"]
    axis = np.asarray(joint["axis"], dtype=float)
    if not np.linalg.norm(axis) > 0.0:
        return [f"joint {joint['name']} has an axis of length zero"]
    axis = axis / np.linalg.norm(axis)
    force, moment = np.asarray(joint["force_N"]), np.asarray(joint["moment_Nm"])
    along, about = float(force @ axis), float(moment @ axis)
    expected = {
        "tension_N": (-along, np.linalg.norm(force)),
        "shear_N": (float(np.linalg.norm(force - along * axis)), np.linalg.norm(force)),
        "torsion_Nm": (about, np.linalg.norm(moment)),
        "bending_Nm": (float(np.linalg.norm(moment - about * axis)), np.linalg.norm(moment)),
    }
    return [
        f"joint {joint['name']}: {key} is {joint[key]:g}, but force, moment and axis give {value:g}"
        for key, (value, scale) in expected.items()
        if abs(joint[key] - value) > 1e-6 * scale + 1e-9
    ]


def check(document: dict, tolerance: float | None = None) -> dict:
    """Check a joint loads document without the result it came from.

    The file must match the schema, its status must be ok and agree with its checks, every joint
    name must be used once, tension, shear, torsion and bending must follow from force, moment and
    axis, each applied load must be compared with the joint it names, and the balance is worked out
    again from the listed joints.  ``tolerance`` is the reader's own balance limit; without it the
    limit written in the file is used.  The result says which limit was used and repeats the
    warnings of the file.
    """
    problems = _problems(document, "joint_loads.schema.json")
    if problems:
        return {"passed": False, "problems": problems, "warnings": []}
    if document["status"] != "ok":
        failed = [c["name"] + ": " + c["detail"] for c in document["checks"] if not c["passed"]]
        problems.append("status is failed" + (": " + "; ".join(failed) if failed else ""))
    if (document["status"] == "ok") != all(c["passed"] for c in document["checks"]):
        problems.append("status does not agree with the checks in the file")
    names = [j["name"] for j in document["joints"]]
    problems += [f"joint name {name!r} is used twice" for name in sorted(set(names)) if names.count(name) > 1]
    problems += [
        f"joint {j['name']} is the mirror of {j['mirror_of']}, which is not listed"
        for j in document["joints"]
        if j["mirror_of"] and j["mirror_of"] not in names
    ]
    for joint in document["joints"]:
        problems += _derived_problems(joint)
    by_name = {j["name"]: j for j in document["joints"]}
    for entry in document["applied_loads"]:
        joint = by_name.get(entry["joint"])
        if joint is None:
            problems.append(f"an applied load names the joint {entry['joint']!r}, which is not listed")
            continue
        meant, found = np.asarray(entry["applied_force_N"]), np.asarray(joint["force_N"])
        size = float(np.linalg.norm(meant))
        if np.abs(found - np.asarray(entry["joint_force_N"])).max() > 1e-6 * np.linalg.norm(found) + 1e-9:
            problems.append(f"the applied load at {entry['joint']} is compared with a force that is not that joint's")
        ratio = float(np.linalg.norm(found - meant)) / size if size > 0.0 else float(np.linalg.norm(found) > 0.0)
        if (ratio <= entry["tolerance"]) != entry["within_tolerance"] or ratio > entry["tolerance"]:
            problems.append(
                f"the force at {entry['joint']} differs from the load meant to act there by {100.0 * ratio:.3g} %; "
                f"the limit in the file is {100.0 * entry['tolerance']:g} %"
            )
    listed = [
        loads.JointLoad(j["name"], j["kind"], np.array(j["position_m"]), None, np.array(j["force_N"]), np.array(j["moment_Nm"]))
        for j in document["joints"]
    ]
    used = document["balance"]["tolerance"] if tolerance is None else tolerance
    again = loads.balance(listed, used)
    if not again["loaded"]:
        problems.append("every joint force is zero: no load passes through the part")
    elif not again["balanced"]:
        problems.append(
            f"the listed joints fail to balance by {100.0 * again['force_ratio']:.3g} % in force and "
            f"{100.0 * again['moment_ratio']:.3g} % in moment; the limit is {100.0 * used:g} %"
        )
    if tolerance is None and again["balanced"] != document["balance"]["balanced"]:
        problems.append(f"the file says balanced = {document['balance']['balanced']}, and the listed joints say otherwise")
    return {
        "passed": not problems,
        "problems": problems,
        "warnings": list(document["warnings"]),
        "force_ratio": again["force_ratio"],
        "moment_ratio": again["moment_ratio"],
        "tolerance": used,
        "tolerance_from": "file" if tolerance is None else "reader",
    }


def table(document: dict) -> str:
    """The joint loads as text."""
    lines = [f"{document['name']}: {document.get('load_case', 'one load case')}   status: {document['status']}"]
    lines.append(f"{'joint':<22}{'force on the part, N':>34}{'moment, N m':>30}{'tension, N':>12}{'shear, N':>10}")
    for joint in document["joints"]:
        force = "".join(f"{value:11.1f}" for value in joint["force_N"])
        moment = "".join(f"{value:10.2f}" for value in joint["moment_Nm"])
        extra = f"{joint['tension_N']:12.1f}{joint['shear_N']:10.1f}" if "tension_N" in joint else ""
        lines.append(f"{joint['name']:<22}{force:>34}{moment:>30}{extra}")
    balance = document["balance"]
    lines.append(
        f"balance: force off by {100.0 * balance['force_ratio']:.3g} %, moment off by {100.0 * balance['moment_ratio']:.3g} %, "
        f"limit {100.0 * balance['tolerance']:g} %"
    )
    part = document["part"]
    mass = "mass not known" if part["mass_kg"] is None else f"mass {part['mass_kg']:.4g} kg"
    lines.append(f"part: {mass}, strain energy {part['strain_energy_J']:.4g} J")
    for entry in document["checks"]:
        lines.append(f"{'pass' if entry['passed'] else 'FAIL'}  {entry['name']}: {entry['detail']}")
    lines += [f"warning: {warning}" for warning in document["warnings"]]
    return "\n".join(lines)
