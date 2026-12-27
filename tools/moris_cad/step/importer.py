"""Turn a STEP file into a design file, one OBJ per solid and one face map per solid."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib

from .errors import StepError
from .reader import Body, StepModel, read_step
from .recognize import describe_face, exact_volume, find_holes, recognize_primitive
from .tessellate import DEFAULT_ANGLE_DEG, boundary_faces, choose_tolerance, tessellate
from .units import units_per_mm

FACES_SCHEMA = "moris-cad-faces/1"
# Without a grid size, assume this many elements along the longest side.
DEFAULT_ELEMENTS = 30
# Moris tests every facet for each ray, so a large count is worth a warning.
MANY_TRIANGLES = 100_000

# How each reported quantity changes when the length unit changes.
_LENGTHS = {
    "point", "center", "apex", "ends", "end_radii", "radius", "major_radius", "minor_radius",
    "height", "depth", "size",
}  # fmt: skip


def import_step(
    step_path: str | Path,
    out_dir: str | Path,
    grid_size: float | None = None,
    units: str = "m",
    tolerance: float | None = None,
    angle_deg: float = DEFAULT_ANGLE_DEG,
    analytic: bool = False,
    overwrite: bool = False,
) -> dict:
    """Import `step_path` into `out_dir` and return a report.

    Lengths (`grid_size`, `tolerance` and everything written) are in `units`. With `analytic`, bodies
    that are simple primitives enter the design as primitives; their mesh is still written.
    An existing design is only replaced with `overwrite`, because it may hold regions added by hand.
    """
    scale = units_per_mm(units)
    if tolerance is not None and not (math.isfinite(tolerance) and tolerance > 0.0):
        raise StepError(f"the tolerance must be a positive length, not {tolerance}")
    if not 0.0 < angle_deg <= 90.0:
        raise StepError(f"the angle between facets must be above 0 and at most 90 degrees, not {angle_deg}")

    out_dir = Path(out_dir)
    design_path = out_dir / "design.json"
    if design_path.exists() and not overwrite:
        raise StepError(f"{design_path} already exists; allow overwriting to replace it and its regions")

    model = read_step(step_path)
    if grid_size is None:
        grid_size = _model_extent(model) * scale / DEFAULT_ELEMENTS
    chosen = choose_tolerance(grid_size) if tolerance is None else tolerance

    out_dir.mkdir(parents=True, exist_ok=True)
    warnings = list(model.warnings)
    solids, reports, bounds = [], [], []
    for body in model.bodies:
        solid, report, box = _import_body(body, out_dir, chosen, angle_deg, scale, units, analytic, warnings)
        solids.append(solid)
        reports.append(report)
        bounds.append(box)

    ids = [s["id"] for s in solids]
    low = np.min([b[0] for b in bounds], axis=0)
    high = np.max([b[1] for b in bounds], axis=0)
    design = {
        "schema": "moris-cad/1",
        "name": model.source.stem,
        "units": units,
        "dimension": 3,
        "parameters": {},
        "solids": solids,
        "csg": ids[0] if len(ids) == 1 else {"op": "union", "args": ids},
        "regions": [],
        "domain": _domain(low, high, grid_size),
        "source": {"file": model.source.name, "file_units": model.file_units, "tolerance": chosen},
    }
    design_path.write_text(json.dumps(design, indent=2) + "\n")
    return {
        "design": str(design_path),
        "units": units,
        "file_units": model.file_units,
        "grid_size": grid_size,
        "tolerance": chosen,
        "bodies": reports,
        "warnings": warnings,
    }


def inspect_step(step_path: str | Path, units: str = "m") -> dict:
    """Describe the bodies, holes and faces of a STEP file without writing anything."""
    scale = units_per_mm(units)
    model = read_step(step_path)
    bodies = []
    for body in model.bodies:
        details = _analyze(body, boundary_faces(body.shape), scale)
        bodies.append({"id": body.id, "path": body.path, **details})
    return {
        "file": str(model.source),
        "file_units": model.file_units,
        "units": units,
        "bodies": bodies,
        "warnings": model.warnings,
    }


def _import_body(body: Body, out_dir, tolerance, angle_deg, scale, units, analytic, warnings):
    mesh = tessellate(body.shape, tolerance / scale, angle_deg)
    if bad := mesh.bad_edges():
        raise StepError(
            f"body '{body.id}' did not triangulate into a closed surface ({bad} bad edges). "
            "Its faces may not share edges in the STEP file; repair it in the CAD system."
        )
    details = _analyze(body, mesh.faces, scale)
    volume = mesh.volume() * scale**3
    error = volume / details["volume"] - 1.0

    if collapsed := mesh.collapsed_triangles():
        warnings.append(
            f"body '{body.id}': {collapsed} triangles have no area in single precision, "
            "which Moris uses to read OBJ files; use a larger tolerance"
        )
    if len(mesh.triangles) > MANY_TRIANGLES:
        warnings.append(
            f"body '{body.id}' has {len(mesh.triangles)} triangles and Moris tests every one for each ray; "
            "consider a larger tolerance"
        )

    vertices = mesh.vertices * scale
    obj_path = out_dir / f"{body.id}.obj"
    write_obj(obj_path, vertices, mesh.triangles)

    counts = np.bincount(mesh.triangle_face, minlength=len(mesh.faces)).tolist()
    for face, count in zip(details["faces"], counts):
        face["triangle_count"] = count
    faces_path = out_dir / f"{body.id}.faces.json"
    sidecar = {
        "schema": FACES_SCHEMA,
        "obj": obj_path.name,
        "units": units,
        "body": {"id": body.id, "name": body.name, "path": body.path},
        "faces": details["faces"],
        "holes": details["holes"],
        "triangle_face": mesh.triangle_face.tolist(),
    }
    faces_path.write_text(json.dumps(sidecar) + "\n")

    primitive = details["primitive"]
    solid = {"id": body.id, "kind": "mesh", "file": obj_path.name}
    if analytic and primitive:
        solid = {"id": body.id, **primitive}
    solid["step"] = {"mesh": obj_path.name, "faces": faces_path.name, "path": body.path}
    report = {
        "id": body.id,
        "path": body.path,
        "obj": str(obj_path),
        "faces": str(faces_path),
        "face_count": len(mesh.faces),
        "triangle_count": len(mesh.triangles),
        "volume": volume,
        "exact_volume": details["volume"],
        "relative_volume_error": error,
        "holes": details["holes"],
        "primitive": primitive,
    }
    return solid, report, (vertices.min(axis=0), vertices.max(axis=0))


def _analyze(body: Body, shapes, scale) -> dict:
    """Faces, holes, volume and matching primitive of a body, in output units."""
    faces = [describe_face(face) for face in shapes]
    volume = exact_volume(body.shape)
    holes = find_holes(body.shape, faces)
    primitive = recognize_primitive(faces, volume)
    return {
        "volume": volume * scale**3,
        "primitive": _rescale(primitive, scale),
        "holes": _rescale(holes, scale),
        "faces": [{"id": i, **_rescale(f, scale)} for i, f in enumerate(faces)],
    }


def _rescale(value, scale, key=None):
    """Convert every length and area in a nested description."""
    if isinstance(value, dict):
        return {k: _rescale(v, scale, k) for k, v in value.items()}
    if isinstance(value, list):
        return [_rescale(v, scale, key) for v in value]
    if key in _LENGTHS:
        return value * scale
    if key == "area":
        return value * scale**2
    return value


def write_obj(path: Path, vertices: np.ndarray, triangles: np.ndarray) -> None:
    """Write the only OBJ dialect the Moris loader reads: single spaces, no slashes, triangles."""
    with open(path, "w", newline="\n") as file:
        # Moris takes the dimension from the number of spaces, so nothing may follow the numbers.
        file.writelines(f"v {x:.12g} {y:.12g} {z:.12g}\n" for x, y, z in vertices.tolist())
        file.writelines(f"f {a} {b} {c}\n" for a, b, c in (triangles + 1).tolist())


def _model_extent(model: StepModel) -> float:
    box = Bnd_Box()
    for body in model.bodies:
        BRepBndLib.AddOptimal_s(body.shape, box, False, False)
    low, high = box.CornerMin(), box.CornerMax()
    return max(high.X() - low.X(), high.Y() - low.Y(), high.Z() - low.Z())


def _domain(low, high, grid_size) -> dict:
    """A starting background grid. The offset is uneven so that flat faces rarely meet a grid plane."""
    elements = [math.ceil(e / grid_size - 1e-9) + 5 for e in (high - low)]
    return {
        "origin": (low - 2.37 * grid_size).tolist(),
        "size": [n * grid_size for n in elements],
        "elements": elements,
        "initial_refinement": 0,
        "interface_refinement": 0,
    }


def load_faces(faces_path: str | Path) -> dict:
    """Read a face map and check that it still belongs to the OBJ beside it."""
    faces_path = Path(faces_path)
    data = json.loads(faces_path.read_text())
    if data.get("schema") != FACES_SCHEMA:
        raise StepError(f"{faces_path.name} is not a face map written by this importer")
    obj_path = faces_path.parent / data["obj"]
    if obj_path.is_file():
        with open(obj_path) as file:
            count = sum(line.startswith("f ") for line in file)
        if count != len(data["triangle_face"]):
            raise StepError(
                f"{obj_path.name} has {count} triangles but {faces_path.name} describes "
                f"{len(data['triangle_face'])}; import the STEP file again"
            )
    return data


def select_faces(
    faces_path: str | Path,
    face_ids: list[int] | None = None,
    surface: str | None = None,
    radius: float | None = None,
    normal: list[float] | None = None,
    near: list[float] | None = None,
) -> dict:
    """Build a `face_ids` selector for a design region from original CAD faces.

    The filters combine: a face must match all that are given. `normal` compares plane normals only.
    `near` is a point, and keeps the one face closest to it among those that match the other filters.
    """
    data = load_faces(faces_path)
    if face_ids is None and surface is None and radius is None and normal is None and near is None:
        raise StepError("give at least one filter: face_ids, surface, radius, normal or near")
    known = range(len(data["faces"]))
    if unknown := [i for i in face_ids or [] if i not in known]:
        raise StepError(f"unknown face ids {unknown}; this body has faces 0 to {len(known) - 1}")

    target = None
    if normal is not None:
        target = np.array(normal, float)
        if target.shape != (3,) or not np.linalg.norm(target) > 0:
            raise StepError("the normal must be three numbers that are not all zero")
        target /= np.linalg.norm(target)
    matches = []
    for face in data["faces"]:
        if face_ids is not None and face["id"] not in face_ids:
            continue
        if surface is not None and face["surface"] != surface:
            continue
        if radius is not None and not math.isclose(face.get("radius", math.nan), radius, rel_tol=1e-4):
            continue
        if target is not None and not np.dot(face.get("normal", [0, 0, 0]), target) > 1.0 - 1e-6:
            continue
        matches.append(face["id"])
    if near is not None and matches:
        matches = [_nearest_face(Path(faces_path).parent / data["obj"], data["triangle_face"], matches, near)]
    chosen = np.isin(data["triangle_face"], matches)
    return {
        "faces": matches,
        "selector": {"type": "face_ids", "ids": np.flatnonzero(chosen).tolist()},
    }


def _nearest_face(obj_path: Path, triangle_face: list[int], matches: list[int], near: list[float]) -> int:
    """The face in `matches` whose triangles come closest to the point `near`."""
    point = np.array(near, float)
    if point.shape != (3,) or not np.isfinite(point).all():
        raise StepError("near must be a point with three numbers")
    if not obj_path.is_file():
        raise StepError(f"{obj_path.name} is missing beside the face map; near needs the mesh")
    lines = [line.split() for line in obj_path.read_text().splitlines()]
    vertices = np.array([line[1:4] for line in lines if line[0] == "v"], float)
    triangles = np.array([line[1:4] for line in lines if line[0] == "f"], int) - 1
    distance = _distance_to_triangles(point, vertices[triangles])
    owner = np.array(triangle_face)
    closest = {face: distance[owner == face].min() for face in matches}
    first, *others = sorted(matches, key=closest.get)
    size = np.ptp(vertices, axis=0).max()
    if others and closest[others[0]] - closest[first] <= 1e-9 * size:
        raise StepError(f"faces {first} and {others[0]} are equally near to {point.tolist()}; "
                        "choose a point on the face, away from its edges, or add a filter")
    return first


def _distance_to_triangles(point: np.ndarray, corners: np.ndarray) -> np.ndarray:
    """Distance from `point` to each triangle, whose corners have the shape (triangles, 3, 3)."""
    sides = np.roll(corners, -1, axis=1) - corners
    offsets = point - corners
    lengths = np.maximum((sides**2).sum(-1), 1e-300)
    along = np.clip((offsets * sides).sum(-1) / lengths, 0.0, 1.0)
    to_edges = np.linalg.norm(offsets - along[..., None] * sides, axis=-1).min(axis=1)
    normals = np.cross(sides[:, 0], sides[:, 1])
    normals /= np.maximum(np.linalg.norm(normals, axis=1, keepdims=True), 1e-300)
    inside = (np.einsum("tij,tj->ti", np.cross(sides, offsets), normals) >= 0.0).all(axis=1)
    to_planes = np.abs((offsets[:, 0] * normals).sum(-1))
    return np.where(inside, to_planes, to_edges)
