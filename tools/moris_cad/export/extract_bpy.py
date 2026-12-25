"""Read objects from the open Blender scene and export them. Needs `bpy`."""

import re
from pathlib import Path

import bpy
import numpy as np

from . import ExportError
from .checks import check_mesh, signed_volume
from .design import load_design, merge_design, write_design
from .primitives import KINDS, fit
from .repair import compact, flip_slivers, repair_mesh

COLLECTION = "MORIS"
GEOMETRY = {"MESH", "CURVE", "SURFACE", "META", "FONT"}
METERS = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "in": 0.0254, "ft": 0.3048}


def unit_factor(scene, units: str) -> float:
    """Return how many `units` one Blender unit is. Without a unit system it is a meter."""
    settings = scene.unit_settings
    meters = settings.scale_length if settings.system != "NONE" else 1.0
    return meters / METERS[units]


def _find_objects(names: list[str] | None, notes: list[str]) -> list:
    if names:
        missing = [n for n in names if n not in bpy.data.objects]
        if missing:
            raise ExportError(f"no object named {', '.join(map(repr, missing))} in this file")
        return [bpy.data.objects[n] for n in names]

    collection = bpy.data.collections.get(COLLECTION)
    if collection:
        found, source = list(collection.all_objects), f"collection {COLLECTION}"
    else:
        found = [o for o in bpy.context.view_layer.objects if o.select_get()]
        source = "selection"
    marked = lambda o: o.type in GEOMETRY or (o.type == "EMPTY" and "moris_kind" in o)  # noqa: E731
    for o in found:
        if o.type == "EMPTY" and o.instance_type == "COLLECTION":
            notes.append(f"skipped '{o.name}', a collection instance. Make it real to export it")
    found = [o for o in found if marked(o)]

    # A Boolean cutter is already applied to its target. Exporting it would fill the hole.
    cutters = {}
    for target in found:
        for m in target.modifiers:
            if m.type == "BOOLEAN" and m.show_viewport:
                used = [m.object]
                if m.operand_type == "COLLECTION":
                    used = m.collection.all_objects if m.collection else []
                cutters |= {o.name: target.name for o in used if o and o != target}
    for o in found:
        if o.name in cutters:
            notes.append(f"skipped '{o.name}', which is a Boolean operand of '{cutters[o.name]}'")
    found = [o for o in found if o.name not in cutters]
    if not found:
        raise ExportError(
            f"nothing to export in the {source}. Select objects, or put them in a collection "
            f"named {COLLECTION}"
        )
    return found


def _object_id(obj) -> str:
    raw = str(obj.get("moris_id", "")).strip() or obj.name
    clean = re.sub(r"[^A-Za-z0-9_-]+", "_", raw).strip("_")
    if not clean:
        raise ExportError(f"'{obj.name}' needs a moris_id made of letters, digits, '_' or '-'")
    return clean


def _evaluated_mesh(obj, depsgraph) -> tuple[np.ndarray, np.ndarray]:
    """Return local vertices and triangles, with modifiers applied."""
    evaluated = obj.evaluated_get(depsgraph)
    mesh = evaluated.to_mesh()
    try:
        if mesh is None or not len(mesh.polygons):
            raise ExportError(f"'{obj.name}' has no faces")
        vertices = np.empty(3 * len(mesh.vertices), dtype=np.float32)
        mesh.vertices.foreach_get("co", vertices)
        mesh.calc_loop_triangles()
        triangles = np.empty(3 * len(mesh.loop_triangles), dtype=np.int32)
        mesh.loop_triangles.foreach_get("vertices", triangles)
    finally:
        evaluated.to_mesh_clear()
    return vertices.reshape(-1, 3).astype(float), triangles.reshape(-1, 3).astype(np.int64)


def _empty_points(obj) -> np.ndarray:
    """Return the corners of an empty's drawing, so that it can stand for a primitive."""
    r = obj.empty_display_size
    return r * np.array([[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)], dtype=float)


def _primitive(obj, kind: str, depsgraph, matrix: np.ndarray) -> dict:
    if obj.type != "EMPTY":
        vertices, triangles = _evaluated_mesh(obj, depsgraph)
        return fit(obj.name, kind, vertices, matrix, triangles)
    if kind not in ("plane", "sphere", "box"):
        raise ExportError(f"'{obj.name}' is an empty, which can only be a plane, sphere or box")
    points = _empty_points(obj)
    if kind == "plane":
        points = points * [1, 1, 0]
    elif kind == "sphere":
        points = obj.empty_display_size * np.vstack([np.eye(3), -np.eye(3)])
    return fit(obj.name, kind, points, matrix)


def _mesh(obj, depsgraph, matrix, repair: bool, notes: list[str]) -> tuple:
    vertices, triangles = _evaluated_mesh(obj, depsgraph)
    vertices = vertices @ matrix[:3, :3].T + matrix[:3, 3]
    if np.linalg.det(matrix[:3, :3]) < 0:
        triangles = triangles[:, ::-1]  # A mirrored object turns inside out.
    vertices, triangles = compact(vertices, triangles)
    if repair:
        vertices, triangles, changes = repair_mesh(vertices, triangles)
        notes += [f"'{obj.name}': {change}" for change in changes]
    else:
        # Triangulating polygons can leave flat triangles even in a sound model.
        triangles, _ = flip_slivers(vertices, triangles)
    if not len(triangles):
        raise ExportError(f"'{obj.name}' has no usable faces")
    return vertices, triangles, check_mesh(vertices, triangles)


def _warn_about_modifiers(obj, depsgraph, notes: list[str]) -> None:
    for m in obj.modifiers:
        if m.show_render and not m.show_viewport:
            notes.append(f"'{obj.name}': modifier '{m.name}' is off in the viewport, so not applied")
    for instance in depsgraph.object_instances:
        if instance.is_instance and instance.parent and instance.parent.original == obj:
            notes.append(f"'{obj.name}': its instances were not exported. Realize them first")
            break


def export_scene(
    out_dir: str | Path,
    objects: list[str] | None = None,
    units: str | None = None,
    name: str | None = None,
    repair: bool = False,
) -> dict:
    """Export the open scene to `out_dir` and return a report.

    Without `objects`, exports the collection MORIS if there is one, and otherwise the
    selection. Nothing is written if any object is rejected: `ExportError` lists every
    problem at once. An existing `design.json` is updated, and its other content is kept.
    """
    out_dir = Path(out_dir)
    existing = load_design(out_dir / "design.json")
    if units and existing.get("units", units) != units:
        raise ExportError(
            f"the existing design uses {existing['units']}, so exporting in {units} would "
            "mismatch its other values. Use the same units or a new folder"
        )
    units = units or existing.get("units", "m")
    if units not in METERS:
        raise ExportError(f"unknown units '{units}'. Use one of {', '.join(METERS)}")

    notes: list[str] = []
    found = _find_objects(objects, notes)
    for obj in found:
        if obj.mode == "EDIT":
            obj.update_from_editmode()
    bpy.context.view_layer.update()
    depsgraph = bpy.context.evaluated_depsgraph_get()
    to_units = np.diag([unit_factor(bpy.context.scene, units)] * 3 + [1.0])

    solids, meshes, reports, problems, owners = [], {}, {}, [], {}
    for obj in found:
        try:
            if obj.name not in bpy.context.view_layer.objects:
                raise ExportError(f"'{obj.name}' is in an excluded collection, so it is not evaluated")
            solid_id = _object_id(obj)
            # File names must differ on file systems that ignore case, too.
            if solid_id.lower() in owners:
                raise ExportError(
                    f"'{obj.name}' and '{owners[solid_id.lower()]}' have the same id '{solid_id}'. "
                    "Give one a different moris_id"
                )
            owners[solid_id.lower()] = obj.name
            kind = str(obj.get("moris_kind", "mesh")).strip().lower()
            if kind != "mesh" and kind not in KINDS:
                raise ExportError(
                    f"'{obj.name}' has moris_kind '{kind}'. Use mesh, {', '.join(KINDS)}"
                )
            matrix = to_units @ np.array(obj.evaluated_get(depsgraph).matrix_world, dtype=float)
            solid = {"id": solid_id, "kind": kind}
            if kind == "mesh":
                if obj.type == "EMPTY":
                    raise ExportError(f"'{obj.name}' is an empty and has no mesh")
                if abs(np.linalg.det(matrix[:3, :3])) == 0:
                    raise ExportError(f"'{obj.name}' has a scale of zero on one axis")
                vertices, triangles, report = _mesh(obj, depsgraph, matrix, repair, notes)
                problems += [f"'{obj.name}': {m}" for m in report.messages()]
                solid["file"] = f"{solid_id}.obj"
                meshes[solid_id] = (vertices, triangles)
                reports[solid_id] = report.as_dict() | {
                    # Unlike the check, this uses the full precision that is written.
                    "volume": signed_volume(vertices, triangles),
                }
            else:
                solid["params"] = _primitive(obj, kind, depsgraph, matrix)
            if obj.get("moris_material"):
                solid["material"] = str(obj["moris_material"])
            solids.append(solid)
            _warn_about_modifiers(obj, depsgraph, notes)
        except ExportError as error:
            problems.append(str(error))
        except ValueError as error:
            problems.append(f"'{obj.name}': {error}")
    if problems:
        advice = "" if repair else "\nThe repair option can fix open edges, flat triangles and normals."
        listed = "\n".join(f"- {p}" for p in problems)
        raise ExportError(f"Nothing was exported. Locations are in {units}.\n{listed}{advice}")

    default_name = Path(bpy.data.filepath).stem or "design"
    if name:
        existing = existing | {"name": name}
    design, merge_notes = merge_design(existing, name or default_name, units, solids)
    notes += merge_notes + write_design(out_dir, design, meshes)
    return {
        "design": str(out_dir / "design.json"),
        "units": units,
        "solids": [s | {"mesh": reports[s["id"]]} if s["id"] in reports else s for s in solids],
        "notes": notes,
    }
