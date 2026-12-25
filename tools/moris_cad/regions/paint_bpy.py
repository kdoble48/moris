"""Painted faces in Blender to ``design.json`` regions, and back.

This is the only module in ``moris_cad.regions`` that imports ``bpy``.

A face is painted for a region in one of three ways, all named
``moris:<kind>:<id>``, for example ``moris:fixed:clamp``:

* a **material slot** whose material has that name (Blender may add ``.001``),
* a **face attribute** of type Boolean with that name. Blender removed face
  maps in version 4.0; Boolean face attributes are their replacement,
* a **vertex group** with that name: a face counts when all of its vertices
  have a weight of at least 0.5.

Values (a traction vector, a temperature) live in the object's custom
property ``moris_regions``, a JSON text ``{"<id>": {"value": ...}}``.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

from .obj import read_obj, write_obj
from .plan import load_design, save_design
from .selectors import REGION_KINDS, fit_selector, select_faces

PREFIX = "moris"
_SUFFIX = re.compile(r"\.\d{3}$")
_UNIT_IN_M = {"m": 1.0, "dm": 0.1, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "nm": 1e-9, "km": 1e3,
              "in": 0.0254, "ft": 0.3048, "yd": 0.9144, "mi": 1609.344}


def region_name(kind: str, region_id: str) -> str:
    if kind not in REGION_KINDS:
        raise ValueError(f"unknown region kind {kind!r}; use one of {sorted(REGION_KINDS)}")
    if ":" in region_id or not region_id:
        raise ValueError("a region id must be non-empty and must not contain ':'")
    return f"{PREFIX}:{kind}:{region_id}"


def parse_name(name: str) -> tuple[str, str] | None:
    """``(kind, id)`` if ``name`` marks a region, else ``None``."""
    parts = _SUFFIX.sub("", name).split(":")
    if len(parts) == 3 and parts[0] == PREFIX and parts[1] in REGION_KINDS and parts[2]:
        return parts[1], parts[2]
    return None


def _values(obj: bpy.types.Object) -> dict[str, Any]:
    raw = obj.get("moris_regions")
    return json.loads(raw) if raw else {}


def paint(obj: bpy.types.Object, region_id: str, kind: str, polygons: list[int],
          method: str = "attribute", value: Any = None) -> None:
    """Mark ``polygons`` of ``obj`` as a region, the way a user would by hand."""
    name = region_name(kind, region_id)
    mesh = obj.data
    if method == "attribute":
        attr = mesh.attributes.get(name) or mesh.attributes.new(name, "BOOLEAN", "FACE")
        flags = np.zeros(len(mesh.polygons), dtype=bool)
        flags[polygons] = True
        attr.data.foreach_set("value", flags)
    elif method == "material":
        if not mesh.materials:
            mesh.materials.append(bpy.data.materials.new("moris_default"))
        mat = bpy.data.materials.get(name) or bpy.data.materials.new(name)
        if name not in [m.name for m in mesh.materials if m]:
            mesh.materials.append(mat)
        slot = [m.name if m else "" for m in mesh.materials].index(name)
        for i in polygons:
            mesh.polygons[i].material_index = slot
    elif method == "vertex_group":
        group = obj.vertex_groups.get(name) or obj.vertex_groups.new(name=name)
        verts = sorted({v for i in polygons for v in mesh.polygons[i].vertices})
        group.add(verts, 1.0, "REPLACE")
    else:
        raise ValueError("method must be 'attribute', 'material' or 'vertex_group'")
    if value is not None:
        values = _values(obj)
        values.setdefault(region_id, {})["value"] = value
        obj["moris_regions"] = json.dumps(values)
    mesh.update()


def clear_paint(obj: bpy.types.Object) -> None:
    """Remove every region mark from ``obj`` (attributes, vertex groups, slots)."""
    mesh = obj.data
    for attr in [a for a in mesh.attributes if parse_name(a.name)]:
        mesh.attributes.remove(attr)
    for group in [g for g in obj.vertex_groups if parse_name(g.name)]:
        obj.vertex_groups.remove(group)
    marked = [i for i, m in enumerate(mesh.materials) if m and parse_name(m.name)]
    if marked:
        for poly in mesh.polygons:
            if poly.material_index in marked:
                poly.material_index = 0
        for i in reversed(marked):
            mesh.materials.pop(index=i)
    if "moris_regions" in obj:
        del obj["moris_regions"]


def _triangles(mesh: bpy.types.Mesh, matrix) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """World vertices, triangles and the polygon each triangle came from."""
    mesh.calc_loop_triangles()
    co = np.empty(len(mesh.vertices) * 3)
    mesh.vertices.foreach_get("co", co)
    m = np.array(matrix)
    v = co.reshape(-1, 3) @ m[:3, :3].T + m[:3, 3]
    tri = np.empty(len(mesh.loop_triangles) * 3, dtype=np.int32)
    mesh.loop_triangles.foreach_get("vertices", tri)
    poly = np.empty(len(mesh.loop_triangles), dtype=np.int32)
    mesh.loop_triangles.foreach_get("polygon_index", poly)
    tri = tri.reshape(-1, 3).astype(np.int64)
    if np.linalg.det(m[:3, :3]) < 0:  # a mirrored object: keep normals pointing out
        tri = tri[:, ::-1]
    return v, tri, poly.astype(np.int64)


def _painted_polygons(obj: bpy.types.Object, mesh: bpy.types.Mesh) -> dict[str, dict[str, Any]]:
    """Per region id: kind, source and a Boolean flag per polygon of ``mesh``."""
    count = len(mesh.polygons)
    found: dict[str, dict[str, Any]] = {}

    def add(name: str, flags: np.ndarray, source: str) -> None:
        kind, rid = parse_name(name)
        if rid in found:
            if found[rid]["kind"] != kind:
                raise ValueError(f"region {rid!r} is painted both as {found[rid]['kind']!r} and as {kind!r}")
            found[rid]["flags"] |= flags
            found[rid]["sources"].append(source)
        else:
            found[rid] = {"kind": kind, "flags": flags.copy(), "sources": [source]}

    for attr in mesh.attributes:
        if parse_name(attr.name) and attr.domain == "FACE" and attr.data_type == "BOOLEAN":
            flags = np.zeros(count, dtype=bool)
            attr.data.foreach_get("value", flags)
            add(attr.name, flags, "attribute")
    slots = np.zeros(count, dtype=np.int32)
    mesh.polygons.foreach_get("material_index", slots)
    for i, mat in enumerate(mesh.materials):
        if mat and parse_name(mat.name):
            add(mat.name, slots == i, "material")
    groups = {g.index: g.name for g in obj.vertex_groups if parse_name(g.name)}
    if groups:
        weight = {gi: np.zeros(len(mesh.vertices)) for gi in groups}
        for vert in mesh.vertices:
            for g in vert.groups:
                if g.group in weight:
                    weight[g.group][vert.index] = g.weight
        for gi, name in groups.items():
            flags = np.array([all(weight[gi][v] >= 0.5 for v in p.vertices) for p in mesh.polygons], dtype=bool)
            add(name, flags, "vertex_group")
    return found


def read_painted(obj: bpy.types.Object) -> dict[str, Any]:
    """Evaluated, triangulated world-space mesh of ``obj`` with its regions.

    Modifiers are applied first, so a face made by a Boolean keeps the paint
    Blender propagates to it. Returns ``{"vertices", "triangles", "regions":
    {id: {"kind", "sources", "triangles": ids, "value"?}}}``.
    """
    depsgraph = bpy.context.evaluated_depsgraph_get()
    depsgraph.update()
    evaluated = obj.evaluated_get(depsgraph)
    mesh = evaluated.to_mesh()
    try:
        v, tri, poly = _triangles(mesh, obj.matrix_world)
        painted = _painted_polygons(obj, mesh)
    finally:
        evaluated.to_mesh_clear()
    values = _values(obj)
    regions = {}
    for rid, info in painted.items():
        regions[rid] = {"kind": info["kind"], "sources": info["sources"],
                        "triangles": np.flatnonzero(info["flags"][poly]), **values.get(rid, {})}
    return {"vertices": v, "triangles": tri, "regions": regions}


def _nearest_triangles(points: np.ndarray, v: np.ndarray, tri: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    tree = BVHTree.FromPolygons([Vector(p) for p in v.tolist()], tri.tolist())
    index = np.empty(len(points), dtype=np.int64)
    dist = np.empty(len(points))
    for i, p in enumerate(points.tolist()):
        _, _, index[i], dist[i] = tree.find_nearest(Vector(p))
    return index, dist


def _unit_scale(design: dict[str, Any]) -> float:
    settings = bpy.context.scene.unit_settings
    if settings.system == "NONE":
        return 1.0
    units = design.get("units", "m")
    if units not in _UNIT_IN_M:
        raise ValueError(f"unknown design units {units!r}; use one of {sorted(_UNIT_IN_M)}")
    return settings.scale_length / _UNIT_IN_M[units]


def _match_file(v: np.ndarray, tri: np.ndarray, fv: np.ndarray, ff: np.ndarray, design: dict[str, Any],
                what: str) -> tuple[np.ndarray, float]:
    """For each triangle of the OBJ file, the nearest triangle of the Blender mesh."""
    span = float(np.linalg.norm(np.ptp(fv, axis=0))) or 1.0
    centers = fv[ff].mean(axis=1)
    best = None
    for scale in dict.fromkeys((1.0, _unit_scale(design))):
        index, dist = _nearest_triangles(centers / scale, v, tri)
        worst = float(dist.max() * scale) if len(dist) else 0.0
        if best is None or worst < best[2]:
            best = (index, scale, worst)
    if best[2] > 1e-4 * span:
        raise ValueError(f"{what} does not match the Blender object (off by up to {best[2]:.3g}); export it again")
    return best[0], best[1]


def export_regions(obj: bpy.types.Object, design_path: str, solid_id: str | None = None,
                   geometric: bool = True) -> dict[str, Any]:
    """Write the regions painted on ``obj`` into ``design.json``.

    The solid is ``solid_id``, or the object's ``moris_id`` custom property, or
    its name. If the solid's OBJ file exists (written by ``moris_cad.export``),
    painted faces are matched to its triangles by position, so the result does
    not depend on triangle order. If the design or the solid is missing, a
    minimal one is written here. Regions of other solids, and every unknown
    key, are kept. With ``geometric``, a selector that survives re-meshing
    (plane or box) replaces ``face_ids`` whenever it picks the same triangles.
    """
    path = Path(design_path)
    design = load_design(path) if path.exists() else {
        "schema": "moris-cad/1", "name": path.stem, "units": "m", "dimension": 3, "solids": [], "regions": []}
    sid = solid_id or obj.get("moris_id") or obj.name
    data = read_painted(obj)
    v, tri = data["vertices"], data["triangles"]
    solid = next((s for s in design.setdefault("solids", []) if s.get("id") == sid), None)
    wrote_obj = False
    if solid is None:
        solid = {"id": sid, "kind": "mesh", "file": f"{sid}.obj"}
        design["solids"].append(solid)
    if solid.get("kind") != "mesh":
        raise ValueError(f"solid {sid!r} is a {solid.get('kind')!r}; painted regions need a mesh solid")
    file = path.parent / solid["file"]
    if not file.exists():
        write_obj(file, v * _unit_scale(design), tri)
        wrote_obj = True
    fv, ff = read_obj(file)
    nearest, _ = _match_file(v, tri, fv, ff, design, f"{solid['file']}")
    kept = [r for r in design.get("regions", []) if r.get("solid") != sid]
    old = {r.get("id"): r for r in design.get("regions", []) if r.get("solid") == sid}
    clash = sorted(set(data["regions"]) & {r.get("id") for r in kept})
    if clash:
        raise ValueError(f"region ids {clash} are already used by another solid")
    new, summary = [], {}
    for rid in sorted(data["regions"]):
        info = data["regions"][rid]
        flags = np.zeros(len(tri), dtype=bool)
        flags[info["triangles"]] = True
        ids = np.flatnonzero(flags[nearest])
        if len(ids) == 0:
            summary[rid] = {"kind": info["kind"], "faces": 0, "skipped": "no painted faces after modifiers"}
            continue
        region = dict(old.get(rid, {}))  # keep unknown keys of an existing region
        region.update(id=rid, kind=info["kind"], solid=sid,
                      selector=fit_selector(fv, ff, ids) if geometric else {"type": "face_ids", "ids": ids.tolist()})
        region["painted_with"] = info["sources"]
        if "value" in info:
            region["value"] = info["value"]
        new.append(region)
        summary[rid] = {"kind": info["kind"], "faces": int(len(ids)), "selector": region["selector"]["type"]}
    design["regions"] = kept + new
    save_design(path, design)
    return {"design": str(path), "solid": sid, "wrote_obj": wrote_obj, "regions": summary}


def apply_regions(obj: bpy.types.Object, design_path: str, solid_id: str | None = None,
                  method: str = "attribute") -> dict[str, Any]:
    """Paint the regions of ``design.json`` onto ``obj`` (the way back).

    Each polygon of the object's own mesh is painted when the OBJ triangle
    nearest to its center is in the region. Polygons that a modifier removed
    or moved (farther than a small tolerance from the file) are left alone
    and counted as ``unmatched``.
    """
    path = Path(design_path)
    design = load_design(path)
    sid = solid_id or obj.get("moris_id") or obj.name
    solid = next((s for s in design.get("solids", []) if s.get("id") == sid), None)
    if solid is None or solid.get("kind") != "mesh":
        raise ValueError(f"design has no mesh solid {sid!r}")
    fv, ff = read_obj(path.parent / solid["file"])
    mesh = obj.data
    m = np.array(obj.matrix_world)
    centers = np.array([list(p.center) for p in mesh.polygons]) @ m[:3, :3].T + m[:3, 3]
    span = float(np.linalg.norm(np.ptp(fv, axis=0))) or 1.0
    best = None
    for scale in dict.fromkeys((1.0, _unit_scale(design))):
        index, dist = _nearest_triangles(centers * scale, fv, ff)
        ok = dist <= 1e-4 * span
        if best is None or ok.sum() > best[1].sum():
            best = (index, ok)
    index, ok = best
    summary = {}
    for region in design.get("regions", []):
        if region.get("solid") != sid:
            continue
        chosen = np.zeros(len(ff), dtype=bool)
        chosen[select_faces(fv, ff, region["selector"])] = True
        polys = np.flatnonzero(chosen[index] & ok).tolist()
        paint(obj, region["id"], region["kind"], polys, method=method, value=region.get("value"))
        summary[region["id"]] = {"kind": region["kind"], "polygons": len(polys)}
    return {"solid": sid, "unmatched": int((~ok).sum()), "regions": summary}
