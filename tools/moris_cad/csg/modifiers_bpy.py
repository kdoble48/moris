"""Read a Blender Boolean modifier stack as a ``csg`` tree. This is the only file here that imports ``bpy``.

An object with Boolean modifiers ``m1, m2, ...`` becomes ``((object op1 operand1) op2 operand2) ...``.
An operand that has Boolean modifiers of its own becomes a nested subtree, and an object used in
several places is one solid that the tree names several times. Collection operands contribute every
mesh object of the collection.

Each solid is the object *without* its Boolean modifiers: modifiers above the first Boolean are
applied, world transforms are applied, faces are triangulated. Modifiers below a Boolean cannot be
represented in a tree of solids, so they are ignored with a warning.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import bpy

_OPS = {"UNION": "union", "INTERSECT": "intersection", "DIFFERENCE": "difference"}


def _solid_id(obj) -> str:
    return str(obj.get("moris_id") or re.sub(r"[^A-Za-z0-9_]", "_", obj.name))


def _operands(mod) -> list:
    if getattr(mod, "operand_type", "OBJECT") == "COLLECTION":
        return [o for o in (mod.collection.all_objects if mod.collection else []) if o.type == "MESH"]
    return [mod.object] if mod.object is not None else []


def _booleans(obj) -> list:
    return [m for m in obj.modifiers if m.type == "BOOLEAN" and m.show_viewport]


def _write_obj(obj, path: Path, depsgraph_owner) -> None:
    """Write the object without its Boolean modifiers (and anything below them) in world coordinates."""
    hidden, seen_boolean = [], False
    for m in obj.modifiers:
        seen_boolean = seen_boolean or m.type == "BOOLEAN"
        if seen_boolean and m.show_viewport:
            m.show_viewport = False
            hidden.append(m)
    try:
        depsgraph = bpy.context.evaluated_depsgraph_get()
        depsgraph.update()
        ev = obj.evaluated_get(depsgraph)
        mesh = ev.to_mesh()
        mesh.calc_loop_triangles()
        world = ev.matrix_world
        flip = world.determinant() < 0  # a mirrored object would otherwise point its faces inward
        lines = ["v %.17g %.17g %.17g" % tuple(world @ v.co) for v in mesh.vertices]
        for t in mesh.loop_triangles:
            a, b, c = (i + 1 for i in t.vertices)
            lines.append(f"f {a} {c} {b}" if flip else f"f {a} {b} {c}")
        path.write_text("\n".join(lines) + "\n")
        ev.to_mesh_clear()
    finally:
        for m in hidden:
            m.show_viewport = True
        bpy.context.evaluated_depsgraph_get().update()


def csg_from_object(object_name: str, out_dir: str | None = None) -> dict:
    """Return ``{"solids": [...], "csg": node, "warnings": [...]}`` for one Blender object.

    With ``out_dir``, every solid is also written there as ``<id>.obj`` in the dialect Moris reads.
    Custom properties: ``moris_id`` and ``moris_material`` override the object and material names;
    ``moris_kind`` with ``moris_params`` (a JSON string) declares an analytic solid instead of a mesh.
    """
    root = bpy.data.objects[object_name]
    solids: dict[str, dict] = {}
    by_id: dict[str, str] = {}
    warnings: list[str] = []
    out = Path(out_dir) if out_dir else None
    if out:
        out.mkdir(parents=True, exist_ok=True)

    def leaf(obj) -> str:
        sid = _solid_id(obj)
        if by_id.setdefault(sid, obj.name) != obj.name:
            raise ValueError(f"objects '{by_id[sid]}' and '{obj.name}' both map to solid id '{sid}'")
        if sid not in solids:
            kind = str(obj.get("moris_kind") or "mesh")
            solid: dict = {"id": sid, "kind": kind}
            if kind == "mesh":
                solid["file"] = f"{sid}.obj"
                if out:
                    _write_obj(obj, out / solid["file"], root)
            else:
                solid["params"] = json.loads(obj.get("moris_params") or "{}")
            material = obj.get("moris_material") or (obj.material_slots[0].name if obj.material_slots and obj.material_slots[0].material else None)
            if material:
                solid["material"] = str(material)
            solids[sid] = solid
        return sid

    def node(obj, stack: tuple):
        if obj.name in stack:
            raise ValueError("Boolean modifiers form a cycle: " + " -> ".join(stack + (obj.name,)))
        if obj.type != "MESH":
            raise ValueError(f"Boolean operand '{obj.name}' is a {obj.type}, not a mesh")
        tree = leaf(obj)
        seen_boolean = False
        for m in obj.modifiers:
            if m.type != "BOOLEAN":
                if seen_boolean and m.show_viewport:
                    warnings.append(f"modifier '{m.name}' ({m.type}) on '{obj.name}' comes after a Boolean and is ignored")
                continue
            if not m.show_viewport:
                continue
            seen_boolean = True
            operands = _operands(m)
            if not operands:
                warnings.append(f"Boolean modifier '{m.name}' on '{obj.name}' has no operand and is skipped")
                continue
            tree = {"op": _OPS[m.operation], "args": [tree] + [node(o, stack + (obj.name,)) for o in operands]}
        return tree

    csg = node(root, ())
    return {"solids": list(solids.values()), "csg": csg, "warnings": warnings}


def update_design(design_path: str, object_name: str) -> dict:
    """Write the object's solids and tree into a design file, keeping every other key."""
    path = Path(design_path)
    data = json.loads(path.read_text()) if path.exists() else {"schema": "moris-cad/1", "dimension": 3, "units": "m"}
    result = csg_from_object(object_name, str(path.parent))
    new_ids = {s["id"] for s in result["solids"]}
    data["solids"] = [s for s in data.get("solids", []) if s["id"] not in new_ids] + result["solids"]
    data["csg"] = result["csg"]
    path.write_text(json.dumps(data, indent=2) + "\n")
    return {"design": str(path), "solids": sorted(new_ids), "warnings": result["warnings"]}
