"""Build `design.json`, or update an existing one without losing what others added."""

import json
import os
from pathlib import Path

import numpy as np

from . import ExportError
from .obj import format_obj, read_obj

SCHEMA = "moris-cad/1"


def load_design(path: Path) -> dict:
    if not path.exists():
        return {}
    try:
        design = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ExportError(f"{path} exists but is not valid JSON: {error}") from None
    if not isinstance(design, dict) or design.get("schema") != SCHEMA:
        raise ExportError(f"{path} exists but its schema is not '{SCHEMA}'")
    return design


def _keep_parameters(old: dict, new: dict, design: dict, solid: str, notes: list[str]) -> dict:
    """Keep `{"$param": ...}` links whose value still matches the Blender object."""
    parameters = design.get("parameters", {})

    def merge(before, now, label):
        if isinstance(before, list) and isinstance(now, list) and len(before) == len(now):
            return [merge(b, n, f"{label}[{i}]") for i, (b, n) in enumerate(zip(before, now))]
        if isinstance(before, dict) and "$param" in before:
            name = before["$param"]
            value = parameters.get(name, {}).get("value")
            if isinstance(value, (int, float)) and np.isclose(value, now, rtol=1e-6, atol=1e-12):
                return before
            notes.append(
                f"'{solid}': {label} was linked to parameter '{name}' ({value}), but Blender "
                f"now has {now:g}, so the link was replaced by the number"
            )
        return now

    return {k: merge(old.get(k), v, k) for k, v in new.items()}


def _is_plain_union(csg) -> bool:
    if isinstance(csg, dict):
        return csg.get("op") == "union" and all(isinstance(a, str) for a in csg.get("args", []))
    return isinstance(csg, str)


def _csg_ids(csg) -> set[str]:
    return {csg} if isinstance(csg, str) else set().union(*map(_csg_ids, csg.get("args", [])), ())


def merge_design(design: dict, name: str, units: str, solids: list[dict]) -> tuple[dict, list[str]]:
    """Return the updated design and notes for the user. `solids` are contract entries."""
    notes: list[str] = []
    result = {"schema": SCHEMA, "name": name, "units": units, "dimension": 3, "parameters": {}}
    result |= design
    if result["dimension"] != 3:
        raise ExportError("the existing design is two-dimensional, and this exporter writes 3D")

    merged = {s["id"]: s for s in design.get("solids", [])}
    for solid in solids:
        old = merged.get(solid["id"], {})
        kept = {k: v for k, v in old.items() if k not in ("kind", "file", "params")}
        if "params" in solid and old.get("kind") == solid["kind"]:
            params = _keep_parameters(old["params"], solid["params"], design, solid["id"], notes)
            solid = solid | {"params": params}
        merged[solid["id"]] = kept | solid
    new = [s["id"] for s in solids]
    stale = [i for i in merged if i not in new]
    if stale:
        notes.append(f"kept solids that are in the design but not in this export: {', '.join(stale)}")
    result["solids"] = list(merged.values())

    csg = design.get("csg")
    if csg is None or _is_plain_union(csg):
        ids = [] if csg is None else [csg] if isinstance(csg, str) else list(csg["args"])
        ids += [i for i in new if i not in ids]
        result["csg"] = ids[0] if len(ids) == 1 else {"op": "union", "args": ids}
    else:
        unused = [i for i in new if i not in _csg_ids(csg)]
        if unused:
            notes.append(f"kept the existing csg tree, which does not use: {', '.join(unused)}")
    return result, notes


def _faces_changed(path: Path, vertices: np.ndarray, triangles: np.ndarray) -> bool:
    try:
        v, t = read_obj(path)
    except (OSError, ValueError):
        return True
    if t.shape != triangles.shape or v.shape != vertices.shape or (t != triangles).any():
        return True
    # Same connectivity still counts as changed when the shape did: a re-cut box, for example.
    return not np.allclose(v, vertices, rtol=0, atol=1e-6 * max(float(np.ptp(v)), 1e-300))


def write_design(out_dir: Path, design: dict, meshes: dict[str, tuple]) -> list[str]:
    """Write the OBJ files and then `design.json`. Return notes for the user."""
    notes = []
    out_dir.mkdir(parents=True, exist_ok=True)
    painted = {
        r.get("solid")
        for r in design.get("regions", [])
        if r.get("selector", {}).get("type") == "face_ids"
    }
    for solid in design["solids"]:
        if solid["id"] in meshes:
            path = out_dir / solid["file"]
            if solid["id"] in painted and _faces_changed(path, *meshes[solid["id"]]):
                notes.append(
                    f"the mesh of '{solid['id']}' changed, so check the regions that select "
                    "its faces by number"
                )
            _replace(path, format_obj(*meshes[solid["id"]]))
    _replace(out_dir / "design.json", json.dumps(design, indent=2, ensure_ascii=False) + "\n")
    return notes


def _replace(path: Path, text: str) -> None:
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8", newline="\n")
    os.replace(temporary, path)
