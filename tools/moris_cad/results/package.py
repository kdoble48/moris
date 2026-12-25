"""Collect everything Blender needs in one ``.npz`` file.

Reading a package takes only numpy, so ``load`` also works inside Blender.
"""

import json
import re
from pathlib import Path

import numpy as np

SCHEMA = "moris-cad/results-1"
# Numbering that Moris always writes. Loaded, but never the field shown by default.
_BOOKKEEPING = {"node_id", "node_ids", "node_index", "mesh_id", "mesh_index", "proc_index", "element_owner", "element_level"}


def find_displacement(names: list[str], dim: int) -> list[str] | None:
    """Find displacement components such as UX, UY, UZ or disp_x, disp_y, disp_z."""
    lower = {name.lower(): name for name in names}
    for stem in ("u", "disp", "displ", "displacement"):
        for separator in ("", "_"):
            found = [lower.get(f"{stem}{separator}{axis}") for axis in "xyz"[:dim]]
            if all(found):
                return found
    return None


def _range(values: list[np.ndarray]) -> list[float] | None:
    finite = [v[np.isfinite(v)] for v in values]
    finite = [v for v in finite if len(v)]
    return [float(min(v.min() for v in finite)), float(max(v.max() for v in finite))] if finite else None


def build(path: str | Path, displacement: list[str] | None = None) -> tuple[dict, dict[str, np.ndarray]]:
    """Read a result and return (header, arrays).

    Field ranges cover every node or element of the shown blocks at every step, including the
    inside of a solid, so that they match the numbers another Exodus viewer reports.
    """
    from . import exodus, surface

    arrays: dict[str, np.ndarray] = {}
    header = {"schema": SCHEMA, "name": re.sub(r"\.(exo|e)$", "", exodus._parse(Path(path).name)[0]),
              "source": str(path), "steps": [], "fields": {}, "warnings": []}
    values: dict[tuple[str, str], list[np.ndarray]] = {}

    def warn(text: str):
        if text not in header["warnings"]:
            header["warnings"].append(text)

    for i, step in enumerate(exodus.find_steps(path)):
        mesh = exodus.read_step(step)
        if i == 0:
            header["dim"] = mesh.dim
        info = {"iteration": step.iteration, "time": step.time, "globals": mesh.globals, "objects": [],
                "nodes": len(mesh.coords), "elements": sum(len(block.conn) for block in mesh.blocks)}
        header["steps"].append(info)

        shown = np.zeros(len(mesh.coords), dtype=bool)
        shown_blocks = []
        surfaces = []
        for b, block in enumerate(mesh.blocks):
            result = surface.block_surface(mesh, b)
            if result is not None:
                shown[block.conn.ravel()] = True
                shown_blocks.append(b)
                surfaces.append(("block", block.name, result))
            elif len(block.conn):
                warn(f"block {block.name}: element type {block.elem_type!r} with {block.conn.shape[1]} nodes is not shown")
        for s, side_set in enumerate(mesh.side_sets):
            result = surface.side_set_surface(mesh, s)
            if result is not None:
                surfaces.append(("side_set", side_set.name, result))

        for name, data in mesh.nodal.items():
            values.setdefault((name, "node"), []).append(data[shown])
        for name, data in mesh.elemental.items():
            values.setdefault((name, "element"), []).append(np.concatenate([np.zeros(0), *(data[b] for b in shown_blocks)]))

        for o, (kind, name, result) in enumerate(surfaces):
            key = f"s{i}/o{o}"
            info["objects"].append({"key": key, "kind": kind, "name": name})
            arrays[f"{key}/coords"] = mesh.coords[result.nodes]
            arrays[f"{key}/node_ids"] = mesh.node_ids[result.nodes]
            for part in ("loops", "sizes", "edges", "elem"):
                arrays[f"{key}/{part}"] = getattr(result, part)
            for f, data in enumerate(mesh.nodal.values()):
                arrays[f"{key}/node{f}"] = data[result.nodes]
            for f, data in enumerate(mesh.elemental.values()):
                picked = np.full(len(result.elem), np.nan)
                for b in np.unique(result.block):
                    picked[result.block == b] = data[b][result.elem[result.block == b]]
                arrays[f"{key}/element{f}"] = picked
        info["nodal"], info["elemental"] = list(mesh.nodal), list(mesh.elemental)

    nodal_names = {name for name, location in values if location == "node"}
    for (name, location), data in values.items():
        key = f"{name} (element)" if location == "element" and name in nodal_names else name
        header["fields"][key] = {"name": name, "location": location, "range": _range(data)}
        if header["fields"][key]["range"] is None:
            warn(f"field {key}: no finite values on the shown blocks")

    if displacement:
        missing = [name for name in displacement if name not in nodal_names]
        if missing:
            raise ValueError(f"displacement fields {missing} do not exist; nodal fields are {sorted(nodal_names)}")
    header["displacement"] = displacement or find_displacement(sorted(nodal_names), header["dim"])
    header["default_field"] = default_field(header)
    if header["displacement"]:
        ranges = [header["fields"][name]["range"] or [0.0, 0.0] for name in header["displacement"]]
        largest = max(abs(value) for pair in ranges for value in pair)
        coords = np.concatenate([arrays[key] for key in arrays if key.endswith("/coords")] or [np.zeros((1, 3))])
        size = float(np.ptp(coords, axis=0).max())
        if largest > size > 0:
            warn(f"displacements reach {largest:.3g}, more than the model size {size:.3g}; "
                 f"a displacement scale near {0.1 * size / largest:.1g} is easier to read")
    return header, arrays


def default_field(header: dict) -> str | None:
    usable = [key for key, info in header["fields"].items() if info["range"]]
    return next((key for key in usable if header["fields"][key]["name"].lower() not in _BOOKKEEPING), None)


def summary(header: dict) -> dict:
    """The header without per-object detail."""
    objects = [item for step in header["steps"] for item in step["objects"]]
    return {
        "name": header["name"], "dimension": header["dim"],
        "steps": [{key: step[key] for key in ("iteration", "time", "nodes", "elements", "globals")} for step in header["steps"]],
        "blocks": list(dict.fromkeys(item["name"] for item in objects if item["kind"] == "block")),
        "side_sets": list(dict.fromkeys(item["name"] for item in objects if item["kind"] == "side_set")),
        "fields": {key: {"location": info["location"], "range": info["range"]} for key, info in header["fields"].items()},
        "displacement": header["displacement"], "default_field": header["default_field"], "warnings": header["warnings"],
    }


def save(file: str | Path, header: dict, arrays: dict[str, np.ndarray]) -> None:
    # A file object, because numpy adds .npz to a plain name that lacks it.
    with open(file, "wb") as stream:
        np.savez(stream, header=np.array(json.dumps(header)), **arrays)


def load(file: str | Path) -> tuple[dict, dict[str, np.ndarray]]:
    with np.load(file, allow_pickle=False) as data:
        if "header" not in data.files:
            raise ValueError(f"{file} is not a Moris results package")
        header = json.loads(str(data["header"]))
        if header.get("schema") != SCHEMA:
            raise ValueError(f"{file} has schema {header.get('schema')!r}, expected {SCHEMA!r}")
        return header, {key: data[key] for key in data.files if key != "header"}
