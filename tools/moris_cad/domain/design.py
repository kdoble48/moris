"""Read ``design.json`` (contract ``moris-cad/1``) into solids and a Boolean tree.

This is a small reader for this area only. Unknown keys stay in ``Design.data`` and are written back.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from . import solids

_PARAMS = {
    "box": ("center", "size"),
    "cylinder": ("center", "axis", "radius", "height"),
    "capsule": ("center", "axis", "radius", "height"),
    "cone": ("center", "axis", "radius", "height"),
    "torus": ("center", "axis", "major_radius", "minor_radius"),
    "sphere": ("center", "radius"),
    "ellipsoid": ("center", "size"),
    "plane": ("center", "axis"),
}
_DEFAULTS = {"center": [0.0, 0.0, 0.0], "axis": [0.0, 0.0, 1.0]}
_BUILDERS = {
    "box": solids.box,
    "cylinder": solids.cylinder,
    "capsule": solids.capsule,
    "cone": solids.cone,
    "torus": solids.torus,
    "sphere": solids.Sphere,
    "ellipsoid": solids.ellipsoid,
    "plane": solids.Plane,
}


DEFAULT_MATERIAL = "solid"


class DesignError(ValueError):
    """The design file cannot be used; the message says why."""


def load_obj(path) -> solids.Mesh:
    """Read ``v`` and ``f`` lines. Slashes, negative indices and polygons are accepted."""
    vertices, faces = [], []
    try:
        lines = Path(path).read_text().splitlines()
    except OSError as error:
        raise DesignError(f"cannot read {path}: {error.strerror}") from error
    for number, line in enumerate(lines, 1):
        words = line.split()
        if not words or words[0] not in ("v", "f"):
            continue
        try:
            if words[0] == "v":
                vertices.append([float(w) for w in words[1:4]])
                if len(vertices[-1]) != 3:
                    raise ValueError("only 3D vertices are supported")
            else:
                ids = [int(w.split("/")[0]) for w in words[1:]]
                ids = [i - 1 if i > 0 else len(vertices) + i for i in ids]
                if len(ids) < 3:
                    raise ValueError("only faces with three or more corners are supported")
                faces.extend([ids[0], ids[k], ids[k + 1]] for k in range(1, len(ids) - 1))
        except ValueError as error:
            raise DesignError(f"{path}, line {number}: {error}") from error
    try:
        return solids.Mesh(vertices, faces)
    except ValueError as error:
        raise DesignError(f"{path}: {error}") from error


def save_obj(path, mesh: solids.Mesh) -> None:
    """Write the only dialect the Moris loader reads: ``v x y z`` and ``f i j k``."""
    with open(path, "w", encoding="ascii") as file:
        file.writelines("v {!r} {!r} {!r}\n".format(*map(float, v)) for v in mesh.vertices)
        file.writelines("f {} {} {}\n".format(*(f + 1)) for f in mesh.faces)


class Design:
    """A design file with its solids built."""

    def __init__(self, data: dict, folder="."):
        self.data, self.folder = data, Path(folder)
        if data.get("dimension", 3) != 3:
            raise DesignError("the grid assistant supports 3D designs only")
        entries = data.get("solids") or []
        if not entries:
            raise DesignError("the design has no solids")
        self.solids: dict[str, object] = {}
        for entry in entries:
            name = entry.get("id")
            if not isinstance(name, str) or not name or name in self.solids:
                raise DesignError(f"every solid needs its own id, got {name!r}")
            self.solids[name] = self._build(name, entry)
        self.materials = {entry["id"]: entry.get("material") or DEFAULT_MATERIAL for entry in entries}
        self.csg = data.get("csg") or {"op": "union", "args": list(self.solids)}
        used = self._check_tree(self.csg)
        unused = [name for name in self.solids if name not in used]
        self.solids = {name: solid for name, solid in self.solids.items() if name in used}
        self.warnings = [f"Solid '{name}' is not used in csg, so it is left out." for name in unused] + [
            f"Solid '{name}' has {solid.open_edges()} open edges, so inside and outside are unreliable."
            for name, solid in self.solids.items()
            if solid.open_edges()
        ]

    @classmethod
    def load(cls, path) -> Design:
        try:
            data = json.loads(Path(path).read_text())
        except (OSError, json.JSONDecodeError) as error:
            raise DesignError(f"cannot read {path}: {error}") from error
        if not isinstance(data, dict):
            raise DesignError(f"{path} does not hold a design object")
        return cls(data, Path(path).parent)

    def save(self, path) -> None:
        Path(path).write_text(json.dumps(self.data, indent=2) + "\n")

    def _resolve(self, value):
        if isinstance(value, dict) and "$param" in value:
            try:
                return self.data["parameters"][value["$param"]]["value"]
            except (KeyError, TypeError) as error:
                raise DesignError(f"parameter '{value['$param']}' is not defined") from error
        if isinstance(value, list):
            return [self._resolve(item) for item in value]
        return value

    def _build(self, name, entry):
        kind = entry.get("kind")
        if kind == "mesh":
            if not entry.get("file"):
                raise DesignError(f"solid '{name}' has no file")
            return load_obj(self.folder / entry["file"])
        if kind not in _PARAMS:
            raise DesignError(f"solid '{name}' has the unknown kind {kind!r}")
        given = {key: self._resolve(value) for key, value in (entry.get("params") or {}).items()}
        values = {key: given.get(key, _DEFAULTS.get(key)) for key in _PARAMS[kind]}
        missing = [key for key, value in values.items() if value is None]
        if missing:
            raise DesignError(f"solid '{name}' ({kind}) needs {', '.join(missing)}")
        try:
            return _BUILDERS[kind](**values)
        except (TypeError, ValueError) as error:
            raise DesignError(f"solid '{name}' ({kind}): {error}") from error

    # -- Boolean tree -------------------------------------------------------------------------------

    def _check_tree(self, node) -> set:
        """Check a node and return the ids of the solids below it."""
        if isinstance(node, str):
            if node not in self.solids:
                raise DesignError(f"csg refers to the unknown solid '{node}'")
            return {node}
        if not isinstance(node, dict) or node.get("op") not in ("union", "intersection", "difference"):
            raise DesignError(f"csg node not understood: {node!r}")
        if not node.get("args"):
            raise DesignError(f"csg '{node['op']}' has no arguments")
        return set().union(*(self._check_tree(child) for child in node["args"]))

    def combine(self, inside: dict, node=None):
        """Evaluate the tree on per-solid inside flags (scalars or arrays)."""
        node = self.csg if node is None else node
        if isinstance(node, str):
            return inside[node]
        first, *rest = (self.combine(inside, child) for child in node["args"])
        for other in rest:
            if node["op"] == "union":
                first = np.logical_or(first, other)
            elif node["op"] == "intersection":
                first = np.logical_and(first, other)
            else:
                first = np.logical_and(first, np.logical_not(other))
        return first

    def material_at(self, inside: dict, node=None):
        """Material name for per-solid inside flags, or ``None`` in the void.

        A union takes the first argument that covers the point. Other operations keep the material of
        their first argument. This is the rule of ``moris_cad.csg``.
        """
        node = self.csg if node is None else node
        if isinstance(node, str):
            return self.materials[node] if inside[node] else None
        if node["op"] == "union":
            found = (self.material_at(inside, child) for child in node["args"])
            return next((name for name in found if name is not None), None)
        return self.material_at(inside, node["args"][0]) if self.combine(inside, node) else None

    def leaves(self, node=None) -> list[str]:
        """Solid ids in the order in which the tree first uses them."""
        node = self.csg if node is None else node
        if isinstance(node, str):
            return [node]
        return list(dict.fromkeys(name for child in node["args"] for name in self.leaves(child)))

    def bounds(self, node=None) -> np.ndarray:
        """Bounding box of the part. For a difference this is the box of the first argument."""
        node = self.csg if node is None else node
        if isinstance(node, str):
            return self.solids[node].bounds
        boxes = [self.bounds(child) for child in node["args"]]
        if node["op"] == "union":
            return np.array([np.min([b[0] for b in boxes], axis=0), np.max([b[1] for b in boxes], axis=0)])
        if node["op"] == "intersection":
            return np.array([np.max([b[0] for b in boxes], axis=0), np.min([b[1] for b in boxes], axis=0)])
        return boxes[0]
