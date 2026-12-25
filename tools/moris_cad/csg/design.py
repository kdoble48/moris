"""Minimal reading of ``design.json`` for the CSG compiler.

Feature 1 (``moris_cad.core``) owns the real loader and schema. This module only resolves ``$param``
references and pulls out what the compiler needs, so that this area works before ``core`` is merged.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .tree import CsgError, Node, leaves, normalize

DEFAULT_MATERIAL = "solid"


def resolve_params(value: Any, parameters: dict) -> Any:
    """Replace every ``{"$param": name}`` by the parameter's value."""
    if isinstance(value, dict):
        if set(value) == {"$param"}:
            name = value["$param"]
            if name not in parameters:
                raise CsgError(f"unknown parameter '{name}'")
            p = parameters[name]
            return p["value"] if isinstance(p, dict) else p
        return {k: resolve_params(v, parameters) for k, v in value.items()}
    if isinstance(value, list):
        return [resolve_params(v, parameters) for v in value]
    return value


class Design:
    """The solids, materials and CSG tree of a design, with parameters resolved."""

    def __init__(self, data: dict, base_dir: str | Path = "."):
        self.data = data
        self.base_dir = Path(base_dir)
        self.dimension = int(data.get("dimension", 3))
        params = data.get("parameters", {})
        self.solids: dict[str, dict] = {}
        for s in data.get("solids", []):
            if s["id"] in self.solids:
                raise CsgError(f"duplicate solid id '{s['id']}'")
            self.solids[s["id"]] = resolve_params(s, params)
        if not self.solids:
            raise CsgError("design has no solids")
        csg = data.get("csg")
        if csg is None:  # no tree: the design is the union of its solids
            ids = list(self.solids)
            csg = ids[0] if len(ids) == 1 else {"op": "union", "args": ids}
        self.csg: Node = normalize(csg, list(self.solids))
        #: solids the tree uses, in the order of ``solids`` in the file
        self.used: list[str] = [s for s in self.solids if s in set(leaves(self.csg))]

    @classmethod
    def load(cls, path: str | Path) -> "Design":
        path = Path(path)
        return cls(json.loads(path.read_text()), path.parent)

    def material(self, solid_id: str) -> str:
        return self.solids[solid_id].get("material") or DEFAULT_MATERIAL
