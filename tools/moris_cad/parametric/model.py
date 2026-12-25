"""A design.json file with named dimensions and a feature history.

The history lives in the design file under one extra key:

    "history": {"features": [...], "result": "part", "segments": 64}

Rebuilding replaces `solids` and `csg` and leaves every other key alone.
"""

import copy
import json
import math
import os
import re
from dataclasses import dataclass, field
from pathlib import Path

from . import features as ft
from . import solids as so
from .errors import ParameterError, ParametricError
from .parameters import Parameters

SCHEMA = "moris-cad/1"


@dataclass
class Build:
    """The result of a rebuild."""

    tree: object
    solids: list                    # design.json entries
    csg: object                     # design.json entry
    meshes: dict                    # relative file -> solid or tree written as OBJ
    history: ft.History
    volume: float
    bounds: list
    pieces: int
    warnings: list = field(default_factory=list)

    def report(self):
        return {
            "volume": self.volume,
            "bounds": self.bounds,
            "pieces": self.pieces,
            "solids": len(self.solids),
            "warnings": self.warnings,
            "features": self.history.status,
        }


def _numbers(solid, parameters):
    """Everything about a solid that Moris would see, with links read from `parameters`."""
    entry = so.describe(solid)
    if entry is None:
        return [*solid.matrix.ravel(), solid.dims.get("height", 0.0),
                *(value for key in ("profile", "size") if key in solid.dims
                  for value in solid.dims[key].ravel())]
    found = []
    for item in entry["params"].values():
        for value in item if isinstance(item, list) else [item]:
            linked = isinstance(value, dict)
            found.append(parameters.value(value["$param"]) if linked else value)
    return found


class Model:
    def __init__(self, design, folder="."):
        self.design = copy.deepcopy(design)
        self.folder = Path(folder)
        self.design.setdefault("schema", SCHEMA)
        if self.design["schema"] != SCHEMA:
            raise ParametricError(f"schema '{self.design['schema']}' is not '{SCHEMA}'")
        if self.design.get("dimension", 3) != 3:
            raise ParametricError("the design history supports 3D designs only")
        self.design.setdefault("name", "design")
        self.design.setdefault("units", "m")
        self.design.setdefault("dimension", 3)
        self.design.setdefault("parameters", {})
        self.design.setdefault("history", {}).setdefault("features", [])
        self.parameters = Parameters(self.design["parameters"], self.design["units"])

    @classmethod
    def load(cls, path):
        path = Path(path)
        try:
            design = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as error:
            raise ParametricError(f"{path.name} is not valid JSON: {error}") from None
        if not isinstance(design, dict):
            raise ParametricError(f"{path.name} is not a design file")
        return cls(design, path.parent)

    @property
    def features(self):
        return self.design["history"]["features"]

    @property
    def result(self):
        """Id of the feature that is the finished part: the last one unless set."""
        return self.design["history"].get("result") or self.features[-1].get("id")

    @property
    def segments(self):
        segments = self.design["history"].get("segments", 64)
        if not isinstance(segments, int) or not 8 <= segments <= 1024 or segments % 4:
            raise ParametricError("history.segments must be a multiple of 4 from 8 to 1024")
        return segments

    def set(self, name, value, **options):
        """Create or change a dimension, such as `set("wall_t", "3 mm", min="1 mm")`."""
        self.parameters.set(name, value, **options)

    def add(self, type, id, **options):
        """Append a feature and return its id."""
        self.features.append({"id": id, "type": type, **options})
        return id

    # -- rebuilding -----------------------------------------------------------------

    def evaluate(self):
        """Resolve dimensions and features to numbers without computing any mesh."""
        self.parameters.refresh()
        history = ft.evaluate(self.features, self.parameters)
        self._result_body(history)
        return history

    def _result_body(self, history):
        if self.result not in history.bodies:
            raise ParametricError(f"history.result '{self.result}' is not a feature")
        body = history.bodies[self.result]
        if body is None:
            raise ParametricError(f"the result '{self.result}' is suppressed")
        return body

    def rebuild(self, as_mesh=False):
        """Rebuild the part. Raises without touching the stored solids if anything fails.

        With `as_mesh` the finished part becomes one mesh solid. That keeps the
        number of Moris geometries at one, but no dimension stays linked.
        """
        from .kernel import Kernel

        values = self.parameters.refresh()
        kernel = Kernel(self.segments)
        history = ft.evaluate(self.features, self.parameters, kernel.inspect)
        tree = self._result_body(history)
        shape = kernel.body(tree)

        entries, meshes = [], {}
        if as_mesh:
            name = f"{self.result}_mesh"
            entries.append(self._mesh_entry(name, tree, meshes))
            csg = name
        else:
            for solid in so.leaves(tree).values():
                entry = so.describe(solid)
                if entry is None:
                    entries.append(self._mesh_entry(solid.id, solid, meshes, solid.material))
                    continue
                entry = {"id": solid.id, **entry}
                if solid.material:
                    entry["material"] = solid.material
                entries.append(entry)
            csg = self._csg(tree)

        self._kernel = kernel
        bounds = shape.bounding_box()
        build = Build(tree, entries, csg, meshes, history, shape.volume(),
                      [list(bounds[:3]), list(bounds[3:])], len(shape.decompose()))
        build.warnings = self._warnings(build, values, as_mesh)
        self._check_foreign_solids(entries)
        self.design["solids"] = entries
        self.design["csg"] = csg
        self.design["history"]["generated"] = [entry["id"] for entry in entries]
        return build

    def _mesh_entry(self, name, tree, meshes, material=None):
        stem = re.sub(r"[^A-Za-z0-9_-]+", "_", self.design.get("name") or "design")
        file = f"{stem}_parts/{name}.obj"
        meshes[file] = tree
        entry = {"id": name, "kind": "mesh", "file": file}
        if material:
            entry["material"] = material
        return entry

    def _csg(self, item):
        if isinstance(item, so.Solid):
            return item.id
        return {"op": item.op, "args": [self._csg(child) for child in item.args]}

    def _check_foreign_solids(self, entries):
        """Refuse to drop solids that somebody added to the file outside the history."""
        ours = {entry["id"] for entry in entries} | set(self.design["history"].get("generated", []))
        foreign = [s.get("id") for s in self.design.get("solids", []) if s.get("id") not in ours]
        if foreign:
            raise ParametricError(
                f"solid '{foreign[0]}' was not made by the history and would be lost; "
                "remove it from 'solids' first")

    def _warnings(self, build, values, as_mesh):
        found = [f"{state['id']}: {state['warning']}"
                 for state in build.history.status if "warning" in state]
        used, stack = set(), [self.result]
        while stack:
            name = stack.pop()
            if name not in used:
                used.add(name)
                feature = next(f for f in self.features if f["id"] == name)
                stack.extend(ft.references(feature))
        found += [f"{f['id']}: not part of the result '{self.result}'"
                  for f in self.features if f["id"] not in used]
        if build.pieces > 1:
            found.append(f"the part is in {build.pieces} separate pieces")

        ids = {entry["id"] for entry in build.solids}
        found += [f"region '{region.get('id')}' refers to missing solid '{region['solid']}'"
                  for region in self.design.get("regions", [])
                  if region.get("solid") is not None and region["solid"] not in ids]
        for name in values:
            if self.parameters.table[name].get("design_variable"):
                found += self._unlinked(name, build.tree, as_mesh)
        return found

    def _unlinked(self, name, tree, as_mesh):
        """Check that Moris, which sees only `$param` links, would move the same geometry.

        Nudge the dimension, rebuild, and compare with the present solids after
        the same nudge has been applied through their links alone.
        """
        table = copy.deepcopy(self.parameters.table)
        entry = table[name]
        span = entry["max"] - entry["min"]
        if span == 0:
            return []
        step = 1e-3 * span
        entry["value"] += step if entry["value"] + step <= entry["max"] else -step
        nudged = Parameters(table, self.parameters.units)
        try:
            history = ft.evaluate(self.features, nudged)
        except ParametricError as error:
            return [f"design variable '{name}': the part fails close to its present size ({error})"]
        after = list(so.leaves(history.bodies[self.result]).values())
        before = list(so.leaves(tree).values())
        same, moves = len(after) == len(before), False
        if same:
            for old, new in zip(before, after):
                a, b, start = (_numbers(old, nudged), _numbers(new, nudged),
                               _numbers(old, self.parameters))
                tolerance = 1e-6 * step
                same &= len(a) == len(b) and all(
                    math.isclose(x, y, rel_tol=1e-12, abs_tol=tolerance) for x, y in zip(a, b))
                moves |= len(b) != len(start) or any(
                    not math.isclose(x, y, rel_tol=1e-12, abs_tol=tolerance)
                    for x, y in zip(start, b))
        if same and not moves:
            return [f"design variable '{name}' does not change the part"]
        if not same or as_mesh:
            return [f"design variable '{name}' also shapes the part through expressions, patterns "
                    "or meshes; Moris only sees direct links, so its sensitivities are incomplete"]
        return []

    # -- saving -----------------------------------------------------------------------

    def save(self, path, build):
        """Write the OBJ files and then the design file. `build` comes from `rebuild`."""
        path = Path(path)
        for file, tree in build.meshes.items():
            target = path.parent / file
            target.parent.mkdir(parents=True, exist_ok=True)
            so.write_obj(target, *self._kernel.mesh(tree))
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_name(path.name + ".tmp")
        temporary.write_text(json.dumps(self.design, indent=2) + "\n", encoding="utf-8")
        os.replace(temporary, path)
        return path

    # -- optimized values -----------------------------------------------------------------

    def design_variables(self):
        """Design variables with value and bounds, in file order."""
        return {name: {key: entry[key] for key in ("value", "min", "max")}
                for name, entry in self.parameters.table.items() if entry.get("design_variable")}

    def link_order(self):
        """One dimension name per design variable link, in the order of `solids`."""
        names = []
        for solid in self.design.get("solids", []):
            for item in solid.get("params", {}).values():
                for value in item if isinstance(item, list) else [item]:
                    if isinstance(value, dict) and self.parameters.table.get(
                            value["$param"], {}).get("design_variable"):
                        names.append(value["$param"])
        return names

    def apply_optimized(self, values, tolerance=1e-6):
        """Store optimized values, in design units (angles in radians), for design variables only."""
        variables = self.design_variables()
        accepted = {}
        for name, value in values.items():
            if name not in variables:
                raise ParameterError(name, "is not a design variable")
            if isinstance(value, bool) or not isinstance(value, (int, float)) \
                    or not math.isfinite(value):
                raise ParameterError(name, f"optimized value {value!r} is not a finite number")
            low, high = variables[name]["min"], variables[name]["max"]
            slack = tolerance * (high - low)
            if not low - slack <= value <= high + slack:
                raise ParameterError(
                    name, f"optimized value {value:g} is outside its bounds {low:g} to {high:g}")
            accepted[name] = min(max(float(value), low), high)
        for name, value in accepted.items():
            self.parameters.table[name]["value"] = value
        return accepted
