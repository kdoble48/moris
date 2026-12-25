"""Compile a CSG tree to Moris GEN parameters, as a phase table or as a field tree.

Phase table: every solid is one Moris geometry and the tree is evaluated for all 2^n sign
combinations. Field tree: the tree becomes ``COMBINED_FIELDS`` (min = union, max = intersection) and
``SCALED_FIELD`` (factor -1 = complement) nodes, with one geometry per material.

Two facts about Moris shape the output (see NOTES.md for the code references):

* The phase table size is taken from the number of parameter lists in ``GEN::GEOMETRIES``, so helper
  fields that are not geometries are put in ``GEN::PROPERTIES``.
* The design factory builds a geometry only once its dependencies exist, so geometries with
  dependencies can be numbered after ones without. ``design_factory_order`` reproduces that loop and
  the phase table is written in the resulting order.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field as dc_field
from typing import Sequence

import numpy as np

from . import primitives
from .design import Design
from .tree import CsgError, Node, _key, evaluate, evaluate_material, leaves, to_string

#: ``auto`` uses a phase table up to this many solids. 2^8 = 256 entries is still readable and instant.
AUTO_PHASE_TABLE_MAX = 8
#: A phase table is refused above this many solids. See NOTES.md for the measurements.
HARD_PHASE_TABLE_MAX = 18
#: Moris: ``MAX_GEOMETRIES`` in projects/PRM/ENM/src/GEN_Data_Types.hpp
MORIS_MAX_GEOMETRIES = 500
ANALYTIC_KINDS = ("sphere", "plane", "ellipsoid", "box")


def sanitize(name: str) -> str:
    """Moris passes names in comma-separated strings, so keep to letters, digits and underscores."""
    return re.sub(r"[^A-Za-z0-9_]", "_", name)


# ------------------------------------------------------------------------------------- field tree IR


@dataclass(frozen=True)
class F:
    """A field: ``solid`` (args = id), ``neg`` (one arg), ``min`` or ``max`` (two or more args)."""

    kind: str
    args: tuple

    def size(self, seen=None) -> int:
        seen = set() if seen is None else seen
        if self in seen:
            return 0
        seen.add(self)
        return 1 + sum(a.size(seen) for a in self.args if isinstance(a, F))


def _neg(f: F) -> F:
    return f.args[0] if f.kind == "neg" else F("neg", (f,))


def _combine(kind: str, parts: Sequence[F]) -> F:
    flat: list[F] = []
    for p in parts:
        for q in p.args if p.kind == kind else (p,):
            if q not in flat:
                flat.append(q)
    return flat[0] if len(flat) == 1 else F(kind, tuple(flat))


class FieldBuilder:
    """Builds region and per-material fields for a tree, sharing equal subtrees."""

    def __init__(self, material_index: dict[str, int]):
        self.material_index = material_index
        self._region: dict = {}
        self._owned: dict = {}
        self._mats: dict = {}

    def materials(self, node: Node) -> frozenset:
        k = _key(node)
        if k not in self._mats:
            if isinstance(node, str):
                self._mats[k] = frozenset([self.material_index[node]])
            elif node["op"] == "union":
                self._mats[k] = frozenset().union(*[self.materials(a) for a in node["args"]])
            else:
                self._mats[k] = self.materials(node["args"][0])
        return self._mats[k]

    def region(self, node: Node) -> F:
        k = _key(node)
        if k not in self._region:
            if isinstance(node, str):
                f = F("solid", (node,))
            else:
                parts = [self.region(a) for a in node["args"]]
                if node["op"] == "union":
                    f = _combine("min", parts)
                elif node["op"] == "intersection":
                    f = _combine("max", parts)
                else:
                    f = _combine("max", [parts[0]] + [_neg(p) for p in parts[1:]])
            self._region[k] = f
        return self._region[k]

    def owned(self, node: Node, mat: int) -> F | None:
        """Field of the part of ``node`` whose material is ``mat``, or ``None`` if there is none."""
        k = (_key(node), mat)
        if k in self._owned:
            return self._owned[k]
        if mat not in self.materials(node):
            f = None
        elif self.materials(node) == {mat}:
            f = self.region(node)
        elif node["op"] == "union":
            # an argument owns a point unless an earlier argument of another material covers it
            parts, blockers = [], []
            for a in node["args"]:
                e = self.owned(a, mat)
                if e is not None:
                    parts.append(_combine("max", [e] + [_neg(b) for b in blockers]) if blockers else e)
                if self.materials(a) != {mat}:
                    blockers.append(self.region(a))
            f = _combine("min", parts)
        else:
            first = self.owned(node["args"][0], mat)
            rest = [self.region(a) for a in node["args"][1:]]
            f = _combine("max", [first] + [r if node["op"] == "intersection" else _neg(r) for r in rest])
        self._owned[k] = f
        return f


# ------------------------------------------------------------------------------------ parameter lists


def _xyz(prefix: str, v) -> dict:
    return {f"{prefix}_{a}": float(c) for a, c in zip("xyz", v)}


class Lowering:
    """Turns solids and field nodes into Moris parameter lists."""

    def __init__(self, design: Design):
        self.design = design
        self.geometries: list[dict] = []
        self.helpers: list[dict] = []
        self.tessellated: dict[str, str] = {}
        self.leaf_solid: dict[str, str] = {}
        self._names: dict[F, str] = {}
        self._count = 0

    def _add(self, plist: dict, geometry: bool) -> str:
        plist["design"] = "geometry" if geometry else "field"
        (self.geometries if geometry else self.helpers).append(plist)
        return plist["name"]

    def _solid(self, sid: str, name: str, geometry: bool) -> str:
        solid = self.design.solids[sid]
        kind, p = solid["kind"], solid.get("params", {})
        if kind not in primitives.KINDS:
            raise CsgError(f"solid '{sid}' has unknown kind '{kind}'")
        if kind == "sphere":
            params = {**_xyz("center", primitives._vec(p, "center", default=[0, 0, 0])), "radius": float(p["radius"])}
            return self._add({"name": name, "field_type": "SPHERE", "set": params}, geometry)
        if kind == "plane":
            n = primitives._unit(primitives._vec(p, "normal", "axis"))
            params = {**_xyz("center", primitives._vec(p, "point", "center")), **_xyz("normal", n)}
            return self._add({"name": name, "field_type": "PLANE", "set": params}, geometry)
        if kind == "ellipsoid":
            params = {**_xyz("center", primitives._vec(p, "center", default=[0, 0, 0])),
                      **_xyz("semidiameter", primitives._vec(p, "size") / 2), "exponent": 2.0}
            return self._add({"name": name, "field_type": "SUPERELLIPSOID", "set": params}, geometry)
        if kind == "box":  # intersection of six half-spaces: exact sign, no meshing error
            c, hs = primitives._vec(p, "center", default=[0, 0, 0]), primitives._vec(p, "size") / 2
            deps = []
            for ax, letter in enumerate("xyz"):
                for sign, tag in ((-1.0, "lo"), (1.0, "hi")):
                    n, pt = np.zeros(3), c.copy()
                    n[ax], pt[ax] = sign, c[ax] + sign * hs[ax]
                    deps.append(self._add({"name": f"{name}__{letter}{tag}", "field_type": "PLANE",
                                           "set": {**_xyz("center", pt), **_xyz("normal", n)}}, False))
            return self._add({"name": name, "field_type": "COMBINED_FIELDS",
                              "set": {"dependencies": deps, "use_minimum": False}}, geometry)
        if kind == "mesh":
            path = solid["file"]
        else:  # cylinder, capsule, cone, torus: no analytic Moris field yet, use a tessellated OBJ
            path = self.tessellated.setdefault(sid, f"{sanitize(sid)}.obj")
        self.leaf_solid[name] = sid
        params = {"sdf_object_path": path, "sdf_object_offset": [0.0, 0.0, 0.0], "sdf_shift": 0.0}
        return self._add({"name": name, "field_type": "SIGNED_DISTANCE_OBJECT", "set": params}, geometry)

    def lower(self, f: F, geometry: bool = False, name: str | None = None) -> str:
        """Emit ``f`` and everything it needs; return its Moris field name."""
        if f in self._names and not geometry:
            return self._names[f]
        if f in self._names and geometry:
            # already emitted as a helper: a geometry needs its own list, so wrap it
            return self._add({"name": name, "field_type": "SCALED_FIELD",
                              "set": {"dependencies": [self._names[f]], "scaling_factor": 1.0}}, True)
        if f.kind == "solid":
            name = name or sanitize(f.args[0])
            self._solid(f.args[0], name, geometry)
        else:
            deps = [self.lower(a) for a in f.args]
            if name is None:
                self._count += 1
                name = f"not_{deps[0]}" if f.kind == "neg" else f"csg_{self._count}"
            if f.kind == "neg":
                params = {"dependencies": deps, "scaling_factor": -1.0}
                self._add({"name": name, "field_type": "SCALED_FIELD", "set": params}, geometry)
            else:
                params = {"dependencies": deps, "use_minimum": f.kind == "min"}
                self._add({"name": name, "field_type": "COMBINED_FIELDS", "set": params}, geometry)
        self._names[f] = name
        return name


def design_factory_order(geometries: list[dict], helpers: list[dict]) -> list[str]:
    """Order in which Moris numbers the geometries.

    Mirrors ``Design_Factory::Design_Factory`` in projects/GEN/src/ADV/cl_GEN_Design_Factory.cpp: it
    sweeps the geometry lists followed by the property lists, building whatever has its dependencies
    ready, and repeats until all are built. Geometry indices follow build order, not list order.
    """
    pending = [dict(p) for p in geometries + helpers]
    built: set[str] = set()
    order: list[str] = []
    todo = len(pending)
    while todo:
        progressed = False
        for p in pending:
            if p.get("_done"):
                continue
            if all(d in built for d in p["set"].get("dependencies", [])):
                built.add(p["name"])
                p["_done"] = True
                todo -= 1
                progressed = True
                if p["design"] == "geometry":
                    order.append(p["name"])
        if not progressed:
            raise CsgError("field dependency not found or circular")
    return order


# ------------------------------------------------------------------------------------------ compile


@dataclass
class Compiled:
    strategy: str
    reason: str
    tree: str
    geometry_order: list[str]
    phase_names: list[str]
    phase_table: list[int]
    geometries: list[dict]
    helpers: list[dict]
    tessellated: dict[str, str] = dc_field(default_factory=dict)
    leaf_solid: dict[str, str] = dc_field(default_factory=dict)
    warnings: list[str] = dc_field(default_factory=list)
    report: dict = dc_field(default_factory=dict)

    @property
    def phase_table_string(self) -> str:
        return ",".join(str(i) for i in self.phase_table)


def table_index_signs(n: int) -> np.ndarray:
    """``signs[e, i]`` is True when geometry ``i`` is positive (outside) in table entry ``e``.

    Phase_Table::get_phase_index: entry = sum_i 2^(n-1-i) * bit(i), so geometry 0 is the top bit.
    """
    e = np.arange(2**n, dtype=np.int64)
    return ((e[:, None] >> (n - 1 - np.arange(n))[None, :]) & 1).astype(bool)


def _material_index(design: Design, tree: Node) -> tuple[dict[str, int], list[str]]:
    names: list[str] = []
    for sid in leaves(tree):
        if design.material(sid) not in names:
            names.append(design.material(sid))
    return {sid: names.index(design.material(sid)) for sid in leaves(tree)}, names


def _phases(mat_table: np.ndarray, names: list[str], void_phase: str) -> tuple[list[int], list[str], list[str]]:
    """Renumber materials so that only ones that occur get a phase; void goes last or first."""
    used = [m for m in range(len(names)) if np.any(mat_table == m)]
    dropped = [names[m] for m in range(len(names)) if m not in used]
    offset = 1 if void_phase == "first" else 0
    lut = np.full(len(names) + 1, 0 if void_phase == "first" else len(used))  # index -1 = void
    for new, m in enumerate(used):
        lut[m] = new + offset
    phase_names = [names[m] for m in used]
    phase_names = ["void"] + phase_names if void_phase == "first" else phase_names + ["void"]
    return [int(v) for v in lut[mat_table]], phase_names, dropped


def choose_strategy(num_solids: int, num_materials: int) -> tuple[str, str]:
    """Pick a strategy by solid count and say why."""
    if num_solids <= AUTO_PHASE_TABLE_MAX:
        return "phase_table", (
            f"{num_solids} solids give a table of {2**num_solids} entries, within the limit of "
            f"{AUTO_PHASE_TABLE_MAX} solids ({2**AUTO_PHASE_TABLE_MAX} entries). Each solid stays its own geometry, "
            "so its surface is cut exactly once and its dimensions stay independent.")
    return "field_tree", (
        f"{num_solids} solids would need a table of 2^{num_solids} = {2**num_solids} entries. The field tree needs "
        f"{num_materials} geometr{'y' if num_materials == 1 else 'ies'} (one per material) and a table of {2**num_materials}.")


def compile_design(design: Design, strategy: str = "auto", void_phase: str = "last") -> Compiled:
    """Compile ``design.csg``. ``strategy`` is ``auto``, ``phase_table`` or ``field_tree``."""
    if design.dimension != 3:
        raise CsgError("only 3D designs are supported so far")
    if void_phase not in ("last", "first"):
        raise CsgError("void_phase must be 'last' or 'first'")
    tree = design.csg
    mat_index, mat_names = _material_index(design, tree)
    warnings: list[str] = []

    # solids whose sign never changes the outcome are not needed as geometries
    relevant = list(design.used)
    if len(relevant) <= HARD_PHASE_TABLE_MAX:
        changed = True
        while changed and relevant:
            changed = False
            signs = table_index_signs(len(relevant))
            for i, sid in enumerate(relevant):
                rest = {s: ~signs[:, j] for j, s in enumerate(relevant) if s != sid}
                a = evaluate_material(tree, {**rest, sid: np.ones(len(signs), bool)}, mat_index)
                b = evaluate_material(tree, {**rest, sid: np.zeros(len(signs), bool)}, mat_index)
                if np.array_equal(a, b):
                    warnings.append(f"solid '{sid}' never changes the result and is left out")
                    tree = _substitute(tree, sid)
                    relevant.remove(sid)
                    changed = True
                    break
            if tree is None:
                raise CsgError("the csg tree is empty whatever its solids are, for example 'a - a'")

    reason = "requested"
    if strategy == "auto":
        strategy, reason = choose_strategy(len(relevant), len(set(mat_index[s] for s in relevant)))
    if strategy not in ("phase_table", "field_tree"):
        raise CsgError(f"unknown strategy '{strategy}'")

    low = Lowering(design)
    report: dict = {"solids": len(relevant), "materials": mat_names}
    if strategy == "phase_table":
        n = len(relevant)
        if n > HARD_PHASE_TABLE_MAX:
            raise CsgError(f"a phase table for {n} solids has 2^{n} entries; the limit is {HARD_PHASE_TABLE_MAX} "
                           "solids. Use strategy 'field_tree'.")
        for sid in relevant:
            low.lower(F("solid", (sid,)), geometry=True)
        order = design_factory_order(low.geometries, low.helpers)
        by_name = {sanitize(s): s for s in relevant}
        signs = table_index_signs(n)
        inside = {by_name[g]: ~signs[:, i] for i, g in enumerate(order)}
        mat_table = evaluate_material(tree, inside, mat_index)
        table, phase_names, dropped = _phases(mat_table, mat_names, void_phase)
        infeasible = _infeasible_entries(design, [by_name[g] for g in order], signs)
        report.update(table_entries=2**n, infeasible_entries=int(infeasible.sum()))
        feasible_mats = set(np.unique(mat_table[~infeasible]).tolist())
        for m, name in enumerate(mat_names):
            if name not in dropped and m not in feasible_mats:
                warnings.append(f"material '{name}' only occurs where bounding boxes do not overlap: its phase is empty")
    else:
        fb = FieldBuilder(mat_index)
        owned = [(m, fb.owned(tree, m)) for m in range(len(mat_names))]
        owned = [(m, f) for m, f in owned if f is not None]
        if len(owned) > HARD_PHASE_TABLE_MAX:
            raise CsgError(f"{len(owned)} materials need a table of 2^{len(owned)} entries")
        dropped = [mat_names[m] for m in range(len(mat_names)) if m not in [o[0] for o in owned]]
        for m, f in owned:
            low.lower(f, geometry=True, name=f"mat_{sanitize(mat_names[m])}")
        order = design_factory_order(low.geometries, low.helpers)
        rank = {f"mat_{sanitize(mat_names[m])}": k for k, (m, _) in enumerate(owned)}
        signs = table_index_signs(len(order))
        void = 0 if void_phase == "first" else len(owned)
        offset = 1 if void_phase == "first" else 0
        # regions are disjoint; if two claim an entry (cannot occur), the first material wins
        claimed = np.full(len(signs), len(owned))
        for i, g in enumerate(order):
            claimed = np.where(~signs[:, i], np.minimum(claimed, rank[g]), claimed)
        table_arr = np.where(claimed < len(owned), claimed + offset, void)
        table = [int(v) for v in table_arr]
        names = [mat_names[m] for m, _ in owned]
        phase_names = ["void"] + names if void_phase == "first" else names + ["void"]
        report.update(table_entries=len(table), field_nodes=len(low.geometries) + len(low.helpers),
                      infeasible_entries=int(((~signs).sum(axis=1) > 1).sum()))
        if len(owned) > 1:
            warnings.append("field tree with several materials: two geometries share the surface where two materials "
                            "meet. Coincident interfaces are untested in XTK; prefer the phase table when it is affordable.")
    explicit = {s.get("material") for s in design.solids.values()}
    for name in dropped:
        if name not in explicit:
            continue  # default material of solids that are only subtracted
        warnings.append(f"material '{name}' never occurs in the result and gets no phase")
    if low.tessellated:
        warnings.append("no analytic Moris field for: " + ", ".join(sorted(low.tessellated))
                        + ". They are written as tessellated OBJ files (feature 15 adds analytic fields).")
    if len(order) > MORIS_MAX_GEOMETRIES:
        raise CsgError(f"{len(order)} geometries exceed Moris' MAX_GEOMETRIES = {MORIS_MAX_GEOMETRIES}")
    return Compiled(strategy, reason, to_string(tree), order, phase_names, table, low.geometries, low.helpers,
                    low.tessellated, low.leaf_solid, warnings, report)


def _substitute(node: Node, sid: str) -> Node | None:
    """Replace a solid that does not matter by the empty set. ``None`` stands for an empty subtree."""
    if isinstance(node, str):
        return None if node == sid else node
    args = [_substitute(a, sid) for a in node["args"]]
    if node["op"] == "difference":
        if args[0] is None:
            return None
        rest = [a for a in args[1:] if a is not None]
        return args[0] if not rest else {"op": "difference", "args": [args[0]] + rest}
    if node["op"] == "intersection" and any(a is None for a in args):
        return None
    args = [a for a in args if a is not None]
    if not args:
        return None
    return args[0] if len(args) == 1 else {"op": node["op"], "args": args}


def _infeasible_entries(design: Design, order: list[str], signs: np.ndarray) -> np.ndarray:
    """Entries that cannot occur because two solids whose bounding boxes are disjoint are both 'inside'."""
    boxes = [primitives.bounds(design.solids[s], design.base_dir) for s in order]
    bad = np.zeros(len(signs), dtype=bool)
    for i in range(len(order)):
        for j in range(i + 1, len(order)):
            if boxes[i] is None or boxes[j] is None:
                continue
            if np.any(boxes[i][0] > boxes[j][1]) or np.any(boxes[j][0] > boxes[i][1]):
                bad |= ~signs[:, i] & ~signs[:, j]
    return bad


# -------------------------------------------------------------------- what Moris would compute


def simulate_moris(compiled: Compiled, design: Design, points: np.ndarray) -> np.ndarray:
    """Phase index at each point, computed from the emitted parameter lists the way Moris would.

    Fields are evaluated from the parameter values alone (sphere, plane, superellipsoid, scaled and
    combined fields). Object files use this package's exact inside test for the original solid.
    """
    values: dict[str, np.ndarray] = {}
    pending = compiled.geometries + compiled.helpers
    while len(values) < len(pending):
        before = len(values)
        for p in pending:
            s = p["set"]
            if p["name"] in values or any(d not in values for d in s.get("dependencies", [])):
                continue
            t = p["field_type"]
            if t == "SPHERE":
                c = np.array([s["center_x"], s["center_y"], s["center_z"]])
                v = np.linalg.norm(points - c, axis=1) - s["radius"]
            elif t == "PLANE":
                c = np.array([s["center_x"], s["center_y"], s["center_z"]])
                v = (points - c) @ np.array([s["normal_x"], s["normal_y"], s["normal_z"]])
            elif t == "SUPERELLIPSOID":
                c = np.array([s["center_x"], s["center_y"], s["center_z"]])
                a = np.array([s["semidiameter_x"], s["semidiameter_y"], s["semidiameter_z"]])
                v = (np.abs((points - c) / a) ** s["exponent"]).sum(axis=1) ** (1 / s["exponent"]) - 1.0
            elif t == "SCALED_FIELD":
                v = s["scaling_factor"] * values[s["dependencies"][0]]
            elif t == "COMBINED_FIELDS":
                stack = np.stack([values[d] for d in s["dependencies"]])
                v = stack.min(axis=0) if s["use_minimum"] else stack.max(axis=0)
            elif t == "SIGNED_DISTANCE_OBJECT":
                v = primitives.field(design.solids[compiled.leaf_solid[p["name"]]], design.base_dir)(points)
            else:
                raise CsgError(f"cannot simulate field type {t}")
            values[p["name"]] = v
        if len(values) == before:
            raise CsgError("field dependency not found or circular")
    n = len(compiled.geometry_order)
    entry = np.zeros(len(points), dtype=np.int64)
    for i, g in enumerate(compiled.geometry_order):
        entry += (2 ** (n - 1 - i)) * (values[g] > 0)
    return np.asarray(compiled.phase_table)[entry]


def reference_phases(design: Design, compiled: Compiled, points: np.ndarray) -> np.ndarray:
    """Phase index at each point straight from the tree and the solids, without Moris parameters."""
    inside = {s: primitives.field(design.solids[s], design.base_dir)(points) < 0 for s in design.used}
    mat_index, mat_names = _material_index(design, design.csg)
    mats = evaluate_material(design.csg, inside, mat_index)
    lut = {name: i for i, name in enumerate(compiled.phase_names)}
    out = np.full(len(points), lut["void"])
    for m, name in enumerate(mat_names):
        if name in lut:
            out[mats == m] = lut[name]
    return out
