"""CSG trees over named solids: validation, normalization and evaluation.

A node is a solid id (``str``) or ``{"op": "union" | "intersection" | "difference", "args": [...]}``.
For a difference, the first argument is kept and the rest are removed.

Material rule (this package's choice, the contract does not fix one):

* a solid carries its own material,
* a union takes the material of the first argument that contains the point,
* an intersection and a difference take the material of their first argument.

All evaluators accept numpy boolean arrays, so the same code handles one point, many sample points
or all 2^n sign combinations of a phase table.
"""

from __future__ import annotations

from typing import Mapping, Sequence, Union

import numpy as np

Node = Union[str, dict]
OPS = ("union", "intersection", "difference")


class CsgError(ValueError):
    """Raised for a malformed CSG tree or one that names an unknown solid."""


def _key(node: Node):
    """Hashable identity of a normalized node, used to share equal subtrees."""
    if isinstance(node, str):
        return node
    return (node["op"], tuple(_key(a) for a in node["args"]))


def normalize(node: Node, solid_ids: Sequence[str] | None = None) -> Node:
    """Validate a tree and return an equivalent, flatter one.

    Nested unions and intersections are flattened, ``(a - b) - c`` becomes ``a - (b, c)``, repeated
    arguments are dropped and single-argument nodes collapse. None of this changes the region or
    the material rule above.
    """
    if isinstance(node, str):
        if solid_ids is not None and node not in solid_ids:
            raise CsgError(f"csg names solid '{node}', which is not in 'solids'")
        return node
    if not isinstance(node, dict) or "op" not in node or "args" not in node:
        raise CsgError(f"csg node must be a solid id or {{'op', 'args'}}, got {node!r}")
    op = node["op"]
    if op not in OPS:
        raise CsgError(f"unknown csg op '{op}', expected one of {OPS}")
    if not isinstance(node["args"], (list, tuple)) or len(node["args"]) == 0:
        raise CsgError(f"csg op '{op}' needs at least one argument")
    args = [normalize(a, solid_ids) for a in node["args"]]

    flat: list[Node] = []
    if op == "difference":
        first, rest = args[0], args[1:]
        if isinstance(first, dict) and first["op"] == "difference":
            rest = first["args"][1:] + rest
            first = first["args"][0]
        for a in rest:  # a - (b u c) == a - b - c
            flat.extend(a["args"] if isinstance(a, dict) and a["op"] == "union" else [a])
        seen, rest = set(), []
        for a in flat:
            if _key(a) not in seen:
                seen.add(_key(a))
                rest.append(a)
        return first if not rest else {"op": op, "args": [first] + rest}

    for a in args:
        flat.extend(a["args"] if isinstance(a, dict) and a["op"] == op else [a])
    seen, out = set(), []
    for a in flat:
        if _key(a) not in seen:
            seen.add(_key(a))
            out.append(a)
    return out[0] if len(out) == 1 else {"op": op, "args": out}


def leaves(node: Node) -> list[str]:
    """Solid ids used by the tree, each once, in first-use order."""
    out: list[str] = []

    def walk(n):
        if isinstance(n, str):
            if n not in out:
                out.append(n)
        else:
            for a in n["args"]:
                walk(a)

    walk(node)
    return out


def depth(node: Node) -> int:
    return 0 if isinstance(node, str) else 1 + max(depth(a) for a in node["args"])


def evaluate(node: Node, inside: Mapping[str, np.ndarray]) -> np.ndarray:
    """Inside/outside of the tree, given inside/outside of every solid."""
    if isinstance(node, str):
        return np.asarray(inside[node], dtype=bool)
    vals = [evaluate(a, inside) for a in node["args"]]
    if node["op"] == "union":
        return np.logical_or.reduce(vals)
    if node["op"] == "intersection":
        return np.logical_and.reduce(vals)
    out = vals[0]
    for v in vals[1:]:
        out = out & ~v
    return out


def evaluate_material(node: Node, inside: Mapping[str, np.ndarray], material_index: Mapping[str, int]) -> np.ndarray:
    """Material index at each point, or -1 outside the tree. See the material rule in the module docstring."""
    if isinstance(node, str):
        return np.where(np.asarray(inside[node], dtype=bool), material_index[node], -1)
    if node["op"] == "union":
        out = evaluate_material(node["args"][0], inside, material_index)
        for a in node["args"][1:]:
            out = np.where(out < 0, evaluate_material(a, inside, material_index), out)
        return out
    return np.where(evaluate(node, inside), evaluate_material(node["args"][0], inside, material_index), -1)


def to_string(node: Node) -> str:
    """Compact infix form for messages: ``(a | b) - c``."""
    if isinstance(node, str):
        return node
    sym = {"union": " | ", "intersection": " & ", "difference": " - "}[node["op"]]
    return "(" + sym.join(to_string(a) for a in node["args"]) + ")"
