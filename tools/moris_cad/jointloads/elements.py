"""Shape functions of the element types that Moris writes, at their integration points."""

from dataclasses import dataclass
from itertools import product
from math import factorial

import numpy as np


@dataclass(frozen=True)
class Rule:
    """One element family: how many of its nodes are used, and its integration points."""

    dim: int
    nodes: int  # corner nodes; midside nodes of a quadratic element are not used
    values: np.ndarray  # (points, nodes) shape functions
    gradients: np.ndarray  # (points, nodes, dim) with respect to the reference coordinates
    weights: np.ndarray  # (points,)


def _simplex(dim: int, exact: bool = False) -> Rule:
    """One point at the middle, or with ``exact`` the Grundmann and Moeller rule of degree 5.

    Degree 5 integrates the stress of a displacement that is linear along each axis of a grid cell,
    times the gradient of such a weight, times the lever arm, without error.
    """
    nodes = dim + 1
    if exact:
        order, degree = 2, 5
        points, weights = [], []
        for i in range(order + 1):
            share = (-1.0) ** i * 2.0 ** (-2 * order) * (degree + dim - 2 * i) ** degree
            share /= factorial(i) * factorial(degree + dim - i)
            for powers in product(range(order - i + 1), repeat=nodes):
                if sum(powers) == order - i:
                    points.append([(2.0 * power + 1.0) / (degree + dim - 2 * i) for power in powers])
                    weights.append(share)
        values, weights = np.array(points), np.array(weights)
    else:
        values, weights = np.full((1, nodes), 1.0 / nodes), np.array([1.0 / factorial(dim)])
    gradients = np.repeat(np.vstack([-np.ones(dim), np.eye(dim)])[None], len(weights), axis=0)
    return Rule(dim, nodes, values, gradients, weights)


def _cube(dim: int) -> Rule:
    # Corner order of Exodus QUAD4 and HEX8: counter-clockwise, lower face first.
    square = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    signs = np.array(square if dim == 2 else [(*c, -1) for c in square] + [(*c, 1) for c in square], dtype=float)
    points = np.array(list(product((-1.0, 1.0), repeat=dim))) / np.sqrt(3.0)
    factors = 1.0 + signs[None] * points[:, None]  # (points, nodes, dim)
    values = factors.prod(axis=2) / 2**dim
    gradients = np.empty((len(points), len(signs), dim))
    for axis in range(dim):
        others = np.delete(factors, axis, axis=2).prod(axis=2)
        gradients[:, :, axis] = signs[None, :, axis] * others / 2**dim
    return Rule(dim, len(signs), values, gradients, np.ones(len(points)))


_FAMILIES = {"TET": _simplex(3), "HEX": _cube(3), "TRI": _simplex(2), "QUAD": _cube(2)}
_EXACT = {"TET": _simplex(3, exact=True), "TRI": _simplex(2, exact=True)}
_ALIASES = {"TETRA": "TET", "TRIANGLE": "TRI", "HEXAHEDRON": "HEX", "QUADRILATERAL": "QUAD", "SHELL": "QUAD"}
_LINEAR = {"TET": 4, "HEX": 8, "TRI": 3, "QUAD": 4}


def family_of(elem_type: str) -> str:
    family = elem_type.upper().rstrip("0123456789")
    family = _ALIASES.get(family, family)
    if family not in _FAMILIES:
        raise ValueError(f"element type {elem_type!r} is not supported (TET, HEX, TRI and QUAD are)")
    return family


def rule_for(elem_type: str, nodes_per_element: int, exact: bool = False) -> tuple[Rule, bool]:
    """The rule for an Exodus element type, and whether the element has more nodes than the rule uses.

    ``exact`` asks for the many-point rule on triangles and tetrahedra.
    """
    family = family_of(elem_type)
    rule = _EXACT.get(family, _FAMILIES[family]) if exact else _FAMILIES[family]
    return rule, nodes_per_element > _LINEAR[family]


def box_gradients(local: np.ndarray, size: np.ndarray) -> np.ndarray:
    """Gradients of the corner functions of an axis-aligned cell, at points inside it.

    ``local`` is (points, dim) from 0 to 1 across the cell, ``size`` the cell's edge lengths.
    Corner k has the bit ``k >> axis & 1`` as its place along each axis.  Returns (points, 2**dim, 3).
    """
    count, dim = local.shape
    bits = np.array([[(corner >> axis) & 1 for axis in range(dim)] for corner in range(2**dim)], dtype=float)
    factors = np.where(bits[None] > 0, local[:, None, :], 1.0 - local[:, None, :])  # (points, corners, dim)
    gradients = np.zeros((count, 2**dim, 3))
    for axis in range(dim):
        others = np.delete(factors, axis, axis=2).prod(axis=2)
        gradients[:, :, axis] = (2.0 * bits[None, :, axis] - 1.0) * others / size[axis]
    return gradients


def box_corners(dim: int) -> np.ndarray:
    """Place of each corner of a cell, 0 or 1 along each axis, in the order ``box_gradients`` uses."""
    return np.array([[(corner >> axis) & 1 for axis in range(dim)] for corner in range(2**dim)], dtype=float)


def box_values(local: np.ndarray) -> np.ndarray:
    """Corner functions of a cell at points given from 0 to 1 across it.  Returns (points, 2**dim)."""
    bits = box_corners(local.shape[1])
    return np.where(bits[None] > 0, local[:, None, :], 1.0 - local[:, None, :]).prod(axis=2)
