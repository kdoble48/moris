"""Symmetric parts: solve one half and mirror it.

Two equal arms of a design compete. The stiffer one carries more of the load, so it gets more of the material, until the other one
breaks. With a mirror plane in the middle, both sides stay the same, and the optimization takes half the time.
"""

from __future__ import annotations

import copy
import math
from pathlib import Path

import numpy as np

from moris_cad.reconstruct.export import read_obj
from moris_cad.reconstruct.surface import Surface, compact

from .solids import cad_part

# Relative to the size of the part.
_CLOSE = 1e-5


def mirror_axes(design: dict, folder: Path) -> list[int]:
    """The axes (0 is x) across which the part, its supports and its loads are symmetric about the middle of the part."""
    part = cad_part(design, folder)
    box = np.array(part.bounding_box()).reshape(2, 3)
    middle, size = box.mean(axis=0), float(np.ptp(box, axis=0).max())
    found = []
    for axis in range(3):
        normal = [float(i == axis) for i in range(3)]
        other = part.translate(-middle).mirror(normal).translate(middle)
        if (part - other).volume() + (other - part).volume() < _CLOSE * part.volume() and all(
                _is_symmetric(region, design, folder, axis, middle, size) for region in design["regions"]):
            found.append(axis)
    return found


def _is_symmetric(region: dict, design: dict, folder: Path, axis: int, middle: np.ndarray, size: float) -> bool:
    value = region.get("value")
    if isinstance(value, (list, tuple)) and value[axis]:
        return False
    file = next(solid["file"] for solid in design["solids"] if solid["id"] == region["solid"])
    vertices, faces = read_obj(folder / file)
    corners = (vertices[faces[region["selector"]["ids"]]] - middle) / size
    areas = np.linalg.norm(np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]), axis=1) / 2
    # Points in the middle of the edges give the exact integral of squares over a triangle.
    points = (corners + np.roll(corners, 1, axis=1)) / 2
    first = np.einsum("t,tpi->i", areas, points)
    second = np.einsum("t,tpi,tpj->ij", areas, points, points)
    second[axis, axis] = 0.0
    return max(abs(first[axis]), np.abs(second[axis]).max()) < _CLOSE * 3 * areas.sum()


def grid(design: dict, folder: Path, mirrors: list[int]) -> dict:
    """The design on a grid that suits an optimization: the part in its middle, or, for a mirror plane, its lower half up to the plane.

    The outer faces of the part stay at least a quarter of a cell away from the grid planes. A half carries half of each force.
    """
    design = copy.deepcopy(design)
    domain = design["domain"]
    box = np.array(cad_part(design, folder).bounding_box()).reshape(2, 3)
    for axis, (low, high) in enumerate(box.T):
        cell = domain["size"][axis] / domain["elements"][axis]
        if axis in mirrors:
            middle = (low + high) / 2
            # The face of the part is in the middle of a cell, so the cells get a little smaller in this direction.
            inside = math.ceil((middle - low) / cell - 0.5) + 0.5
            cell = (middle - low) / inside
            count = int(inside + 2.5)
            start = middle - count * cell
            place = [middle if other == axis else 0.0 for other in range(3)]
            design["regions"].append({"id": f"mirror_{'xyz'[axis]}", "kind": "fixed", "keep": False,
                                      "value": [0.0 if other == axis else None for other in range(3)],
                                      "selector": {"type": "plane", "point": place, "normal": [float(other == axis) for other in range(3)]}})
        else:
            length = (high - low) / cell
            count = next(n for n in range(math.ceil(length) + 4, math.ceil(length) + 8) if 0.25 <= (n - length) / 2 % 1 <= 0.75)
            start = (low + high - count * cell) / 2
        domain["elements"][axis], domain["size"][axis], domain["origin"][axis] = count, float(count * cell), float(start)
    for region in design["regions"]:
        if region["kind"] == "force":
            region["value"] = [value / 2 ** len(mirrors) for value in region["value"]]
    return design


def whole(half: Surface, design: dict, mirrors: list[int]) -> Surface:
    """The surface of the whole part from that of the piece in the grid of ``design``."""
    vertices, faces = half.vertices, half.faces
    for axis in mirrors:
        plane = design["domain"]["origin"][axis] + design["domain"]["size"][axis]
        on = np.abs(vertices[:, axis] - plane) < 1e-6 * half.element_size
        faces = faces[~on[faces].all(axis=1)]
        other = vertices.copy()
        other[:, axis] = 2 * plane - other[:, axis]
        # The points on the plane belong to both sides.
        number = np.where(on, np.arange(len(vertices)), np.arange(len(vertices)) + len(vertices))
        faces = np.concatenate([faces, number[faces][:, ::-1]])
        vertices = np.concatenate([vertices, other])
    return compact(Surface(vertices, faces, half.element_size))
