"""Reads what the report needs from the result file."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from moris_cad.results.exodus import Mesh, find_steps, read_step
from moris_cad.results.surface import block_surface


@dataclass
class Result:
    """The outside of the part, as triangles in the units of the design, with their stress."""

    corners: np.ndarray  # (triangles, 3, 3)
    drawn: np.ndarray  # (triangles, 3), whether an edge belongs to an element
    stress: np.ndarray  # von Mises, MPa: at the corners (triangles, 3), or without that in the result, the average (triangles,)
    largest_stress: float  # MPa, average of one element, anywhere in the part
    largest_displacement: float  # mm


def read_result(path: str | Path, metres: float) -> Result:
    """Read the last step of ``path``, also from a parallel run. ``metres`` is the length of one unit."""
    mesh = read_step(find_steps(path)[-1])
    # Loads are in newton, so stress is in newton per square unit.
    stress = [values / metres**2 / 1e6 for values in mesh.elemental["VON_MISES"]]
    corners, drawn, values, nodes = _outside(mesh, stress)
    if "VON_MISES_NODAL" in mesh.nodal:
        values = mesh.nodal["VON_MISES_NODAL"][nodes] / metres**2 / 1e6
    moved = np.sqrt(sum(mesh.nodal[name] ** 2 for name in ("UX", "UY", "UZ")))
    return Result(corners, drawn, values, max(float(np.nanmax(entry)) for entry in stress if len(entry)),
                  float(np.nanmax(moved)) * metres * 1e3)


def _outside(mesh: Mesh, values: list[np.ndarray]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    corners, drawn, found, nodes = [], [], [], []
    for index in range(len(mesh.blocks)):
        surface = block_surface(mesh, index)
        if surface is None:
            continue
        starts = np.cumsum(surface.sizes) - surface.sizes
        for size in np.unique(surface.sizes):
            rows = np.flatnonzero(surface.sizes == size)
            loops = surface.nodes[surface.loops[starts[rows, None] + np.arange(size)]]
            for i in range(1, size - 1):  # a fan of triangles
                nodes.append(loops[:, [0, i, i + 1]])
                corners.append(mesh.coords[nodes[-1]])
                drawn.append(np.tile([i == 1, True, i == size - 2], (len(rows), 1)))
                found.append(values[index][surface.elem[rows]])
    return np.concatenate(corners), np.concatenate(drawn), np.concatenate(found), np.concatenate(nodes)
