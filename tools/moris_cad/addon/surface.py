"""The outside of the part in a Moris result, as arrays that the add-on turns into one Blender mesh."""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from moris_cad.results.exodus import Mesh, Step, find_steps, read_step
from moris_cad.results.surface import block_surface

DISPLACEMENT, STRESS = ("UX", "UY", "UZ"), "VON_MISES"


@dataclass
class PartSurface:
    """``arrays`` has the points, the polygons and the fields. The largest values are of the whole part."""

    arrays: dict[str, np.ndarray]
    largest_stress: float  # MPa
    largest_displacement: float  # mm


def part_surface(result: str | Path | Step, domain: Mapping) -> PartSurface:
    """Read one step, or the last step of an Exodus file. The design is in mm and N, so the stress is in MPa.

    The designs of an optimization have no stress. It is 0 then.
    """
    mesh = read_step(result if isinstance(result, Step) else find_steps(result)[-1])
    elemental = mesh.elemental.get(STRESS) or [np.zeros(len(block.conn)) for block in mesh.blocks]
    points, loops, sizes, stress = [], [], [], []
    offset = 0
    for index in range(len(mesh.blocks)):
        surface = block_surface(mesh, index)
        if surface is None:
            continue
        points.append(surface.nodes)
        loops.append(surface.loops + offset)
        sizes.append(surface.sizes)
        stress.append(elemental[index][surface.elem])
        offset += len(surface.nodes)
    nodes, loops, sizes, stress = map(np.concatenate, (points, loops, sizes, stress))
    loops, sizes, stress = _drop_inner(mesh, nodes, loops, sizes, stress, domain)

    # Blocks have their own copies of the nodes between them. Moris also doubles nodes at the same place.
    coords = mesh.coords[nodes]
    cell = domain["size"][0] / domain["elements"][0]
    _, first, same = np.unique(np.round(coords / (1e-5 * cell)).astype(np.int64), axis=0, return_index=True, return_inverse=True)
    loops, sizes, stress = _without_slivers(same.ravel()[loops], sizes, stress)
    used, loops = np.unique(loops, return_inverse=True)
    keep = nodes[first[used]]
    moved = np.nan_to_num(np.column_stack([mesh.nodal[name][keep] for name in DISPLACEMENT]))
    everywhere = np.sqrt(sum(np.nan_to_num(mesh.nodal[name]) ** 2 for name in DISPLACEMENT))
    arrays = {
        "points": mesh.coords[keep].astype(np.float32), "loops": loops.astype(np.int32), "sizes": sizes.astype(np.int32),
        "displacement": moved.astype(np.float32), "stress": np.nan_to_num(stress).astype(np.float32),
    }
    largest = max(float(np.nanmax(values)) for values in elemental if len(values))
    return PartSurface(arrays, largest, float(everywhere.max()))


def mirrored(arrays: Mapping[str, np.ndarray], axis: int, plane: float) -> dict[str, np.ndarray]:
    """The surface of the whole part from that of its half below ``plane``, without the cut faces on the plane."""
    points, loops, sizes = arrays["points"], arrays["loops"], arrays["sizes"]
    on = np.abs(points[:, axis] - plane) < 1e-5 * np.ptp(points, axis=0).max()
    starts = np.cumsum(sizes) - sizes
    keep = ~np.logical_and.reduceat(on[loops], starts)
    loops, sizes = loops[np.repeat(keep, sizes)], sizes[keep]
    other, moved = points.copy(), arrays["displacement"].copy()
    other[:, axis] = 2 * plane - other[:, axis]
    moved[:, axis] *= -1
    number = np.where(on, np.arange(len(points)), np.arange(len(points)) + len(points)).astype(np.int32)
    # Every polygon backwards, so that its normal points outwards again.
    starts = np.cumsum(sizes) - sizes
    turn = np.repeat(2 * starts + sizes - 1, sizes) - np.arange(len(loops))
    loops = np.concatenate([loops, number[loops][turn]])
    used, loops = np.unique(loops, return_inverse=True)
    return {"points": np.concatenate([points, other])[used], "loops": loops.astype(np.int32), "sizes": np.concatenate([sizes, sizes]),
            "displacement": np.concatenate([arrays["displacement"], moved])[used], "stress": np.tile(arrays["stress"][keep], 2)}


def _without_slivers(loops, sizes, stress):
    """Cuts close to a node leave faces without an area. Some of their corners are one point now, which Blender cannot take."""
    starts = np.cumsum(sizes) - sizes
    following = np.arange(1, len(loops) + 1)
    following[starts + sizes - 1] = starts
    keep = loops != loops[following]
    left = np.add.reduceat(keep.astype(np.int64), starts)
    whole = left > 2
    return loops[keep & np.repeat(whole, sizes)], left[whole], stress[whole]


def _drop_inner(mesh: Mesh, nodes, loops, sizes, stress, domain: Mapping):
    """Leave out faces inside the part, where a block of whole cells meets a block of cut cells.

    The two sides of such a face are divided differently, so they are matched by the face of the grid cell that they lie
    on. If both a whole cell and a cut cell have faces on it, all of them are inside.
    """
    starts = np.cumsum(sizes) - sizes
    polygon = np.repeat(np.arange(len(sizes)), sizes)
    cell = np.array(domain["size"]) / np.array(domain["elements"])
    place = (mesh.coords[nodes][loops] - np.array(domain["origin"])) / cell  # corners, in cells
    low, high = np.minimum.reduceat(place, starts), np.maximum.reduceat(place, starts)
    middle = np.add.reduceat(place, starts) / sizes[:, None]
    flat = (high - low < 1e-4) & (np.abs(middle - np.round(middle)) < 1e-4)
    on_grid = np.flatnonzero(flat.any(axis=1))
    if not len(on_grid):
        return loops, sizes, stress
    axis = flat[on_grid].argmax(axis=1)
    key = np.floor(middle[on_grid]).astype(np.int64)
    rows = np.arange(len(on_grid))
    key[rows, axis] = np.round(middle[on_grid][rows, axis]).astype(np.int64)
    _, group = np.unique(np.column_stack([axis, key]), axis=0, return_inverse=True)
    group = group.ravel()
    # Two sides of one face have opposite normals.
    corners = mesh.coords[nodes][loops]
    first = corners[starts[on_grid]]
    normal = np.cross(corners[starts[on_grid] + 1] - first, corners[starts[on_grid] + 2] - first)[rows, axis]
    count = group.max() + 1
    both = (np.bincount(group, normal > 0, count) > 0) & (np.bincount(group, normal < 0, count) > 0)
    keep = np.ones(len(sizes), bool)
    keep[on_grid[both[group]]] = False
    return loops[keep[polygon]], sizes[keep], stress[keep]
