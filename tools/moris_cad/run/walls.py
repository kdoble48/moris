"""How thick the walls of a solid are, and whether an optimization can hold them."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import trimesh

from .keep import has_to_stay
from .solids import cad_part, cell_edges

# Points on the surface where the thickness of the wall is measured.
_SAMPLES = 20000
# The template smooths the design over this many cells, its option ``filter_radius``. A wall thinner than _GONE of that is not in the
# first design any more, because the smoothing averages it with the emptiness beside it. At _SAFE it stays, a little thinner.
_FILTER, _GONE, _SAFE = 5.0, 0.7, 0.8
# A part is refused if more than _REFUSED of its free surface has such walls. More than _WARNED gives a warning.
_REFUSED, _WARNED = 0.1, 0.01


def wall_thickness(mesh: trimesh.Trimesh) -> tuple[np.ndarray, np.ndarray]:
    """Points all over the surface, and the thickness of the wall behind each. It is infinite where the other side is not an opposite
    face, such as beside a sharp edge."""
    points, faces = trimesh.sample.sample_surface(mesh, _SAMPLES, seed=1)
    normals = mesh.face_normals[faces]
    ends, rays, hit = mesh.ray.intersects_location(points - 1e-5 * mesh.scale * normals, -normals, multiple_hits=False)
    opposite = np.einsum("ij,ij->i", mesh.face_normals[hit], normals[rays]) < -0.7
    thickness = np.full(len(points), np.inf)
    thickness[rays[opposite]] = np.linalg.norm(ends - points[rays], axis=1)[opposite]
    return points, thickness


def too_thin(design: dict, folder: Path, pad: float | None, radius: float | None) -> tuple[bool, str]:
    """Whether the walls of the part are too thin to optimize it, and a text about them, empty if there are none.

    Walls that have to stay anyway do not count. ``pad`` is the thickness that stays at loads and supports, ``radius`` that of the
    smoothing in cells.
    """
    part, cell = cad_part(design, folder).to_mesh64(), min(cell_edges(design))
    mesh = trimesh.Trimesh(part.vert_properties[:, :3], part.tri_verts.astype(np.int64), process=False)
    points, thickness = wall_thickness(mesh)
    free = ~has_to_stay(points, design, folder, pad)
    radius = _FILTER if radius is None else radius
    thin = free & (thickness < _GONE * radius * cell)
    share = thin.sum() / max(free.sum(), 1)
    if share <= _WARNED:
        return False, ""
    # Not the very thinnest place, which may be a mere corner.
    place = np.flatnonzero(thin)[np.argsort(thickness[thin])[thin.sum() // 20]]
    wall, units = thickness[place], design["units"]
    # The cell size it needs, rounded down to two digits.
    needed = wall / (_SAFE * radius)
    digit = 10.0 ** (np.floor(np.log10(needed)) - 1)
    where = ", ".join(f"{x:.3g}" for x in points[place])
    return bool(share > _REFUSED), (
        f"{share:.0%} of the free surface has walls that are too thin to optimize, such as one of {wall:.3g} {units} at ({where}), which is "
        f"{wall / cell:.2g} cells of {cell:.3g} {units}. The design is smoothed over {radius:g} cells, so walls of less than "
        f"{_SAFE * radius:g} cells fade away. This wall needs a cell_size of {np.floor(needed / digit + 1e-9) * digit:.2g} {units}")
