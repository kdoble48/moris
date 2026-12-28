"""The material that an optimization must leave: around holes, and at loads and supports."""

from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import trimesh
from scipy.spatial import cKDTree

from moris_cad.reconstruct.export import read_obj

from .job import JobError
from .solids import cad_part, cell_edges

# The ring that stays around a round hole is this many hole diameters wide on the outside. It is the usual edge distance of a bolt, 1.5
# diameters from the middle of the hole, and has room for a washer.
RING = 3.0


def hole_regions(design: dict, folder: Path, ring: float) -> list[dict]:
    """Regions of kind ``keep`` around all round holes of the CAD part, one for each size. ``ring`` counts in hole diameters.

    Holes on one axis, such as a counterbore, get the ring of the narrowest one, which is that of the bolt.
    """
    if isinstance(ring, bool) or not isinstance(ring, (int, float)) or (ring != 0 and not ring > 1):
        raise JobError("keep_holes must be above 1, the diameter of the ring in hole diameters, or 0")
    if not ring:
        return []
    found = defaultdict(list)
    for solid in design["solids"]:
        if solid["kind"] != "mesh" or "step" not in solid:
            continue
        faces = json.loads((folder / solid["step"]["faces"]).read_text(encoding="utf-8"))
        owner = np.array(faces["triangle_face"])
        for hole in faces["holes"]:
            radius = min(other["radius"] for other in faces["holes"] if _same_axis(hole, other))
            found[solid["id"], round((ring - 1) * radius, 9)] += np.flatnonzero(np.isin(owner, hole["faces"])).tolist()
    return [{"id": f"holes_{number}", "kind": "keep", "value": width, "solid": solid, "selector": {"type": "face_ids", "ids": sorted(ids)}}
            for number, ((solid, width), ids) in enumerate(sorted(found.items()), 1)]


def _same_axis(one: dict, other: dict) -> bool:
    axis, offset = np.array(one["axis"]), np.subtract(other["center"], one["center"])
    close = 1e-3 * one["radius"]
    return np.linalg.norm(np.cross(axis, other["axis"])) < 1e-3 and np.linalg.norm(offset - (offset @ axis) * axis) < close


def kept_share(design: dict, folder: Path, thickness: float | None = None) -> float:
    """The share of the part that has to stay. ``thickness`` is that at loads and supports, by default two cells as in the case."""
    part = cad_part(design, folder).to_mesh64()
    mesh = trimesh.Trimesh(part.vert_properties[:, :3], part.tri_verts.astype(np.int64), process=False)
    step = min(cell_edges(design)) / 2
    low, high = mesh.bounds
    points = np.stack(np.meshgrid(*(np.arange(a + step / 2, b, step) for a, b in zip(low, high)), indexing="ij"), -1).reshape(-1, 3)
    # Rays that run along flat CAD faces hit or miss them by chance, so move the points a little.
    points = points[mesh.contains(points + 1e-5 * step * np.array([1.0, 0.7, 0.4]))]
    return float(has_to_stay(points, design, folder, thickness).mean())


def has_to_stay(points: np.ndarray, design: dict, folder: Path, thickness: float | None = None) -> np.ndarray:
    """Which of the points are in material that has to stay."""
    cells = cell_edges(design)
    thickness = 2 * max(cells) if thickness is None else thickness
    stays = np.zeros(len(points), bool)
    files = {solid["id"]: solid["file"] for solid in design["solids"]}
    for region in design["regions"]:
        vertices, faces = read_obj(folder / files[region["solid"]])
        corners = vertices[faces[region["selector"]["ids"]]]
        width = region["value"] if region["kind"] == "keep" else thickness
        dense, _ = trimesh.remesh.subdivide_to_size(corners.reshape(-1, 3), np.arange(3 * len(corners)).reshape(-1, 3),
                                                    min(cells) / 4, max_iter=30)
        stays |= np.isfinite(cKDTree(dense).query(points, distance_upper_bound=width, workers=-1)[0])
    return stays
