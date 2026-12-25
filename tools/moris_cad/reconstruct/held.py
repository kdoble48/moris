"""Load and support faces that must survive the clean-up."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .exodus import ReconstructError
from .export import read_obj
from .inspect_part import as_trimesh
from .shapes import Cylinder, Plane, fit_cylinder, fit_plane
from .surface import Surface


@dataclass
class Held:
    """A marked patch. A shape of None means its vertices are pinned instead."""

    id: str
    faces: np.ndarray
    shape: Plane | Cylinder | None
    source: dict


def _resolve(value, parameters: dict):
    if isinstance(value, dict) and "$param" in value:
        return parameters[value["$param"]]["value"]
    if isinstance(value, list):
        return [_resolve(v, parameters) for v in value]
    return value


def _fit(points: np.ndarray, normals: np.ndarray, areas: np.ndarray, tolerance: float):
    """Plane or cylinder through a patch, or None if it is neither."""
    real = areas > 0
    if not real.any():
        return None
    shape = fit_plane(points[real], normals[real], areas[real])
    if np.abs(shape.signed_distance(points)).max() <= tolerance:
        return shape
    if np.count_nonzero(real) >= 6:
        shape = fit_cylinder(points[real], normals[real], areas[real])
        if shape is not None and np.abs(shape.signed_distance(points)).max() <= tolerance:
            return shape
    return None


def from_design(surface: Surface, design: dict, folder: Path, reach: float) -> tuple[list[Held], list[str]]:
    """Find the result faces for each region of a design file.

    The result follows the background grid, so faces within ``reach`` of the
    marked area count. Returns the patches and warnings for regions not found.
    """
    held, warnings = [], []
    centre, normal = surface.corners.mean(axis=1), surface.normals()
    parameters = design.get("parameters", {})
    for region in design.get("regions", []):
        selector = {k: _resolve(v, parameters) for k, v in region.get("selector", {}).items()}
        kind = selector.get("type")
        shape = None
        if kind == "plane":
            direction = np.array(selector["normal"], dtype=float)
            shape = Plane(np.array(selector["point"], dtype=float), direction / np.linalg.norm(direction))
            near = np.abs(shape.signed_distance(surface.vertices)) <= max(reach, selector.get("tol", 0.0))
            mask = near[surface.faces].all(axis=1) & (normal @ shape.normal > 0.9)
        elif kind == "box" and "min" in selector and "max" in selector:
            mask = ((centre >= np.array(selector["min"])) & (centre <= np.array(selector["max"]))).all(axis=1)
        elif kind == "sphere":
            mask = np.linalg.norm(centre - np.array(selector["center"]), axis=1) <= selector["radius"]
        elif kind == "face_ids":
            solid = next((s for s in design.get("solids", []) if s.get("id") == region.get("solid")), None)
            if solid is None or "file" not in solid:
                raise ReconstructError(f"region '{region.get('id')}' needs a mesh solid with a file")
            points, faces = read_obj(folder / solid["file"])
            ids = np.array(selector["ids"], dtype=int)
            if len(ids) and not 0 <= ids.min() <= ids.max() < len(faces):
                raise ReconstructError(f"region '{region.get('id')}' names faces that {solid['file']} does not have")
            marked = Surface(points, faces[ids])
            _, distance, triangle = as_trimesh(marked).nearest.on_surface(centre)
            # Stair steps of a slanted face are up to 55 degrees off.
            facing = np.einsum("ij,ij->i", normal, marked.normals()[triangle])
            mask = (distance <= reach) & (facing > 0.5)
            extent = np.ptp(marked.corners.reshape(-1, 3), axis=0).max()
            shape = _fit(
                marked.corners.reshape(-1, 3),
                np.repeat(marked.normals(), 3, axis=0),
                np.repeat(marked.areas(), 3),
                0.01 * extent,
            )
        else:
            warnings.append(f"region '{region.get('id')}': selector '{kind}' is not supported, so it is not held")
            continue
        found = np.flatnonzero(mask)
        if not len(found):
            warnings.append(f"region '{region.get('id')}' has no faces left in the result")
            continue
        if kind in ("box", "sphere"):
            shape = _fit(centre[found], normal[found], surface.areas()[found], 0.05 * surface.element_size)
        held.append(Held(region["id"], found, shape, region))
    return held, warnings


def from_side_sets(surface: Surface, names: list[str]) -> tuple[list[Held], list[str]]:
    """Hold side sets of the result file, such as those that carry a load."""
    held, warnings = [], []
    for name in names:
        found = surface.side_sets.get(name)
        if found is None:
            warnings.append(f"side set '{name}' is not on the boundary of the selected blocks")
            continue
        points = surface.corners[found].reshape(-1, 3)
        shape = _fit(
            points,
            np.repeat(surface.normals()[found], 3, axis=0),
            np.repeat(surface.areas()[found], 3),
            0.05 * surface.element_size,
        )
        held.append(Held(name, found, shape, {"id": name, "kind": "side_set"}))
    return held, warnings
