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


def _three(values, fill: float = 0.0) -> np.ndarray:
    """A point or direction of a 2D design gets a third coordinate."""
    return np.array([*values, *[fill] * (3 - len(values))], dtype=float)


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
        selector = _resolve_all(region.get("selector", {}), parameters)
        kind = selector.get("type")
        shape = None
        if kind == "plane":
            direction = _three(selector["normal"])
            shape = Plane(_three(selector["point"]), direction / np.linalg.norm(direction))
            near = np.abs(shape.signed_distance(surface.vertices)) <= max(reach, selector.get("tol", 0.0))
            mask = near[surface.faces].all(axis=1) & (normal @ shape.normal > 0.9)
        elif kind == "box" and "min" in selector and "max" in selector:
            low, high = (_three(selector[k], fill) for k, fill in (("min", -np.inf), ("max", np.inf)))
            thin = np.flatnonzero(high - low <= 1e-6 * surface.element_size)
            # A box without depth marks a flat face; the result may lie a little beside it.
            low[thin], high[thin] = low[thin] - reach, high[thin] + reach
            mask = ((centre >= low) & (centre <= high)).all(axis=1)
            if len(thin) == 1:
                axis = int(thin[0])
                mask &= np.abs(normal[:, axis]) > 0.9
                if mask.any():
                    point, direction = np.zeros(3), np.zeros(3)
                    point[axis] = (low[axis] + high[axis]) / 2
                    direction[axis] = np.sign(normal[mask, axis].sum()) or 1.0
                    shape = Plane(point, direction)
        elif kind == "sphere":
            mask = np.linalg.norm(centre - _three(selector["center"]), axis=1) <= selector["radius"]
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
        if kind in ("box", "sphere") and shape is None:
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


def from_domain(surface: Surface, design: dict, taken: list[Held]) -> list[Held]:
    """Outer faces where the material ends at the box that the optimizer worked in. They are flat by design."""
    domain = _resolve_all(design.get("domain", {}), design.get("parameters", {}))
    if len(domain.get("origin", ())) != 3 or len(domain.get("size", ())) != 3:
        return []
    low = np.array(domain["origin"], dtype=float)
    high = low + np.array(domain["size"], dtype=float)
    free = np.ones(len(surface.faces), dtype=bool)
    for patch in taken:
        free[patch.faces] = False
    held, normal = [], surface.normals()
    for axis, letter in enumerate("xyz"):
        for name, level, sign in (("min", low[axis], -1.0), ("max", high[axis], 1.0)):
            on = np.abs(surface.corners[..., axis] - level).max(axis=1) < 1e-4 * surface.element_size
            found = np.flatnonzero(free & on & (sign * normal[:, axis] > 0.9))
            if surface.areas()[found].sum() < 4 * surface.element_size**2:
                continue
            point, direction = np.zeros(3), np.zeros(3)
            point[axis], direction[axis] = level, sign
            held.append(
                Held(f"domain_{letter}_{name}", found, Plane(point, direction), {"id": name, "kind": "side_set"})
            )
    return held


def _resolve_all(values: dict, parameters: dict) -> dict:
    return {key: _resolve(value, parameters) for key, value in values.items()}
