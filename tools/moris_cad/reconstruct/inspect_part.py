"""Checks on a finished surface: deviation, wall thickness, overhangs, pieces."""

from __future__ import annotations

import numpy as np
import trimesh

from .surface import Surface, face_components

RAYS = 2000  # traced at a time


def as_trimesh(surface: Surface) -> trimesh.Trimesh:
    return trimesh.Trimesh(surface.vertices, surface.faces, process=False)


def sample(surface: Surface, count: int, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Area-weighted random points and the face each lies on."""
    random = np.random.default_rng(seed)
    area = surface.areas()
    face = random.choice(len(area), count, p=area / area.sum())
    r = np.sqrt(random.random(count))
    s = random.random(count)
    weights = np.column_stack([1 - r, r * (1 - s), r * s])
    return np.einsum("ij,ijk->ik", weights, surface.corners[face]), face


def distances(points: np.ndarray, surface: Surface) -> np.ndarray:
    """Distance from each point to the closest point on the surface."""
    mesh = as_trimesh(surface)
    parts = [trimesh.proximity.closest_point(mesh, part)[1] for part in np.array_split(points, len(points) // 5000 + 1)]
    return np.concatenate(parts)


def deviation(before: Surface, after: Surface, samples: int = 15000) -> dict:
    """Two-sided distance, measured at random points and at all or many vertices."""
    result = {}
    worst, place = -1.0, None
    values = []
    for name, source, target in (("input_to_result", before, after), ("result_to_input", after, before)):
        vertices = source.vertices[np.unique(source.faces)]
        if len(vertices) > samples:
            vertices = vertices[np.random.default_rng(1).choice(len(vertices), samples, replace=False)]
        points = np.concatenate([sample(source, samples)[0], vertices])
        found = distances(points, target)
        values.append(found[:samples])
        result[name] = float(found.max())
        if found.max() > worst:
            worst, place = float(found.max()), points[int(found.argmax())]
    values = np.concatenate(values)
    return {
        "max": worst,
        "rms": float(np.sqrt(np.mean(values**2))),
        "at": place.tolist(),
        **result,
        "sampled": True,
    }


def _shoot(mesh: trimesh.Trimesh, start: np.ndarray, direction: np.ndarray, multiple_hits: bool
           ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Points, rays and triangles of all hits. All rays at once need several GB for a part with 10,000 triangles."""
    parts = [mesh.ray.intersects_location(start[first : first + RAYS], direction[first : first + RAYS], multiple_hits=multiple_hits)
             for first in range(0, max(len(start), 1), RAYS)]
    hits, rays, triangles = zip(*parts)
    return (np.concatenate([np.reshape(entry, (-1, 3)) for entry in hits]),
            np.concatenate([entry + i * RAYS for i, entry in enumerate(rays)]).astype(int),
            np.concatenate(triangles).astype(int))


def wall_thickness(surface: Surface, samples: int = 20000) -> dict:
    """Thickness along the inward normal, counting only walls that face each other."""
    points, face = sample(surface, samples)
    centres = surface.corners.mean(axis=1)
    if len(centres) < samples:
        points, face = np.concatenate([points, centres]), np.append(face, np.arange(len(centres)))
    normal = surface.normals()
    mesh = as_trimesh(surface)
    scale = float(np.ptp(surface.vertices, axis=0).max())
    # The ray tracer works in single precision, so center the part and scale it to one.
    middle = surface.vertices.mean(axis=0)
    mesh.vertices = (mesh.vertices - middle) / scale
    skip = 1e-5
    start = (points - middle) / scale - skip * normal[face]
    hits, ray, triangle = _shoot(mesh, start, -normal[face], multiple_hits=False)
    if not len(ray):
        return {"min": None, "samples": 0}
    length = (np.linalg.norm(hits - start[ray], axis=1) + skip) * scale
    facing = np.einsum("ij,ij->i", normal[triangle], normal[face[ray]]) < -0.7
    # A hit right at the start comes from a neighbouring facet, not from a wall.
    good = facing & (length > 1e-4 * scale)
    if not good.any():
        return {"min": None, "samples": 0}
    length, ray = length[good], ray[good]
    thin = int(length.argmin())
    return {
        "min": float(length[thin]),
        "at": points[ray[thin]].tolist(),
        "percentile_1": float(np.percentile(length, 1)),
        "median": float(np.median(length)),
        "samples": len(length),
    }


def self_intersections(surface: Surface) -> int:
    """Count edges that pass through another face. Folds lying flat on a face are not seen."""
    edges = np.unique(np.sort(surface.faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1), axis=0)
    scale = float(np.ptp(surface.vertices, axis=0).max())
    points = (surface.vertices - surface.vertices.mean(axis=0)) / scale
    start, end = points[edges[:, 0]], points[edges[:, 1]]
    length = np.linalg.norm(end - start, axis=1)
    margin = 1e-5
    real = length > 4 * margin
    if not real.any():
        return 0
    start, length, edges = start[real], length[real], edges[real]
    direction = (end[real] - start) / length[:, None]
    mesh = trimesh.Trimesh(points, surface.faces, process=False)
    hits, ray, face = _shoot(mesh, start, direction, multiple_hits=True)
    if not len(ray):
        return 0
    along = np.linalg.norm(hits - start[ray], axis=1)
    touching = (surface.faces[face][:, :, None] == edges[ray][:, None, :]).any(axis=(1, 2))
    steep = np.abs(np.einsum("ij,ij->i", surface.normals()[face], direction[ray])) > 1e-3
    inside = (along > margin) & (along < length[ray] - margin) & steep & ~touching
    return len(np.unique(ray[inside]))


def overhangs(surface: Surface, up: np.ndarray, angle: float = 45.0) -> dict:
    """Area that faces down more steeply than ``angle`` from vertical walls, off the build plate."""
    up = np.asarray(up, dtype=float) / np.linalg.norm(up)
    normal, area = surface.normals(), surface.areas()
    height = surface.vertices @ up
    top = height[surface.faces].max(axis=1)
    on_plate = top < height.min() + 1e-3 * max(np.ptp(height), 1e-300)
    down = (normal @ up < -np.sin(np.radians(angle)) - 1e-6) & ~on_plate
    return {
        "build_direction": up.tolist(),
        "limit_degrees": angle,
        "area": float(area[down].sum()),
        "fraction": float(area[down].sum() / area.sum()),
        "plate_contact_area": float(area[on_plate & (normal @ up < -0.99)].sum()),
    }


def pieces(surface: Surface) -> list[dict]:
    """Connected shells, largest first. A shell with negative volume is an enclosed cavity."""
    label = face_components(surface.faces)
    result = []
    for i in range(label.max() + 1):
        part = Surface(surface.vertices, surface.faces[label == i])
        corners = part.corners.reshape(-1, 3)
        volume = part.volume()
        result.append(
            {
                "label": i,
                "kind": "solid" if volume > 0 else "cavity",
                "volume": abs(volume),
                "triangles": len(part.faces),
                "bounds": [corners.min(axis=0).tolist(), corners.max(axis=0).tolist()],
            }
        )
    return sorted(result, key=lambda p: -p["volume"])
