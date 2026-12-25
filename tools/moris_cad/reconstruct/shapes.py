"""Planes and cylinders: fit, project, and find them on a triangle surface."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .surface import Surface, groups, half_edges


@dataclass
class Plane:
    point: np.ndarray
    normal: np.ndarray

    def signed_distance(self, points):
        return (points - self.point) @ self.normal

    def project(self, points):
        return points - self.signed_distance(points)[:, None] * self.normal

    def direction(self, points):
        return np.broadcast_to(self.normal, points.shape)

    def to_dict(self) -> dict:
        return {"kind": "plane", "point": self.point.tolist(), "normal": self.normal.tolist()}


@dataclass
class Cylinder:
    point: np.ndarray
    axis: np.ndarray
    radius: float

    def _radial(self, points):
        offset = points - self.point
        return offset - (offset @ self.axis)[:, None] * self.axis

    def signed_distance(self, points):
        return np.linalg.norm(self._radial(points), axis=1) - self.radius

    def direction(self, points):
        radial = self._radial(points)
        return radial / np.maximum(np.linalg.norm(radial, axis=1, keepdims=True), 1e-300)

    def project(self, points):
        return points - self.signed_distance(points)[:, None] * self.direction(points)

    def to_dict(self) -> dict:
        return {
            "kind": "cylinder",
            "point": self.point.tolist(),
            "axis": self.axis.tolist(),
            "radius": float(self.radius),
        }


def fit_plane(points: np.ndarray, normals: np.ndarray, weights: np.ndarray) -> Plane:
    point = np.average(points, axis=0, weights=weights)
    _, _, axes = np.linalg.svd((points - point) * np.sqrt(weights)[:, None], full_matrices=False)
    normal = axes[-1]
    return Plane(point, normal if weights @ (normals @ normal) >= 0 else -normal)


def fit_cylinder(points: np.ndarray, normals: np.ndarray, weights: np.ndarray) -> Cylinder | None:
    """Fit a cylinder; the start axis is the direction the normals avoid."""
    scale = np.sqrt(weights / weights.sum())
    _, _, axes = np.linalg.svd(normals * scale[:, None], full_matrices=False)
    centre, (u, v, axis) = np.average(points, axis=0, weights=weights), axes
    x, y = (points - centre) @ u, (points - centre) @ v
    # Algebraic circle fit, then a geometric fit of all five parameters.
    system = np.column_stack([x, y, np.ones_like(x)]) * scale[:, None]
    solution = np.linalg.lstsq(system, (x**2 + y**2) * scale, rcond=None)[0]
    squared = solution[2] + (solution[0] ** 2 + solution[1] ** 2) / 4
    if squared <= 0:
        return None
    radius = float(np.sqrt(squared))

    def unpack(p):
        direction = axis + p[2] * u + p[3] * v
        direction = direction / np.linalg.norm(direction)
        return Cylinder(centre + radius * (p[0] * u + p[1] * v), direction, radius * p[4])

    start = [solution[0] / 2 / radius, solution[1] / 2 / radius, 0, 0, 1]
    result = least_squares(lambda p: unpack(p).signed_distance(points) * scale / radius, start, max_nfev=30)
    shape = unpack(result.x)
    if shape.radius <= 0:
        return None
    if shape.axis[np.argmax(np.abs(shape.axis))] < 0:
        shape.axis = -shape.axis
    middle = np.average((points - shape.point) @ shape.axis, weights=weights)
    shape.point = shape.point + middle * shape.axis
    return shape


def face_neighbours(faces: np.ndarray) -> np.ndarray:
    """Return the pairs of faces that share an edge."""
    _, ids = half_edges(faces)
    order = np.argsort(ids, kind="stable")
    same = np.flatnonzero(np.diff(ids[order]) == 0)
    return np.column_stack([order[same], order[same + 1]]) // 3


@dataclass
class Patch:
    shape: Plane | Cylinder
    faces: np.ndarray
    area: float
    rms: float
    coverage: float = 0.0  # degrees around the axis, cylinders only
    hollow: bool = False  # material outside the cylinder, such as a hole


def _bent(tilt: np.ndarray, place: np.ndarray, weights: np.ndarray, share: float) -> bool:
    """True if the normals turn steadily across the patch, so it only touches the shape locally.

    Noise and grid steps tilt normals at random; real curvature tilts them in
    proportion to the position. ``share`` is how much of the tilt the trend must
    explain; long thin cylinders average out more noise than small planes.
    """
    root = np.sqrt(weights / weights.sum())[:, None]
    basis = np.column_stack([place, np.ones(len(place))])
    slope = np.linalg.lstsq(basis * root, tilt * root, rcond=None)[0]
    trend = basis @ slope
    explained = 1 - (((tilt - trend) * root) ** 2).sum(axis=0) / np.maximum(((tilt * root) ** 2).sum(axis=0), 1e-300)
    return bool(((np.ptp(trend, axis=0) > 0.12) & (explained > share)).any())


def _rms(shape: Plane | Cylinder, points: np.ndarray, weights: np.ndarray) -> float:
    return float(np.sqrt(np.average(shape.signed_distance(points) ** 2, weights=weights)))


def _reposition(shape: Plane | Cylinder, direction: np.ndarray, points: np.ndarray, weights: np.ndarray):
    """Refit the position, and the radius, for a fixed direction."""
    if isinstance(shape, Plane):
        return Plane(np.average(points, axis=0, weights=weights), direction)
    new = Cylinder(shape.point, direction, shape.radius)
    root = np.sqrt(weights)[:, None]
    for _ in range(5):
        system = np.column_stack([new.direction(points), np.ones(len(points))])
        step = np.linalg.lstsq(system * root, new.signed_distance(points) * root[:, 0], rcond=None)[0]
        new = Cylinder(new.point + step[:3] - (step[:3] @ direction) * direction, direction, new.radius + step[3])
    return new


def _align(shape: Plane | Cylinder, points: np.ndarray, weights: np.ndarray, size: float):
    """Make a direction within 1.5 degrees of a coordinate axis exact, if the fit stays as good."""
    old = shape.normal if isinstance(shape, Plane) else shape.axis
    axis = np.zeros(3)
    axis[np.argmax(np.abs(old))] = np.sign(old[np.argmax(np.abs(old))])
    if old @ axis < np.cos(np.radians(1.5)):
        return shape
    new = _reposition(shape, axis, points, weights)
    return new if _rms(new, points, weights) <= 1.1 * _rms(shape, points, weights) + 0.02 * size else shape


def find_shapes(
    surface: Surface,
    tolerance: float,
    min_area: float,
    angle: float = 20.0,
    max_shapes: int = 60,
    skip: np.ndarray | None = None,
    original: np.ndarray | None = None,
) -> list[Patch]:
    """Find flat and round areas on a smoothed surface, largest first.

    A patch is dropped when its normals turn steadily across it. That keeps a
    sphere from being reported as many small planes and bands. A cylinder that
    has a radius under three elements and does not go most of the way round is
    dropped too, because smoothing gives sharp edges and thin rims such a shape.

    ``original`` holds the vertices before smoothing. Smoothing shows which faces
    belong together, but it also shifts them a little, so the final fit uses
    these positions.
    """
    size = surface.element_size
    centre = surface.corners.mean(axis=1)
    normal, area = surface.normals(), surface.areas()
    source = surface if original is None else Surface(original, surface.faces)
    source_centre, source_vector = source.corners.mean(axis=1), source.area_vectors()
    pairs = face_neighbours(surface.faces)
    count = len(centre)
    link = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(count, count))
    link = (link + link.T).tocsr()
    calm = normal * area[:, None]
    for _ in range(3):
        calm = calm + link @ calm
    calm /= np.maximum(np.linalg.norm(calm, axis=1, keepdims=True), 1e-300)
    limit = np.cos(np.radians(angle))
    bend = np.zeros(count)
    for a, b in ((0, 1), (1, 0)):
        np.maximum.at(bend, pairs[:, a], 1 - np.einsum("ij,ij->i", calm[pairs[:, 0]], calm[pairs[:, 1]]))

    free = np.ones(count, dtype=bool) if skip is None else ~skip
    tree = cKDTree(centre)

    def connected(mask: np.ndarray, seed_faces: np.ndarray) -> np.ndarray:
        ids = np.flatnonzero(mask)
        inside = mask[pairs].all(axis=1)
        place = np.full(count, -1)
        place[ids] = np.arange(len(ids))
        p = place[pairs[inside]]
        graph = coo_matrix((np.ones(len(p)), (p[:, 0], p[:, 1])), shape=(len(ids), len(ids)))
        label = connected_components(graph, directed=False)[1]
        seeds = place[seed_faces]
        seeds = seeds[seeds >= 0]
        if not len(seeds):
            return np.empty(0, dtype=int)
        return ids[label == np.bincount(label[seeds]).argmax()]

    def grow(seed: int, kind: str, whole: np.ndarray | None = None) -> Patch | None:
        """Grow a patch from around a seed face, or from a ``whole`` leftover area."""
        near = (
            whole
            if whole is not None
            else np.array(tree.query_ball_point(centre[seed], (2.0 if kind == "plane" else 3.5) * size))
        )
        near = near[free[near]]
        if kind == "plane":
            near = near[calm[near] @ calm[seed] > limit]
        faces = near
        fit = fit_plane if kind == "plane" else fit_cylinder
        reach = tolerance if whole is None else 2 * tolerance  # steps are coarse around a small hole
        sign = 1.0
        for _ in range(12):
            if len(faces) < 6:
                return None
            some = faces[:: len(faces) // 500 + 1]  # plenty for growing; the final fit uses all
            shape = fit(centre[some], calm[some], area[some])
            if shape is None or (kind == "cylinder" and not 1.0 * size < shape.radius < 60 * size):
                return None
            facing = np.einsum("ij,ij->i", calm, shape.direction(centre))
            if kind == "cylinder":
                sign = 1.0 if np.average(facing[faces], weights=area[faces]) > 0 else -1.0
            mask = free & (sign * facing > limit) & (np.abs(shape.signed_distance(centre)) < reach)
            grown = connected(mask, faces)
            if len(grown) == len(faces) and np.array_equal(grown, faces):
                break
            faces = grown
        if len(faces) < 6 or area[faces].sum() < min_area:
            return None
        weights, points = area[faces], centre[faces]
        shape = fit(points, calm[faces], weights)
        if shape is None:
            return None
        patch = Patch(shape, faces, float(weights.sum()), 0.0)
        # Judge curvature away from the rim, which smoothing has rounded.
        inside = np.zeros(count, dtype=bool)
        inside[faces] = True
        rim = pairs[inside[pairs[:, 0]] != inside[pairs[:, 1]]].ravel()
        core = np.arange(len(faces))
        if len(rim):
            core = np.flatnonzero(cKDTree(centre[rim]).query(points)[0] > size)
        if len(core) < 6:
            return None
        if kind == "plane":
            side = np.linalg.svd(shape.normal[None])[2][1:]
            tilt, place = calm[faces][core] @ side.T, (points[core] - shape.point) @ side.T
        else:
            along = (points - shape.point) @ shape.axis
            radial = shape.direction(points)
            turn = np.arctan2(radial @ np.cross(shape.axis, radial[0]), radial @ radial[0])
            bins = np.unique(((turn + np.pi) / (2 * np.pi) * 36).astype(int) % 36)
            patch.coverage, patch.hollow = 10.0 * len(bins), sign < 0
            if patch.coverage < 90 or np.ptp(along) < 1.5 * size:
                return None
            if patch.coverage < 270 and shape.radius < 3 * size:
                return None
            tilt, place = (sign * calm[faces][core] @ shape.axis)[:, None], along[core][:, None]
        if _bent(tilt, place, weights[core], 0.4 if kind == "plane" else 0.2):
            return None
        # Fit the real positions. The sides of steps and pits point elsewhere and do not count.
        core = faces[core]
        points = source_centre[core]
        weights = np.maximum(sign * np.einsum("ij,ij->i", source_vector[core], shape.direction(points)), 0)
        if np.count_nonzero(weights) < 6:
            return None
        exact = fit(points, calm[core], weights)
        if exact is None or _rms(exact, points, weights) > 0.05 * size:
            # Stepped input: single steps would tilt the shape, so keep the smoothed direction.
            old = shape.normal if kind == "plane" else shape.axis
            exact = _reposition(shape, old, points, weights)
        if np.abs(exact.signed_distance(shape.project(centre[faces]))).max() > size:
            return None
        patch.shape = _align(exact, points, weights, size)
        patch.rms = _rms(patch.shape, points, weights)
        return patch

    def candidates(kind: str) -> list[tuple[int, str, Patch]]:
        found, tried = [], ~free
        if kind == "cylinder":
            # A hole between flat faces is often exactly what the planes left over.
            link = pairs[free[pairs].all(axis=1)]
            part = groups(count, link[:, 0], link[:, 1])
            extent = np.bincount(part, weights=area * free)
            for i in np.flatnonzero((extent >= min_area) & (extent < 0.5 * area.sum())):
                faces = np.flatnonzero((part == i) & free)
                patch = grow(int(faces[0]), kind, faces)
                if patch is not None:
                    found.append((int(patch.faces[0]), kind, patch))
                    tried[patch.faces] = True
        score = bend if kind == "plane" else np.abs(bend - np.median(bend[free]))
        for seed in np.argsort(score, kind="stable"):
            if tried[seed]:
                continue
            patch = grow(int(seed), kind)
            tried[tree.query_ball_point(centre[seed], (2.5 if kind == "plane" else 3.5) * size)] = True
            if patch is not None:
                found.append((int(seed), kind, patch))
                tried[patch.faces] = True
        return found

    # Taking the largest patch first lets a hole win over the flat strips along it.
    patches: list[Patch] = []
    for least in (5 * min_area, min_area):
        # Small shapes wait for the second round, when their large neighbours are gone. That
        # way the flat strips of a stepped hole do not claim it before the cylinder is tried.
        pool = (candidates("plane") + candidates("cylinder")) if free.any() else []
        pool = [entry for entry in pool if entry[2].area >= least]
        while pool and len(patches) < max_shapes:
            best = max(range(len(pool)), key=lambda i: pool[i][2].area)
            seed, kind, patch = pool.pop(best)
            if not free[patch.faces].all():
                if free[seed] and (again := grow(seed, kind)) is not None:
                    pool.append((seed, kind, again))
                continue
            patches.append(patch)
            free[patch.faces] = False
    return patches
