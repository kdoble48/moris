"""Volume, area, mass, inertia, and fitted radii of triangle sets."""

import numpy as np

from .design import DesignError


def normals_and_areas(triangles):
    """Unit normals and areas. A triangle without area gets a zero normal."""
    cross = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
    length = np.linalg.norm(cross, axis=1)
    normals = np.divide(cross, length[:, None], out=np.zeros_like(cross), where=length[:, None] > 0)
    return normals, 0.5 * length


def volume_properties(triangles):
    """Volume, centroid, and inertia tensor about the centroid for density 1."""
    reference = 0.5 * (triangles.min(axis=(0, 1)) + triangles.max(axis=(0, 1)))
    corners = triangles - reference  # small numbers keep the sums accurate far from the origin
    volumes = np.einsum("ni,ni->n", corners[:, 0], np.cross(corners[:, 1], corners[:, 2])) / 6.0
    volume = volumes.sum()
    if volume <= 0.0:
        raise DesignError("the shape is empty")
    sums = corners.sum(axis=1)
    centroid = (volumes[:, None] * sums).sum(axis=0) / (4.0 * volume)
    second = np.einsum("n,nki,nkj->ij", volumes, corners, corners) + np.einsum("n,ni,nj->ij", volumes, sums, sums)
    second = second / 20.0 - volume * np.outer(centroid, centroid)
    inertia = np.trace(second) * np.eye(3) - second
    return float(volume), centroid + reference, inertia


def combine(bodies):
    """Total mass, center of mass and inertia of (mass, centroid, inertia) entries."""
    mass = sum(m for m, _, _ in bodies)
    center = sum(m * c for m, c, _ in bodies) / mass
    inertia = np.zeros((3, 3))
    for m, c, tensor in bodies:
        d = c - center
        inertia += tensor + m * (d @ d * np.eye(3) - np.outer(d, d))
    return float(mass), center, inertia


def fit_round(triangles, max_residual=0.01):
    """Fit a cylinder or a sphere to a patch and return the better one."""
    normals, areas = normals_and_areas(triangles)
    points = np.unique(triangles.reshape(-1, 3), axis=0)
    origin = points.mean(axis=0)
    size = np.ptp(points, axis=0).max()
    local = (points - origin) / size

    # the normals of a flat patch have one direction, of a cylinder two, and of a sphere three
    values, vectors = np.linalg.eigh(np.einsum("n,ni,nj->ij", areas, normals, normals) / areas.sum())
    if values[1] < 1e-6:
        raise DesignError("the selected faces are flat, so they have no radius")

    def fit(p):
        # |p|^2 = 2 c.p + (r^2 - |c|^2) is linear in the center c
        system = np.column_stack([2 * p, np.ones(len(p))])
        solution, _, rank, _ = np.linalg.lstsq(system, (p**2).sum(axis=1), rcond=None)
        if rank < system.shape[1]:
            return None
        center = solution[:-1]
        radius = np.sqrt(max(solution[-1] + center @ center, 0.0))
        if radius == 0.0:
            return None
        return np.abs(np.linalg.norm(p - center, axis=1) - radius).max() / radius, center, radius

    fits = []
    axis, across = vectors[:, 0], vectors[:, 1:]
    if values[0] < 1e-6 and (found := fit(local @ across)):
        fits.append((found[0], "cylinder", across @ found[1], found[2]))
    if found := fit(local):
        fits.append((found[0], "sphere", found[1], found[2]))
    if not fits or min(f[0] for f in fits) > max_residual:
        raise DesignError("the selected faces are neither a cylinder nor a sphere")

    residual, kind, center, radius = min(fits, key=lambda f: f[0])
    center = origin + size * center
    outward = triangles.mean(axis=1) - center
    if kind == "cylinder":
        outward -= np.outer(outward @ axis, axis)
    result = {
        "kind": kind,
        "radius": float(size * radius),
        "center": center.tolist(),
        "hole": bool((areas * np.einsum("ni,ni->n", outward, normals)).sum() < 0.0),
        "relative_residual": float(residual),
    }
    if kind == "cylinder":
        axis = axis * (1.0 if axis[np.argmax(np.abs(axis))] > 0 else -1.0)
        result["axis"] = axis.tolist()
    return result
