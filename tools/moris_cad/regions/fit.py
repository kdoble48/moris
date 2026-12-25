"""Fit a plane, cylinder or sphere to a painted patch.

The fit says what the patch *is* (reported to the user and stored with the
plan), and it bounds how thick a helper volume may be: an offset of a curved
patch folds over itself once the offset exceeds the radius of curvature.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .geometry import tri_normals_areas


def _patch_samples(v: np.ndarray, f: np.ndarray, ids: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    tri = f[ids]
    n, a = tri_normals_areas(v, tri)
    return v[np.unique(tri)], n, a


def fit_plane(v: np.ndarray, f: np.ndarray, ids: np.ndarray) -> dict[str, Any]:
    pts, n, a = _patch_samples(v, f, ids)
    normal = (n * a[:, None]).sum(axis=0)
    normal /= np.linalg.norm(normal) or 1.0
    point = pts.mean(axis=0)
    return {"type": "plane", "point": point.tolist(), "normal": normal.tolist(),
            "max_error": float(np.abs((pts - point) @ normal).max())}


def fit_sphere(v: np.ndarray, f: np.ndarray, ids: np.ndarray) -> dict[str, Any]:
    pts, n, a = _patch_samples(v, f, ids)
    # |p - c|^2 = r^2  ->  2 p.c + (r^2 - c.c) = p.p, linear in (c, k)
    lhs = np.hstack([2 * pts, np.ones((len(pts), 1))])
    sol, *_ = np.linalg.lstsq(lhs, (pts**2).sum(axis=1), rcond=None)
    c = sol[:3]
    r = float(np.sqrt(max(sol[3] + c @ c, 0.0)))
    cen = v[f[ids]].mean(axis=1)
    convex = float(np.sign(((cen - c) * n).sum(axis=1) @ a)) >= 0
    return {"type": "sphere", "center": c.tolist(), "radius": r, "convex": bool(convex),
            "max_error": float(np.abs(np.linalg.norm(pts - c, axis=1) - r).max())}


def fit_cylinder(v: np.ndarray, f: np.ndarray, ids: np.ndarray) -> dict[str, Any]:
    pts, n, a = _patch_samples(v, f, ids)
    # the axis is the direction all face normals are perpendicular to
    _, s, vt = np.linalg.svd(n * np.sqrt(a)[:, None], full_matrices=False)
    axis = vt[-1]
    u = vt[0]
    w = np.cross(axis, u)
    xy = np.stack([pts @ u, pts @ w], axis=1)
    lhs = np.hstack([2 * xy, np.ones((len(xy), 1))])
    sol, *_ = np.linalg.lstsq(lhs, (xy**2).sum(axis=1), rcond=None)
    c2 = sol[:2]
    r = float(np.sqrt(max(sol[2] + c2 @ c2, 0.0)))
    h = pts @ axis
    center = c2[0] * u + c2[1] * w + 0.5 * (h.min() + h.max()) * axis
    cen = v[f[ids]].mean(axis=1)
    radial = cen - center
    radial -= np.outer(radial @ axis, axis)
    convex = float(((radial * n).sum(axis=1)) @ a) >= 0
    return {"type": "cylinder", "center": center.tolist(), "axis": axis.tolist(), "radius": r,
            "height": float(h.max() - h.min()), "convex": bool(convex),
            "normal_spread": float(s[-1] / (s[0] or 1.0)),
            "max_error": float(np.abs(np.linalg.norm(xy - c2, axis=1) - r).max())}


def classify_patch(v: np.ndarray, f: np.ndarray, ids: np.ndarray, rel_tol: float = 0.02) -> dict[str, Any]:
    """Best simple surface for the patch: plane, cylinder, sphere or freeform.

    ``rel_tol`` is the allowed error relative to the patch size. A tessellated
    cylinder has vertices on the true surface, so its error is near zero even
    for a coarse mesh.
    """
    ids = np.asarray(ids, dtype=np.int64)
    pts = v[np.unique(f[ids])]
    size = float(np.linalg.norm(np.ptp(pts, axis=0))) or 1.0
    tol = rel_tol * size
    plane = fit_plane(v, f, ids)
    if plane["max_error"] <= 1e-6 * size:
        return plane
    best: dict[str, Any] = {"type": "freeform", "max_error": plane["max_error"]}
    if len(pts) >= 6:
        cyl = fit_cylinder(v, f, ids)
        if cyl["max_error"] <= tol and cyl["normal_spread"] <= 0.05 and cyl["radius"] < 50 * size:
            return cyl
        sph = fit_sphere(v, f, ids)
        if sph["max_error"] <= tol and sph["radius"] < 50 * size:
            return sph
    if plane["max_error"] <= tol:
        return plane
    return best


def curvature_radius(fit: dict[str, Any]) -> float:
    """Radius of curvature of a fit; infinite for planes and freeform patches."""
    return float(fit["radius"]) if fit.get("type") in ("cylinder", "sphere") else float("inf")
