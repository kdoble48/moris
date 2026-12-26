"""Region selectors from ``design.json``: which triangles of a solid they pick.

``selector.type`` is ``plane``, ``box``, ``sphere`` or ``face_ids`` (zero-based
triangle indices in the solid's file). ``face_ids`` are exact but do not
survive a re-export with a different triangulation, so ``fit_selector`` turns
them into a geometric selector whenever that selects the very same triangles.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .geometry import tri_normals_areas

#: region kinds this area understands, with the physics each one stands for
REGION_KINDS: dict[str, dict[str, str]] = {
    "fixed": {"physics": "structure", "bc": "dirichlet", "meaning": "zero displacement"},
    "displacement": {"physics": "structure", "bc": "dirichlet", "meaning": "prescribed displacement"},
    "force": {"physics": "structure", "bc": "neumann", "meaning": "total force on the whole region, vector"},
    "traction": {"physics": "structure", "bc": "neumann", "meaning": "force per area, vector"},
    "pressure": {"physics": "structure", "bc": "neumann", "meaning": "force per area along the inward normal"},
    "temperature": {"physics": "thermal", "bc": "dirichlet", "meaning": "prescribed temperature"},
    "heat_flux": {"physics": "thermal", "bc": "neumann", "meaning": "heat per area into the body"},
    "contact": {"physics": "structure", "bc": "contact", "meaning": "contact surface, paired with another region"},
}


def _vec(selector: dict[str, Any], key: str) -> np.ndarray:
    return np.asarray(selector[key], dtype=np.float64)


def select_faces(v: np.ndarray, f: np.ndarray, selector: dict[str, Any]) -> np.ndarray:
    """Sorted zero-based triangle indices of mesh ``(v, f)`` picked by ``selector``.

    * ``plane``: all three vertices within ``tol`` of the plane, and the face
      normal within 60 degrees of ``normal`` (so the back of a thin plate is
      not picked up).
    * ``box``: all three vertices inside (``center`` + ``size``, or ``min`` + ``max``).
    * ``sphere``: all three vertices inside (``center``, ``radius``).
    * ``face_ids``: the listed ``ids``.
    """
    kind = selector.get("type")
    tol = float(selector.get("tol", 1e-9))
    if kind == "face_ids":
        ids = np.unique(np.asarray(selector.get("ids", []), dtype=np.int64))
        if len(ids) and (ids[0] < 0 or ids[-1] >= len(f)):
            raise ValueError(f"face_ids selector: index out of range 0..{len(f) - 1}")
        return ids
    if kind == "plane":
        n = _vec(selector, "normal")
        n = n / np.linalg.norm(n)
        d = (v - _vec(selector, "point")) @ n
        on = np.abs(d)[f] <= tol
        fn, _ = tri_normals_areas(v, f)
        return np.flatnonzero(on.all(axis=1) & (fn @ n > 0.5))
    if kind == "box":
        if "min" in selector:
            lo, hi = _vec(selector, "min"), _vec(selector, "max")
        else:
            c, s = _vec(selector, "center"), _vec(selector, "size")
            lo, hi = c - s / 2, c + s / 2
        ok = ((v >= lo - tol) & (v <= hi + tol)).all(axis=1)
        return np.flatnonzero(ok[f].all(axis=1))
    if kind == "sphere":
        ok = np.linalg.norm(v - _vec(selector, "center"), axis=1) <= float(selector["radius"]) + tol
        return np.flatnonzero(ok[f].all(axis=1))
    raise ValueError(f"unknown selector type {kind!r}; use plane, box, sphere or face_ids")


def fit_selector(v: np.ndarray, f: np.ndarray, ids: np.ndarray, tol: float | None = None) -> dict[str, Any]:
    """Most durable selector that picks exactly the triangles ``ids``.

    Tries a plane, then an axis-aligned box, and falls back to ``face_ids``.
    """
    ids = np.unique(np.asarray(ids, dtype=np.int64))
    fallback = {"type": "face_ids", "ids": ids.tolist()}
    if len(ids) == 0:
        return fallback
    span = float(np.ptp(v, axis=0).max()) or 1.0
    tol = 1e-6 * span if tol is None else tol
    fn, area = tri_normals_areas(v, f[ids])
    n = (fn * area[:, None]).sum(axis=0)
    if np.linalg.norm(n) > 0:
        n = n / np.linalg.norm(n)
        pts = v[np.unique(f[ids])]
        point = pts.mean(axis=0)
        if np.abs((pts - point) @ n).max() <= tol:
            cand = {"type": "plane", "point": _clean(point), "normal": _clean(n), "tol": tol}
            if np.array_equal(select_faces(v, f, cand), ids):
                return cand
    pts = v[np.unique(f[ids])]
    cand = {"type": "box", "min": _clean(pts.min(axis=0) - tol), "max": _clean(pts.max(axis=0) + tol), "tol": 0.0}
    if np.array_equal(select_faces(v, f, cand), ids):
        return cand
    return fallback


def _clean(x: np.ndarray) -> list[float]:
    return [0.0 if abs(t) < 1e-15 else float(t) for t in np.asarray(x).tolist()]
