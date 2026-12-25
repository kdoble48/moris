"""Solids as implicit fields (negative inside, like Moris) and as watertight triangle meshes.

The fields give exact inside/outside. Their magnitude matches the Moris field where Moris has one
(sphere, plane, ellipsoid) and is only sign-correct elsewhere. The meshes are used to compare with
``manifold3d`` and as OBJ stand-ins for kinds Moris has no analytic field for yet.

Conventions follow ``tools/README.md`` of ``moris_cad.core`` (feature 1):

* ``cylinder``, ``cone``, ``capsule``: ``center`` is the middle of the shape and ``height`` its full length
  along ``axis``. A capsule's height includes both round ends. A cone's axis points from base to tip; it
  has ``radius`` at the base and ``top_radius`` (default 0, an extension of this package) at the tip.
* ``box`` and ``ellipsoid`` are axis-aligned, ``size`` is the full length per axis.
* ``plane``: ``point`` (or ``center``) and ``normal`` (or ``axis``); the solid is the side the normal points away from.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable

import numpy as np

KINDS = ("mesh", "box", "cylinder", "capsule", "cone", "torus", "sphere", "ellipsoid", "plane")
_RAY = np.array([0.8017837257372732, 0.5345224838248488, 0.2672612419124244])
_RAY = _RAY + np.array([1.3e-3, -2.1e-3, 0.7e-3])  # generic direction: avoids edges of axis-aligned meshes


def _vec(p: dict, *names, default=None) -> np.ndarray:
    for n in names:
        if n in p:
            return np.asarray(p[n], dtype=float)
    if default is None:
        raise KeyError(f"solid needs one of {names}")
    return np.asarray(default, dtype=float)


def _unit(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v)
    if n == 0:
        raise ValueError("axis or normal must not be zero")
    return v / n


def _frame(axis: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    w = _unit(axis)
    helper = np.array([1.0, 0, 0]) if abs(w[0]) < 0.9 else np.array([0, 1.0, 0])
    u = _unit(np.cross(w, helper))
    return u, np.cross(w, u), w


def _capsule_core(height: float, radius: float) -> float:
    """Length of a capsule's straight part; its height includes both round ends."""
    if height < 2 * radius - 1e-12:
        raise ValueError(f"capsule height {height} is less than its diameter {2 * radius}")
    return max(height - 2 * radius, 0.0)


# ---------------------------------------------------------------------------------------------- meshes


def read_obj(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Read vertices and triangles from an OBJ file (``v x y z``; faces may carry ``/`` indices)."""
    verts, faces = [], []
    for line in Path(path).read_text().splitlines():
        t = line.split()
        if not t:
            continue
        if t[0] == "v":
            verts.append([float(x) for x in t[1:4]])
        elif t[0] == "f":
            idx = [int(x.split("/")[0]) for x in t[1:]]
            idx = [i - 1 if i > 0 else len(verts) + i for i in idx]
            for k in range(1, len(idx) - 1):
                faces.append([idx[0], idx[k], idx[k + 1]])
    return np.asarray(verts, dtype=float).reshape(-1, 3), np.asarray(faces, dtype=np.int64).reshape(-1, 3)


def write_obj(path: str | Path, verts: np.ndarray, faces: np.ndarray) -> None:
    """Write the OBJ dialect the Moris loader reads: ``v x y z`` and ``f i j k`` only."""
    lines = [f"v {x:.17g} {y:.17g} {z:.17g}" for x, y, z in verts]
    lines += [f"f {a + 1} {b + 1} {c + 1}" for a, b, c in faces]
    Path(path).write_text("\n".join(lines) + "\n")


def mesh_inside(verts: np.ndarray, faces: np.ndarray, pts: np.ndarray, chunk: int = 2000) -> np.ndarray:
    """Inside test for a closed triangle mesh by counting ray crossings."""
    v0 = verts[faces[:, 0]]
    e1 = verts[faces[:, 1]] - v0
    e2 = verts[faces[:, 2]] - v0
    h = np.cross(_RAY, e2)
    a = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(a) > 1e-300
    inv = np.where(ok, 1.0 / np.where(ok, a, 1.0), 0.0)
    out = np.zeros(len(pts), dtype=bool)
    for s in range(0, len(pts), chunk):
        p = pts[s : s + chunk]
        sv = p[:, None, :] - v0[None, :, :]
        u = np.einsum("nmj,mj->nm", sv, h) * inv
        q = np.cross(sv, e1[None, :, :])
        v = np.einsum("nmj,j->nm", q, _RAY) * inv
        t = np.einsum("nmj,mj->nm", q, e2) * inv
        hit = ok[None, :] & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)
        out[s : s + chunk] = hit.sum(axis=1) % 2 == 1
    return out


def mesh_volume(verts: np.ndarray, faces: np.ndarray) -> float:
    a, b, c = verts[faces[:, 0]], verts[faces[:, 1]], verts[faces[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def _revolve(profile: list[tuple[float, float]], closed: bool, segments: int) -> tuple[np.ndarray, np.ndarray]:
    """Revolve (rho, z) points about z. Points with rho == 0 become poles. Normals point outward
    when the profile runs from low z to high z on the outside (or counter-clockwise if closed)."""
    ang = np.linspace(0, 2 * np.pi, segments, endpoint=False)
    verts: list[list[float]] = []
    rings: list[list[int]] = []
    for rho, z in profile:
        if rho == 0:
            rings.append([len(verts)] * segments)
            verts.append([0.0, 0.0, z])
        else:
            rings.append(list(range(len(verts), len(verts) + segments)))
            verts.extend([[rho * np.cos(a), rho * np.sin(a), z] for a in ang])
    faces = []
    n = len(rings)
    for i in range(n if closed else n - 1):
        r0, r1 = rings[i], rings[(i + 1) % n]
        for j in range(segments):
            k = (j + 1) % segments
            a, b, c, d = r0[j], r0[k], r1[k], r1[j]
            if a != b:
                faces.append([a, b, c])
            if c != d:
                faces.append([a, c, d])
    return np.asarray(verts), np.asarray(faces, dtype=np.int64)


def tessellate(solid: dict, segments: int = 48, base_dir: str | Path = ".") -> tuple[np.ndarray, np.ndarray]:
    """Watertight, outward-facing triangle mesh of a solid. A plane has no closed mesh and raises."""
    kind = solid["kind"]
    if kind == "mesh":
        return read_obj(Path(base_dir) / solid["file"])
    p = solid.get("params", {})
    if kind == "plane":
        raise ValueError("a plane is a half-space and has no closed mesh")
    if kind == "box":
        c, s = _vec(p, "center", default=[0, 0, 0]), _vec(p, "size")
        corners = np.array([[x, y, z] for z in (-1, 1) for y in (-1, 1) for x in (-1, 1)], dtype=float)
        quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
        faces = [[q[0], q[i], q[i + 1]] for q in quads for i in (1, 2)]
        return c + corners * s / 2, np.asarray(faces, dtype=np.int64)
    half = segments // 2
    if kind in ("sphere", "ellipsoid"):
        th = np.linspace(-np.pi / 2, np.pi / 2, half + 1)
        prof = [(0.0 if i in (0, half) else float(np.cos(t)), float(np.sin(t))) for i, t in enumerate(th)]
        v, f = _revolve(prof, False, segments)
        scale = float(p["radius"]) if kind == "sphere" else _vec(p, "size") / 2
        return _vec(p, "center", default=[0, 0, 0]) + v * scale, f
    c = _vec(p, "center", default=[0, 0, 0])
    u, w2, w = _frame(_vec(p, "axis", default=[0, 0, 1]))
    if kind == "torus":
        R, r = float(p["major_radius"]), float(p["minor_radius"])
        th = np.linspace(0, 2 * np.pi, half, endpoint=False)
        prof, closed = [(R + r * float(np.cos(t)), r * float(np.sin(t))) for t in th], True
    else:
        h, r = float(p["height"]), float(p["radius"])
        closed = False
        if kind == "cylinder":
            prof = [(0.0, -h / 2), (r, -h / 2), (r, h / 2), (0.0, h / 2)]
        elif kind == "cone":
            r2 = float(p.get("top_radius", 0.0))
            prof = [(0.0, -h / 2), (r, -h / 2)] + ([(r2, h / 2)] if r2 > 0 else []) + [(0.0, h / 2)]
        elif kind == "capsule":
            q = max(half // 2, 2)
            th = np.linspace(-np.pi / 2, 0, q + 1)
            hc = _capsule_core(h, r)
            low = [(0.0 if i == 0 else r * float(np.cos(t)), -hc / 2 + r * float(np.sin(t))) for i, t in enumerate(th)]
            if hc == 0:
                low = low[:-1] + [(r, 0.0)]
            prof = low + [(rho, -z) for rho, z in reversed(low[:-1] if hc == 0 else low)]
        else:
            raise ValueError(f"unknown solid kind '{kind}'")
    v, f = _revolve(prof, closed, segments)
    return c + v[:, :1] * u + v[:, 1:2] * w2 + v[:, 2:3] * w, f


# ---------------------------------------------------------------------------------------------- fields


def field(solid: dict, base_dir: str | Path = ".") -> Callable[[np.ndarray], np.ndarray]:
    """Return ``f(points[N, 3]) -> values[N]``, negative inside the solid."""
    kind = solid["kind"]
    p = solid.get("params", {})
    if kind == "mesh":
        verts, faces = read_obj(Path(base_dir) / solid["file"])
        return lambda x: np.where(mesh_inside(verts, faces, x), -1.0, 1.0)
    if kind == "plane":
        c, n = _vec(p, "point", "center"), _unit(_vec(p, "normal", "axis"))
        return lambda x: (x - c) @ n
    c = _vec(p, "center", default=[0, 0, 0])
    if kind == "sphere":
        r = float(p["radius"])
        return lambda x: np.linalg.norm(x - c, axis=1) - r
    if kind == "ellipsoid":
        a = _vec(p, "size") / 2
        return lambda x: np.linalg.norm((x - c) / a, axis=1) - 1.0
    if kind == "box":
        hs = _vec(p, "size") / 2
        return lambda x: np.max(np.abs(x - c) - hs, axis=1)
    w = _unit(_vec(p, "axis", default=[0, 0, 1]))

    def split(x):
        d = x - c
        z = d @ w
        return np.linalg.norm(d - z[:, None] * w, axis=1), z

    if kind == "torus":
        R, r = float(p["major_radius"]), float(p["minor_radius"])
        return lambda x: (lambda rho, z: np.hypot(rho - R, z) - r)(*split(x))
    h, r = float(p["height"]), float(p["radius"])
    if kind == "cylinder":
        return lambda x: (lambda rho, z: np.maximum(rho - r, np.abs(z) - h / 2))(*split(x))
    if kind == "capsule":
        hc = _capsule_core(h, r)
        return lambda x: (lambda rho, z: np.hypot(rho, np.maximum(np.abs(z) - hc / 2, 0.0)) - r)(*split(x))
    if kind == "cone":
        r2 = float(p.get("top_radius", 0.0))
        return lambda x: (lambda rho, z: np.maximum(rho - (r + (r2 - r) * (z / h + 0.5)), np.abs(z) - h / 2))(*split(x))
    raise ValueError(f"unknown solid kind '{kind}'")


def bounds(solid: dict, base_dir: str | Path = ".") -> tuple[np.ndarray, np.ndarray] | None:
    """Axis-aligned bounding box, conservative for tilted shapes. ``None`` for a plane (unbounded)."""
    kind = solid["kind"]
    p = solid.get("params", {})
    if kind == "plane":
        return None
    if kind == "mesh":
        verts, _ = read_obj(Path(base_dir) / solid["file"])
        return verts.min(axis=0), verts.max(axis=0)
    c = _vec(p, "center", default=[0, 0, 0])
    if kind == "sphere":
        e = np.full(3, float(p["radius"]))
    elif kind in ("box", "ellipsoid"):
        e = _vec(p, "size") / 2
    elif kind == "torus":
        e = np.full(3, float(p["major_radius"]) + float(p["minor_radius"]))
    else:
        r = max(float(p["radius"]), float(p.get("top_radius", 0.0)))
        e = np.full(3, np.hypot(float(p["height"]) / 2, r))
    return c - e, c + e
