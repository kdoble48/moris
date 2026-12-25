"""Test meshes built in code: box, sphere and a plate with a round hole."""

from __future__ import annotations

import numpy as np


def _weld(v: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    key = np.round(v, 9)
    uniq, inverse = np.unique(key, axis=0, return_inverse=True)
    f = inverse.reshape(-1)[f]
    f = f[(f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 2] != f[:, 0])]
    return uniq, f


def box(center, size, n: int = 1) -> tuple[np.ndarray, np.ndarray]:
    """Axis-aligned box with ``n`` x ``n`` quads per face, outward triangles."""
    center, size = np.asarray(center, float), np.asarray(size, float)
    verts, faces = [], []
    t = np.linspace(-0.5, 0.5, n + 1)
    for axis in range(3):
        for sign in (-1.0, 1.0):
            u, w = (axis + 1) % 3, (axis + 2) % 3
            base = len(verts)
            for i in range(n + 1):
                for j in range(n + 1):
                    p = np.zeros(3)
                    p[axis], p[u], p[w] = 0.5 * sign, t[i], t[j]
                    verts.append(p)
            for i in range(n):
                for j in range(n):
                    a = base + i * (n + 1) + j
                    b, c, d = a + (n + 1), a + (n + 1) + 1, a + 1
                    quad = [(a, b, c), (a, c, d)]
                    faces += quad if sign > 0 else [(x, z, y) for x, y, z in quad]
    v, f = _weld(np.asarray(verts), np.asarray(faces))
    return v * size + center, f


def sphere(radius: float = 1.0, subdivisions: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Octahedron-based sphere."""
    v = np.array([[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]], float)
    f = np.array([[0, 2, 4], [2, 1, 4], [1, 3, 4], [3, 0, 4], [2, 0, 5], [1, 2, 5], [3, 1, 5], [0, 3, 5]])
    for _ in range(subdivisions):
        a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
        ab, bc, ca = (a + b) / 2, (b + c) / 2, (c + a) / 2
        tris = np.concatenate([np.stack(t, axis=1) for t in ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])
        v, f = _weld(tris.reshape(-1, 3), np.arange(len(tris) * 3).reshape(-1, 3))
        v = v / np.linalg.norm(v, axis=1, keepdims=True)
    return v * radius, f


def plate_with_hole(size=(2.0, 1.0, 0.6), radius: float = 0.3, segments: int = 32, rings: int = 3):
    """Plate centered at the origin with a z-axis through hole.

    Returns ``(vertices, triangles, ids of the hole-wall triangles)``.
    """
    sx, sy, sz = size
    ang = np.linspace(0, 2 * np.pi, segments, endpoint=False)
    circle = radius * np.stack([np.cos(ang), np.sin(ang)], axis=1)
    # matching points on the rectangle, by ray from the center
    d = np.stack([np.cos(ang), np.sin(ang)], axis=1)
    scale = np.minimum(0.5 * sx / np.maximum(np.abs(d[:, 0]), 1e-12), 0.5 * sy / np.maximum(np.abs(d[:, 1]), 1e-12))
    rect = d * scale[:, None]
    zs = np.linspace(-sz / 2, sz / 2, rings + 1)
    tris = []

    def quad(p0, p1, p2, p3):
        tris.append([p0, p1, p2])
        tris.append([p0, p2, p3])

    for i in range(segments):
        j = (i + 1) % segments
        ci, cj, ri, rj = circle[i], circle[j], rect[i], rect[j]
        # corners of the rectangle between ri and rj get an extra triangle fan point
        mids = [rj]
        if abs(ri[0] - rj[0]) > 1e-9 and abs(ri[1] - rj[1]) > 1e-9:
            corner = np.array([np.sign(ri[0] + rj[0]) * sx / 2, np.sign(ri[1] + rj[1]) * sy / 2])
            mids = [corner, rj]
        for z, up in ((sz / 2, True), (-sz / 2, False)):
            P = lambda q: np.array([q[0], q[1], z])
            fan = [ri, *mids]
            poly = [(P(ci), P(fan[0]), P(fan[1]))]
            if len(fan) == 3:
                poly.append((P(ci), P(fan[1]), P(fan[2])))
            poly.append((P(ci), P(rj), P(cj)))
            for t in poly:
                tris.append(list(t) if up else [t[0], t[2], t[1]])
        for k in range(rings):
            z0, z1 = zs[k], zs[k + 1]
            # outer wall, facing away from the axis
            prev = ri
            for m in mids:
                quad(np.array([*prev, z0]), np.array([*m, z0]), np.array([*m, z1]), np.array([*prev, z1]))
                prev = m
            # hole wall, facing the axis
            quad(np.array([*cj, z0]), np.array([*ci, z0]), np.array([*ci, z1]), np.array([*cj, z1]))
    tris = np.asarray(tris)
    v, f = _weld(tris.reshape(-1, 3), np.arange(len(tris) * 3).reshape(-1, 3))
    r = np.linalg.norm(v[f][:, :, :2], axis=2)
    wall = np.flatnonzero((np.abs(r - radius) < 1e-7).all(axis=1))
    return v, f, wall
