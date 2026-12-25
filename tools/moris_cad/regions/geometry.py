"""Small triangle-mesh geometry kernel (NumPy only, no Blender)."""

from __future__ import annotations

import numpy as np

_CHUNK = 4_000_000  # point x triangle pairs evaluated per block


def tri_normals_areas(v: np.ndarray, f: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Unit normals (m,3) and areas (m,) of triangles; zero normal if degenerate."""
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    n = np.cross(b - a, c - a)
    twice = np.linalg.norm(n, axis=1)
    safe = np.where(twice > 0, twice, 1.0)
    return n / safe[:, None], 0.5 * twice


def vertex_normals(v: np.ndarray, f: np.ndarray) -> np.ndarray:
    """Angle-weighted unit vertex normals (n,3); zero for unused vertices."""
    n, _ = tri_normals_areas(v, f)
    out = np.zeros_like(v)
    for k in range(3):
        p, q, r = v[f[:, k]], v[f[:, (k + 1) % 3]], v[f[:, (k + 2) % 3]]
        e1, e2 = q - p, r - p
        l1 = np.linalg.norm(e1, axis=1)
        l2 = np.linalg.norm(e2, axis=1)
        cosang = np.einsum("ij,ij->i", e1, e2) / np.where(l1 * l2 > 0, l1 * l2, 1.0)
        ang = np.arccos(np.clip(cosang, -1.0, 1.0))
        np.add.at(out, f[:, k], n * ang[:, None])
    length = np.linalg.norm(out, axis=1)
    return out / np.where(length > 0, length, 1.0)[:, None]


def signed_volume(v: np.ndarray, f: np.ndarray) -> float:
    a, b, c = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def boundary_edges(f: np.ndarray) -> np.ndarray:
    """Directed edges (k,2) of ``f`` that have no opposite twin, in face order."""
    e = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    have = {(int(a), int(b)) for a, b in e}
    keep = [(a, b) for a, b in have if (b, a) not in have]
    return np.asarray(sorted(keep), dtype=np.int64).reshape(-1, 2)


def is_watertight(f: np.ndarray) -> bool:
    """True if every directed edge has exactly one opposite twin."""
    e = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    pairs = [(int(a), int(b)) for a, b in e]
    have = set(pairs)
    return len(have) == len(pairs) and all((b, a) in have for a, b in have)


def winding_number(p: np.ndarray, v: np.ndarray, f: np.ndarray) -> np.ndarray:
    """Generalized winding number of points ``p`` (k,3) about a closed mesh.

    About 1 inside an outward-oriented closed mesh and 0 outside (Van Oosterom
    and Strackee solid-angle formula). Robust to rays through edges, which is
    why it is used here instead of ray casting.
    """
    p = np.atleast_2d(np.asarray(p, dtype=np.float64))
    out = np.empty(len(p))
    a0, b0, c0 = v[f[:, 0]], v[f[:, 1]], v[f[:, 2]]
    step = max(1, _CHUNK // max(1, len(f)))
    for s in range(0, len(p), step):
        q = p[s : s + step, None, :]
        a, b, c = a0[None] - q, b0[None] - q, c0[None] - q
        la, lb, lc = (np.linalg.norm(x, axis=2) for x in (a, b, c))
        det = np.einsum("ijk,ijk->ij", a, np.cross(b, c))
        den = (
            la * lb * lc
            + np.einsum("ijk,ijk->ij", a, b) * lc
            + np.einsum("ijk,ijk->ij", b, c) * la
            + np.einsum("ijk,ijk->ij", c, a) * lb
        )
        out[s : s + step] = np.arctan2(det, den).sum(axis=1) / (2.0 * np.pi)
    return out


def inside(p: np.ndarray, v: np.ndarray, f: np.ndarray) -> np.ndarray:
    """Boolean inside test (Moris convention: inside is the negative side)."""
    return winding_number(p, v, f) > 0.5


def point_triangle_distance(p: np.ndarray, tris: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Distance from points (k,3) to the nearest of triangles (m,3,3).

    Returns ``(distance (k,), index of nearest triangle (k,))``.
    """
    p = np.atleast_2d(np.asarray(p, dtype=np.float64))
    if len(tris) == 0:
        return np.full(len(p), np.inf), np.full(len(p), -1, dtype=np.int64)
    a, b, c = tris[:, 0][None], tris[:, 1][None], tris[:, 2][None]
    ab, ac = b - a, c - a
    dist = np.empty(len(p))
    arg = np.empty(len(p), dtype=np.int64)
    step = max(1, _CHUNK // max(1, len(tris)))
    for s in range(0, len(p), step):
        q = p[s : s + step, None, :]
        ap = q - a
        d1 = np.einsum("ijk,ijk->ij", np.broadcast_to(ab, ap.shape), ap)
        d2 = np.einsum("ijk,ijk->ij", np.broadcast_to(ac, ap.shape), ap)
        bp = q - b
        d3 = np.einsum("ijk,ijk->ij", np.broadcast_to(ab, bp.shape), bp)
        d4 = np.einsum("ijk,ijk->ij", np.broadcast_to(ac, bp.shape), bp)
        cp = q - c
        d5 = np.einsum("ijk,ijk->ij", np.broadcast_to(ab, cp.shape), cp)
        d6 = np.einsum("ijk,ijk->ij", np.broadcast_to(ac, cp.shape), cp)
        va = d3 * d6 - d5 * d4
        vb = d5 * d2 - d1 * d6
        vc = d1 * d4 - d3 * d2
        with np.errstate(divide="ignore", invalid="ignore"):
            denom = va + vb + vc
            v_in = vb / denom
            w_in = vc / denom
            t_ab = d1 / (d1 - d3)
            t_ac = d2 / (d2 - d6)
            t_bc = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        # barycentric (v, w) of the closest point, by Voronoi region (Ericson)
        bv = np.where(np.isfinite(v_in), v_in, 0.0)
        bw = np.where(np.isfinite(w_in), w_in, 0.0)
        m = (va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0)
        bv, bw = np.where(m, 1 - t_bc, bv), np.where(m, t_bc, bw)
        m = (vb <= 0) & (d2 >= 0) & (d6 <= 0)
        bv, bw = np.where(m, 0.0, bv), np.where(m, t_ac, bw)
        m = (vc <= 0) & (d1 >= 0) & (d3 <= 0)
        bv, bw = np.where(m, t_ab, bv), np.where(m, 0.0, bw)
        m = (d6 >= 0) & (d5 <= d6)
        bv, bw = np.where(m, 0.0, bv), np.where(m, 1.0, bw)
        m = (d3 >= 0) & (d4 <= d3)
        bv, bw = np.where(m, 1.0, bv), np.where(m, 0.0, bw)
        m = (d1 <= 0) & (d2 <= 0)
        bv, bw = np.where(m, 0.0, bv), np.where(m, 0.0, bw)
        bv = np.nan_to_num(bv)
        bw = np.nan_to_num(bw)
        closest = a + bv[..., None] * ab + bw[..., None] * ac
        d = np.linalg.norm(q - closest, axis=2)
        arg[s : s + step] = d.argmin(axis=1)
        dist[s : s + step] = d.min(axis=1)
    return dist, arg


def point_segment_distance(p: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Distance from points (k,3) to the nearest of segments a[i]-b[i] (m,3)."""
    p = np.atleast_2d(np.asarray(p, dtype=np.float64))
    if len(a) == 0:
        return np.full(len(p), np.inf)
    ab = (b - a)[None]
    ap = p[:, None, :] - a[None]
    den = np.einsum("ijk,ijk->ij", ab, ab)
    t = np.clip(np.einsum("ijk,ijk->ij", ap, np.broadcast_to(ab, ap.shape)) / np.where(den > 0, den, 1.0), 0.0, 1.0)
    return np.linalg.norm(ap - t[..., None] * ab, axis=2).min(axis=1)


def sample_surface(v: np.ndarray, f: np.ndarray, count: int, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Area-weighted random points on a mesh: ``(points (count,3), face index)``."""
    _, area = tri_normals_areas(v, f)
    face = rng.choice(len(f), size=count, p=area / area.sum())
    r1, r2 = rng.random(count), rng.random(count)
    s = np.sqrt(r1)
    w = np.stack([1 - s, s * (1 - r2), s * r2], axis=1)
    pts = (v[f[face]] * w[:, :, None]).sum(axis=1)
    return pts, face
