"""Helper geometries that turn a painted patch into its own phase pair.

Moris names an interface side set only by the two bulk phases that meet
(``iside_b0_<p0>_b1_<p1>``, see NOTES.md), so a patch of a body's surface can
only be addressed if the phase on one side of it differs from the phase on
the same side elsewhere. A helper geometry does that: it is a closed volume
that contains the patch and leaves the body's surface exactly along the
patch boundary. The void (or the solid) inside the helper becomes a new bulk
phase, and the patch is the only place where it meets the body.

``offset_volume`` builds that volume for any patch. ``half_space`` is the
simplest analytic alternative for a flat end face.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .geometry import boundary_edges, tri_normals_areas, vertex_normals


def offset_volume(
    v: np.ndarray,
    f: np.ndarray,
    ids: np.ndarray,
    d_out: float,
    d_in: float,
    miter_limit: float = 3.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Closed slab around the patch ``ids`` of the body mesh ``(v, f)``.

    The patch is copied ``d_out`` outward and ``d_in`` inward and the rim is
    closed with a wall. Vertices move along the *body's* vertex normal, not
    the patch's. On a smooth surface the two agree, so the wall leaves the
    surface at a right angle. On a sharp edge of the body the wall follows
    the bisector of the two faces, so it never lies in the neighboring face:
    coincident surfaces are what a cut-cell mesher handles worst.

    Returns ``(vertices, triangles)`` with outward orientation.
    """
    ids = np.asarray(ids, dtype=np.int64)
    if len(ids) == 0:
        raise ValueError("cannot build a helper volume for an empty patch")
    if d_out <= 0 or d_in <= 0:
        raise ValueError("offset distances must be positive")
    tri = f[ids]
    used = np.unique(tri)
    local = np.full(len(v), -1, dtype=np.int64)
    local[used] = np.arange(len(used))
    body_n = vertex_normals(v, f)[used]
    patch_n = vertex_normals(v, tri)[used]
    cos = np.einsum("ij,ij->i", body_n, patch_n)
    # keep the offset surface at distance d from the patch (miter), within reason
    direction = body_n / np.clip(cos, 1.0 / miter_limit, 1.0)[:, None]
    top = v[used] + d_out * direction
    bottom = v[used] - d_in * direction
    k = len(used)
    lt = local[tri]
    # vertex blocks: top [0, k), bottom [k, 2k), rim (original position) [2k, 3k)
    faces = [lt, lt[:, ::-1] + k]
    edges = local[boundary_edges(tri)]
    if len(edges) == 0:
        raise ValueError("the patch has no boundary: it covers a whole closed surface, so no helper is needed")
    a, b = edges[:, 0], edges[:, 1]
    # The wall is built in two bands that share the original boundary edge, so
    # it passes exactly through the patch boundary even where neighboring
    # vertices move in different directions (a twisted quad would cut the corner).
    for lower, upper in ((k, 2 * k), (2 * k, 0)):
        faces.append(np.stack([a + lower, b + lower, b + upper], axis=1))
        faces.append(np.stack([a + lower, b + upper, a + upper], axis=1))
    vertices = np.vstack([top, bottom, v[used]])
    triangles = np.vstack(faces)
    # drop rim vertices that no wall uses
    keep = np.unique(triangles)
    remap = np.full(len(vertices), -1, dtype=np.int64)
    remap[keep] = np.arange(len(keep))
    return vertices[keep], remap[triangles]


def half_space(v: np.ndarray, f: np.ndarray, ids: np.ndarray, d_in: float) -> dict[str, Any]:
    """Half-space helper for a flat patch: a ``plane`` solid in ``design.json``.

    The plane is the patch plane moved ``d_in`` into the body, with the helper
    on the patch side. It is only valid when the patch is the whole end face
    of the body, and it also claims a band of width ``d_in`` on every face
    that meets the patch. ``offset_volume`` has no such band.
    """
    fn, area = tri_normals_areas(v, f[np.asarray(ids, dtype=np.int64)])
    n = (fn * area[:, None]).sum(axis=0)
    n /= np.linalg.norm(n)
    point = v[np.unique(f[ids])].mean(axis=0) - d_in * n
    # Moris: negative is inside. Inside the helper is the side the normal leaves.
    return {"kind": "plane", "params": {"center": point.tolist(), "normal": (-n).tolist()}}


def half_space_inside(p: np.ndarray, plane: dict[str, Any]) -> np.ndarray:
    c = np.asarray(plane["params"]["center"], dtype=np.float64)
    n = np.asarray(plane["params"]["normal"], dtype=np.float64)
    return (np.atleast_2d(p) - c) @ n < 0.0
