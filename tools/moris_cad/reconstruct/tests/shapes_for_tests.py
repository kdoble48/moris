"""Synthetic optimization results with a known exact shape."""

from __future__ import annotations

import numpy as np

HEX = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])


def grid(shape, size, origin):
    """Nodes, connectivity and centres of a box of cubes, x fastest."""
    nx, ny, nz = shape
    z, y, x = np.meshgrid(*(np.arange(n + 1) for n in (nz, ny, nx)), indexing="ij")
    points = np.column_stack([x.ravel(), y.ravel(), z.ravel()]) * size + np.asarray(origin, dtype=float)
    k, j, i = np.meshgrid(np.arange(nz), np.arange(ny), np.arange(nx), indexing="ij")
    cells = np.column_stack([i.ravel(), j.ravel(), k.ravel()])
    corner = cells[:, None, :] + HEX
    conn = corner[..., 0] + (nx + 1) * (corner[..., 1] + (ny + 1) * corner[..., 2])
    return points, conn, (cells + 0.5) * size + np.asarray(origin, dtype=float)


def sphere_distance(p, radius=1.0):
    return np.linalg.norm(p, axis=1) - radius


def bracket_distance(p):
    """L-shaped bracket, 2 x 1 x 1.6 with 0.4 thick legs and a 0.25 radius hole in the base."""

    def box(low, high):
        low, high = np.array(low), np.array(high)
        q = np.abs(p - (low + high) / 2) - (high - low) / 2
        return np.linalg.norm(np.maximum(q, 0), axis=1) + np.minimum(q.max(axis=1), 0)

    base, wall = box([0, 0, 0], [2, 1, 0.4]), box([0, 0, 0], [0.4, 1, 1.6])
    hole = np.linalg.norm(p[:, :2] - [1.3, 0.5], axis=1) - 0.25
    return np.maximum(np.minimum(base, wall), -hole)


BRACKET_VOLUME = 2 * 0.4 + 0.4 * 1.2 - np.pi * 0.25**2 * 0.4


def stepped(distance, shape, size, origin, noise, seed=0):
    """Whole cubes whose centre is inside, after moving the surface by random noise."""
    points, conn, centre = grid(shape, size, origin)
    shift = np.random.default_rng(seed).normal(0, noise * size, len(centre))
    return points, conn, distance(centre) + np.clip(shift, -2 * noise * size, 2 * noise * size) < 0


def stepped_sphere(size=0.1, noise=0.15):
    n = int(np.ceil(1.3 / size))
    return stepped(sphere_distance, (2 * n,) * 3, size, (-n * size,) * 3, noise)


def stepped_bracket(size=0.05, noise=0.15):
    pad = 3
    shape = [int(round(v / size)) + 2 * pad for v in (2, 1, 1.6)]
    # Shifted by a third of a cube, so that the faces do not lie on grid planes.
    return stepped(bracket_distance, shape, size, np.full(3, -(pad - 1 / 3) * size), noise)


# Moris-like: uncut cubes stay hexahedra, cut cubes become 24 tetrahedra that are
# then cut at the surface. The meshes do not match where the two meet.
FACES = [[0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [0, 4, 7, 3], [0, 3, 2, 1], [4, 5, 6, 7]]


def cut_mesh(distance, shape, size, origin):
    """Return points, uncut solid cubes and solid tetrahedra of cut cubes."""
    points, conn, centre = grid(shape, size, origin)
    value = distance(points)
    inside = value[conn] < 0
    whole, cut = conn[inside.all(axis=1)], np.flatnonzero(inside.any(axis=1) & ~inside.all(axis=1))
    points, values, index = points.tolist(), value.tolist(), {}

    def node(key, position, level=None):
        if key not in index:
            index[key] = len(points)
            points.append(list(position))
            values.append(float(distance(np.array([position]))[0]) if level is None else level)
        return index[key]

    def between(a, b):
        t = values[a] / (values[a] - values[b])
        p, q = np.array(points[a]), np.array(points[b])
        return node(("e", min(a, b), max(a, b)), p + t * (q - p), 0.0)

    tets = []
    for cell in cut:
        body = node(("c", cell), centre[cell])
        for face in FACES:
            ring = conn[cell][face]
            middle = node(("f", *sorted(ring.tolist())), np.mean([points[i] for i in ring], axis=0))
            for a, b in zip(ring.tolist(), np.roll(ring, -1).tolist()):
                tet = [middle, b, a, body]
                low = [i for i in tet if values[i] < 0]
                high = [i for i in tet if values[i] >= 0]
                if not high:
                    tets.append(tet)
                elif len(low) == 1:
                    tets.append([low[0], *(between(low[0], h) for h in high)])
                elif len(low) in (2, 3):
                    if len(low) == 3:
                        bottom, top = low, [between(i, high[0]) for i in low]
                    else:
                        bottom = [low[0], between(low[0], high[0]), between(low[0], high[1])]
                        top = [low[1], between(low[1], high[0]), between(low[1], high[1])]
                    # Split the prism by the lowest node number, so neighbours agree.
                    tets += prism(bottom, top)
    points, tets = np.array(points), np.array(tets)
    a, b, c, d = np.moveaxis(points[tets], 1, 0)
    volume = np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a)
    tets[volume < 0] = tets[volume < 0][:, [1, 0, 2, 3]]
    return points, whole, tets


def prism(bottom, top):
    """Three tetrahedra whose side diagonals start at the lowest node of each side."""
    nodes = [*bottom, *top]
    turns = [
        [0, 1, 2, 3, 4, 5],
        [1, 2, 0, 4, 5, 3],
        [2, 0, 1, 5, 3, 4],
        [3, 5, 4, 0, 2, 1],
        [4, 3, 5, 1, 0, 2],
        [5, 4, 3, 2, 1, 0],
    ]
    v = [nodes[i] for i in turns[int(np.argmin(nodes))]]
    if min(v[1], v[5]) < min(v[2], v[4]):
        return [[v[0], v[1], v[2], v[5]], [v[0], v[1], v[5], v[4]], [v[0], v[4], v[5], v[3]]]
    return [[v[0], v[1], v[2], v[4]], [v[0], v[4], v[2], v[5]], [v[0], v[4], v[5], v[3]]]
