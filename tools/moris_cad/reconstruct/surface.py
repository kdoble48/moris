"""Triangle surface: extraction from solid elements, welding, repair, topology.

Outward normals follow the right-hand rule.  Positive volume means solid.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import manifold3d
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .exodus import SIDES, Block, ExodusMesh, ReconstructError


@dataclass
class Surface:
    vertices: np.ndarray
    faces: np.ndarray
    element_size: float = 0.0
    side_sets: dict[str, np.ndarray] = field(default_factory=dict)  # face indices per side set

    @property
    def corners(self) -> np.ndarray:
        return self.vertices[self.faces]

    def area_vectors(self) -> np.ndarray:
        a, b, c = np.moveaxis(self.corners, 1, 0)
        return 0.5 * np.cross(b - a, c - a)

    def areas(self) -> np.ndarray:
        return np.linalg.norm(self.area_vectors(), axis=1)

    def normals(self) -> np.ndarray:
        vectors = self.area_vectors()
        length = np.linalg.norm(vectors, axis=1, keepdims=True)
        return np.divide(vectors, length, out=np.zeros_like(vectors), where=length > 0)

    def volume(self) -> float:
        # Relative to the center, so that a part far from the origin keeps its digits.
        a, b, c = np.moveaxis(self.corners - self.vertices.mean(axis=0), 1, 0)
        return float(np.einsum("ij,ij->", a, np.cross(b, c)) / 6.0)


def groups(count: int, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Label ``count`` items so that every pair (a[i], b[i]) shares a label."""
    graph = coo_matrix((np.ones(len(a), dtype=np.int8), (a, b)), shape=(count, count))
    return connected_components(graph, directed=False)[1]


def half_edges(faces: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return the directed edges (3F, 2) and an undirected id for each."""
    edges = faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    ends = np.sort(edges, axis=1)
    _, ids = np.unique(ends[:, 0] * (faces.max(initial=0) + 1) + ends[:, 1], return_inverse=True)
    return edges, ids


def edge_report(faces: np.ndarray) -> dict[str, int]:
    """Count edges that break a closed, consistently oriented two-manifold."""
    if not len(faces):
        return {"open_edges": 0, "non_manifold_edges": 0}
    edges, ids = half_edges(faces)
    uses = np.bincount(ids)
    balance = np.bincount(ids, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1))
    return {
        "open_edges": int(np.count_nonzero(balance)),
        "non_manifold_edges": int(np.count_nonzero((balance == 0) & (uses > 2))),
    }


def face_components(faces: np.ndarray) -> np.ndarray:
    """Label faces by connected piece."""
    vertex = groups(int(faces.max()) + 1, faces[:, [0, 1]].ravel(), faces[:, [1, 2]].ravel())
    return np.unique(vertex[faces[:, 0]], return_inverse=True)[1]


def compact(surface: Surface) -> Surface:
    """Drop vertices that no face uses."""
    used, faces = np.unique(surface.faces, return_inverse=True)
    return Surface(surface.vertices[used], faces.reshape(-1, 3), surface.element_size, surface.side_sets)


def weld(points: np.ndarray, tolerance: float) -> tuple[np.ndarray, np.ndarray]:
    """Merge points closer than ``tolerance``; return the points and the new index of each old one."""
    pairs = cKDTree(points).query_pairs(tolerance, output_type="ndarray")
    if not len(pairs):
        return points, np.arange(len(points))
    label = groups(len(points), pairs[:, 0], pairs[:, 1])
    _, first = np.unique(label, return_index=True)
    return points[first], label


# --------------------------------------------------------------------------------------
# extraction


def _typical_size(points: np.ndarray, blocks: list[Block]) -> float:
    """Median edge length of the hexahedra, or of all elements if there are none."""
    chosen = [b for b in blocks if b.shape == "hex"] or blocks
    lengths = []
    for block in chosen:
        side = np.array(SIDES[block.shape][0])
        ring = points[block.corners[:, side]]
        lengths.append(np.linalg.norm(ring - np.roll(ring, 1, axis=1), axis=2).ravel())
    return float(np.median(np.concatenate(lengths)))


def extract(mesh: ExodusMesh, blocks: list[Block], keep: np.ndarray | None = None) -> Surface:
    """Return the closed boundary of the union of the selected elements.

    ``keep`` is an optional mask over all elements in the file.  Moris output is
    not conforming where cut elements meet uncut ones or where the refinement
    level changes, so opposite faces that cover the same area are cancelled even
    if their nodes differ, and hanging nodes are stitched.
    """
    if mesh.dimension != 3:
        raise ReconstructError("only 3D meshes can be rebuilt; this file is 2D")
    size = _typical_size(mesh.points, blocks)
    used = np.unique(np.concatenate([b.corners.ravel() for b in blocks]))
    points, label = weld(mesh.points[used], 1e-6 * size)
    index = np.full(len(mesh.points), -1)
    index[used] = label

    polygons, elements, sides = [], [], []
    for block in blocks:
        corners = index[block.corners]
        ids = np.arange(len(corners)) + block.first_element
        if keep is not None:
            corners, ids = corners[keep[ids]], ids[keep[ids]]
        # A mirrored element would flip its faces, so orient by signed volume. Use the
        # nodes before welding, and trust the node order of elements that are nearly flat.
        nodes = mesh.points[block.corners[ids - block.first_element]]
        centre = nodes.mean(axis=1)
        signed = np.zeros(len(corners))
        for side in SIDES[block.shape]:
            ring = nodes[:, side]
            origin = ring.mean(axis=1)
            for i in range(len(side)):
                p, q = ring[:, i] - origin, ring[:, (i + 1) % len(side)] - origin
                signed += np.einsum("ij,ij->i", np.cross(p, q), origin - centre)
        for number, side in enumerate(SIDES[block.shape]):
            quad = corners[:, side if len(side) == 4 else (*side, side[-1])]
            quad = np.where(signed[:, None] < -1e-9 * size**3, quad[:, ::-1], quad)
            polygons.append(quad)
            elements.append(ids)
            sides.append(np.full(len(ids), number))
    polygons = np.concatenate(polygons)
    elements, sides = np.concatenate(elements), np.concatenate(sides)
    if not len(polygons):
        raise ReconstructError("no elements are left after the field threshold")

    chosen = _boundary(polygons)
    polygons, elements, sides = polygons[chosen], elements[chosen], sides[chosen]

    points, faces, origin = _cancel_overlaps(points, polygons, size)
    faces, origin = _stitch(points, faces, origin, size)
    faces, origin = _close_tiny_loops(points, faces, origin, 0.05 * size)

    side_sets = {}
    code = elements[origin] * 8 + sides[origin]
    for name, rows in mesh.side_sets.items():
        found = np.flatnonzero(np.isin(code, rows[:, 0] * 8 + rows[:, 1]))
        if len(found):
            side_sets[name] = found
    surface = compact(Surface(points, faces, size, side_sets))
    problems = edge_report(surface.faces)
    if problems["open_edges"]:
        raise ReconstructError(
            f"the boundary has {problems['open_edges']} open edges; the elements do not form a closed solid"
        )
    return split_non_manifold(surface)


def _boundary(polygons: np.ndarray) -> np.ndarray:
    """Indices of the sides that no opposite side cancels.

    Triangles are stored as quads with a repeated node. Welding can flatten a thin
    element, so that three or more sides fall on the same nodes. Counting them
    with their direction leaves exactly the boundary in that case too.
    """
    twin = polygons == np.roll(polygons, -1, axis=1)
    distinct = 1 + np.count_nonzero(np.diff(np.sort(polygons, axis=1), axis=1), axis=1)
    repeats = np.count_nonzero(twin, axis=1)
    alive = np.flatnonzero((distinct == 4) | ((distinct == 3) & (repeats == 1)))
    # Start each ring at its repeated node, then drop that node: triangles become (-1, a, b, c).
    rows, start = np.arange(len(alive))[:, None], twin[alive].argmax(axis=1)
    ring = polygons[alive][rows, (start[:, None] + np.arange(4)) % 4]
    small = distinct[alive] == 3
    ring[small, 0] = -1
    # Turn the lowest node to the front. The next and the last one then give the direction.
    for part, width in ((small, 3), (~small, 4)):
        tail = ring[part][:, 4 - width :]
        turn = (tail.argmin(axis=1)[:, None] + np.arange(width)) % width
        ring[part, 4 - width :] = np.take_along_axis(tail, turn, axis=1)
    sign = np.where(ring[np.arange(len(ring)), np.where(small, 2, 1)] < ring[:, 3], 1, -1)
    _, key = np.unique(np.sort(ring, axis=1), axis=0, return_inverse=True)
    key = key.ravel()
    net = np.bincount(key, weights=sign).astype(int)
    useful = np.flatnonzero(sign == np.sign(net[key]))
    order = useful[np.argsort(key[useful], kind="stable")]
    first = np.flatnonzero(np.diff(key[order], prepend=-1))
    rank = np.arange(len(order)) - np.repeat(first, np.diff(np.append(first, len(order))))
    return alive[np.sort(order[rank < np.abs(net[key[order]])])]


def _triangles(polygons: np.ndarray, origin: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    faces = np.concatenate([polygons[:, [0, 1, 2]], polygons[:, [0, 2, 3]]])
    origin = np.concatenate([origin, origin])
    real = (faces[:, 0] != faces[:, 1]) & (faces[:, 1] != faces[:, 2]) & (faces[:, 2] != faces[:, 0])
    return faces[real], origin[real]


def _cancel_overlaps(points, polygons, size):
    """Remove opposite axis-aligned faces that cover each other without sharing all nodes.

    Refinement levels and cut cells only disagree on faces of the background
    grid, which are aligned with the axes.
    """
    tol = 1e-5 * size
    corner = points[polygons]
    low, high = corner.min(axis=1), corner.max(axis=1)
    flat = (high - low) < tol
    remove = np.zeros(len(polygons), dtype=bool)
    extra_points, extra_faces, extra_origin = [], [], []
    total = len(points)
    diagonal = np.cross(corner[:, 2] - corner[:, 0], corner[:, 3] - corner[:, 1])
    triangle = polygons[:, 2] == polygons[:, 3]
    diagonal[triangle] = np.cross(corner[triangle, 1] - corner[triangle, 0], corner[triangle, 2] - corner[triangle, 0])
    for axis in range(3):
        u, v = (axis + 1) % 3, (axis + 2) % 3
        ids = np.flatnonzero(flat[:, axis])
        if not len(ids):
            continue
        ids = ids[np.argsort(low[ids, axis], kind="stable")]
        plane = np.cumsum(np.diff(low[ids, axis], prepend=low[ids[0], axis]) > 10 * tol)
        up = diagonal[ids, axis] > 0
        # Put the planes far apart in a third coordinate, so one tree serves all of them.
        centre = 0.5 * (low[ids] + high[ids])[:, [u, v]]
        radius = 0.5 * np.linalg.norm((high - low)[ids][:, [u, v]], axis=1)
        spread = 4 * radius.max() + size
        place = np.column_stack([centre, plane * spread])
        if up.all() or not up.any():
            continue
        plus, minus = np.flatnonzero(up), np.flatnonzero(~up)
        reach = 2 * radius.max()
        close = cKDTree(place[plus]).sparse_distance_matrix(cKDTree(place[minus]), reach, output_type="ndarray")
        a, b = plus[close["i"]], minus[close["j"]]
        gap = np.minimum(high[ids[a]], high[ids[b]]) - np.maximum(low[ids[a]], low[ids[b]])
        boxes = (gap[:, u] > 10 * tol) & (gap[:, v] > 10 * tol)
        a, b = a[boxes], b[boxes]
        hit = np.array(
            [
                _overlap(corner[ids[i]][:, [u, v]], corner[ids[j]][::-1][:, [u, v]]) > 1e-6 * size**2
                for i, j in zip(a, b)
            ],
            dtype=bool,
        )
        if not hit.any():
            continue
        a, b = a[hit], b[hit]
        label = groups(len(ids), a, b)
        area = 0.5 * diagonal[ids, axis]
        balance = np.bincount(label, weights=area)
        gross = np.bincount(label, weights=np.abs(area))
        involved = np.zeros(len(ids), dtype=bool)
        involved[a] = involved[b] = True
        remove[ids[involved]] = True
        partial = np.unique(label[involved])
        partial = partial[np.abs(balance[partial]) > 1e-6 * gross[partial]]
        for group in partial:
            members = np.flatnonzero((label == group) & involved)
            level = low[ids[members[0]], axis]
            sections = []
            for sign in (True, False):
                rings = []
                for m in members[up[members] == sign]:
                    ring = corner[ids[m]][:, [u, v]]
                    ring = ring[: 3 if triangle[ids[m]] else 4]
                    rings.append(ring if sign else ring[::-1])
                sections.append(manifold3d.CrossSection(rings))
            for sign, rest in ((True, sections[0] - sections[1]), (False, sections[1] - sections[0])):
                rings = [r for r in rest.to_polygons() if len(r) >= 3]
                if rest.area() < 1e-6 * size**2 or not rings:
                    continue
                faces = np.asarray(manifold3d.triangulate(rings), dtype=np.int64)
                flat_points = np.concatenate(rings)
                new = np.empty((len(flat_points), 3))
                new[:, axis], new[:, u], new[:, v] = level, flat_points[:, 0], flat_points[:, 1]
                extra_points.append(new)
                extra_faces.append((faces if sign else faces[:, ::-1]) + total)
                extra_origin.append(np.full(len(faces), ids[members[up[members] == sign][0]]))
                total += len(new)
    kept = np.flatnonzero(~remove)
    faces, origin = _triangles(polygons[kept], kept)
    if extra_points:
        points, label = weld(np.concatenate([points, *extra_points]), 1e-5 * size)
        faces = label[np.concatenate([faces, *extra_faces])]
        origin = np.concatenate([origin, *extra_origin])
    return points, faces, origin


def _overlap(first: np.ndarray, second: np.ndarray) -> float:
    """Overlap area of two convex counter-clockwise polygons."""
    # Clip relative to a local origin to keep precision.
    base = second[0].copy()
    ring = [tuple(p) for p in first - base]
    clip = [tuple(p) for p in second - base]
    for (x0, y0), (x1, y1) in zip(clip, clip[1:] + clip[:1]):
        ex, ey = x1 - x0, y1 - y0
        if ex == 0 and ey == 0:
            continue
        result = []
        for (px, py), (qx, qy) in zip(ring, ring[1:] + ring[:1]):
            dp = ex * (py - y0) - ey * (px - x0)
            dq = ex * (qy - y0) - ey * (qx - x0)
            if dp >= 0:
                result.append((px, py))
            if (dp > 0 > dq) or (dp < 0 < dq):
                t = dp / (dp - dq)
                result.append((px + t * (qx - px), py + t * (qy - py)))
        ring = result
        if len(ring) < 3:
            return 0.0
    return 0.5 * abs(sum(p[0] * q[1] - p[1] * q[0] for p, q in zip(ring, ring[1:] + ring[:1])))


def _stitch(points, faces, origin, size):
    """Insert hanging nodes into the open edges they lie on."""
    for _ in range(4):
        edges, ids = half_edges(faces)
        balance = np.bincount(ids, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1))
        is_open = np.flatnonzero(balance[ids] != 0)
        if not len(is_open):
            break
        loose = np.unique(edges[is_open])
        tree = cKDTree(points[loose])
        start, end = points[edges[is_open, 0]], points[edges[is_open, 1]]
        length = np.linalg.norm(end - start, axis=1)
        found = tree.query_ball_point(0.5 * (start + end), 0.5 * length)
        inserts: dict[int, list] = {}
        for k, candidates in enumerate(found):
            p = points[loose[candidates]] - start[k]
            direction = (end[k] - start[k]) / length[k]
            along = p @ direction
            off = np.linalg.norm(p - along[:, None] * direction, axis=1)
            good = (off < 1e-5 * size) & (along > 1e-5 * size) & (along < length[k] - 1e-5 * size)
            if good.any():
                order = np.argsort(along[good])
                face, slot = divmod(int(is_open[k]), 3)
                inserts.setdefault(face, [[], [], []])[slot] = loose[np.array(candidates)[good][order]].tolist()
        if not inserts:
            break
        new_faces, new_origin, new_points = [], [], []
        for face, added in inserts.items():
            ring = [n for slot in range(3) for n in (int(faces[face, slot]), *added[slot])]
            split = [slot for slot in range(3) if added[slot]]
            if len(split) == 1:
                apex = int(faces[face, (split[0] + 2) % 3])
                ring = [n for n in ring[ring.index(apex) :] + ring[: ring.index(apex)]]
                fan = [(apex, p, q) for p, q in zip(ring[1:], ring[2:])]
            else:
                apex = len(points) + len(new_points)
                new_points.append(points[faces[face]].mean(axis=0))
                fan = [(apex, p, q) for p, q in zip(ring, ring[1:] + ring[:1])]
            new_faces += fan
            new_origin += [origin[face]] * len(fan)
        rest = np.ones(len(faces), dtype=bool)
        rest[list(inserts)] = False
        faces = np.concatenate([faces[rest], np.array(new_faces)])
        origin = np.concatenate([origin[rest], np.array(new_origin)])
        if new_points:
            points = np.concatenate([points, new_points])
    return faces, origin


def _close_tiny_loops(points: np.ndarray, faces: np.ndarray, origin: np.ndarray, reach: float) -> tuple[np.ndarray, np.ndarray]:
    """Pull every open loop that is smaller than ``reach`` together to one point.

    Moris leaves out cut elements that are next to nothing, for example at a corner of the grid. Larger loops stay open.
    """
    edges, ids = half_edges(faces)
    balance = np.bincount(ids, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1))
    edges = edges[balance[ids] != 0]
    if not len(edges):
        return faces, origin
    label, target = groups(len(points), edges[:, 0], edges[:, 1]), np.arange(len(points))
    for loop in np.unique(label[edges]):
        members = np.flatnonzero(label == loop)
        if np.linalg.norm(np.ptp(points[members], axis=0)) < reach:
            target[members] = members[0]
    faces = target[faces]
    real = (faces[:, 0] != faces[:, 1]) & (faces[:, 1] != faces[:, 2]) & (faces[:, 2] != faces[:, 0])
    return faces[real], origin[real]


def split_non_manifold(surface: Surface) -> Surface:
    """Separate solids that only touch at an edge or a point by doubling the shared nodes.

    Around an edge with four or more faces, faces that bound the same wedge of
    material are paired, so touching parts come apart instead of fusing.
    """
    faces, points = surface.faces, surface.vertices
    edges, ids = half_edges(faces)
    order = np.argsort(ids, kind="stable")
    first = np.flatnonzero(np.diff(ids[order], prepend=-1))
    uses = np.diff(np.append(first, len(order)))
    simple = first[uses == 2]
    pair_a, pair_b = order[simple], order[simple + 1]
    if len(simple) < len(first):
        normals = surface.normals()
        more_a, more_b = [], []
        for start, count in zip(first[uses > 2], uses[uses > 2]):
            half = order[start : start + count]
            a, b = np.sort(edges[half[0]])
            axis = (points[b] - points[a]) / np.linalg.norm(points[b] - points[a])
            forward = edges[half, 0] == a
            inward = np.where(forward[:, None], 1, -1) * np.cross(normals[half // 3], axis)
            u = inward[0] / np.linalg.norm(inward[0])
            angle = np.arctan2(inward @ np.cross(axis, u), inward @ u)
            for i in np.flatnonzero(forward):
                # Material lies on the decreasing-angle side of a forward face.
                turn = np.where(forward, np.inf, (angle[i] - angle) % (2 * np.pi))
                turn[turn < 1e-9] = 2 * np.pi
                more_a.append(half[i])
                more_b.append(half[int(np.argmin(turn))])
        pair_a, pair_b = np.append(pair_a, more_a).astype(int), np.append(pair_b, more_b).astype(int)
    # Half-edge h runs from corner h to the next corner of the same face.
    following = np.arange(len(edges)) + np.tile([1, 1, -2], len(faces))
    label = groups(len(edges), np.concatenate([pair_a, following[pair_a]]), np.concatenate([following[pair_b], pair_b]))
    _, corner, new = np.unique(label, return_index=True, return_inverse=True)
    return Surface(points[faces.ravel()[corner]], new.reshape(-1, 3), surface.element_size, surface.side_sets)
