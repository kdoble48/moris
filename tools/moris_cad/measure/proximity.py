"""Exact shortest distance between sets of triangles, with the two closest points."""

import numpy as np
from scipy.spatial import cKDTree

EDGES = ((0, 1), (1, 2), (2, 0))
BATCH = 200_000


def _dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def _divide(a, b):
    return np.divide(a, b, out=np.zeros(np.broadcast(a, b).shape), where=np.abs(b) > 0.0)


def closest_on_segments(p, a, b):
    """Closest point to p on each segment a-b."""
    ab = b - a
    t = np.clip(_divide(_dot(p - a, ab), _dot(ab, ab)), 0.0, 1.0)
    return a + t[..., None] * ab


def closest_on_triangles(p, triangles):
    """Closest point to each p on the matching triangle."""
    a, b, c = triangles[..., 0, :], triangles[..., 1, :], triangles[..., 2, :]
    normal = np.cross(b - a, c - a)
    square = _dot(normal, normal)
    projected = p - _divide(_dot(p - a, normal), square)[..., None] * normal

    # inside the triangle the projection is the answer, otherwise the nearest edge point is
    inside = square > 0.0
    for start, end in ((a, b), (b, c), (c, a)):
        inside &= _dot(np.cross(end - start, projected - start), normal) >= 0.0
    best = np.where(inside[..., None], projected, a)
    distance = np.where(inside, _dot(p - best, p - best), np.inf)
    for start, end in ((a, b), (b, c), (c, a)):
        candidate = closest_on_segments(p, start, end)
        d = _dot(p - candidate, p - candidate)
        closer = d < distance
        best = np.where(closer[..., None], candidate, best)
        distance = np.where(closer, d, distance)
    return best


def _closest_segments(p1, q1, p2, q2):
    """Closest points between segments p1-q1 and p2-q2."""
    d1, d2, r = q1 - p1, q2 - p2, p1 - p2
    a, e, b = _dot(d1, d1), _dot(d2, d2), _dot(d1, d2)
    c, f = _dot(d1, r), _dot(d2, r)
    s = np.clip(_divide(b * f - c * e, a * e - b * b), 0.0, 1.0)
    on_second = closest_on_segments(p1 + s[..., None] * d1, p2, q2)
    on_first = closest_on_segments(on_second, p1, q1)
    return on_first, on_second


def _crossing(start, end, triangles):
    """Points where segments pass through triangles, and a mask of those that do."""
    a, b, c = triangles[..., 0, :], triangles[..., 1, :], triangles[..., 2, :]
    normal = np.cross(b - a, c - a)
    h0, h1 = _dot(start - a, normal), _dot(end - a, normal)
    crosses = h0 * h1 < 0.0
    point = start + _divide(h0, h0 - h1)[..., None] * (end - start)
    for u, v in ((a, b), (b, c), (c, a)):
        crosses &= _dot(np.cross(v - u, point - u), normal) >= 0.0
    return point, crosses


def _pair_distance(first, second):
    """Distance and closest points for matching pairs of triangles."""
    best = np.full(len(first), np.inf)
    points = np.zeros((len(first), 2, 3))

    def keep(p, q, distance=None):
        d = _dot(p - q, p - q) if distance is None else distance
        closer = d < best
        best[closer] = d[closer]
        points[closer, 0] = p[closer]
        points[closer, 1] = q[closer]

    for i in range(3):
        keep(first[:, i], closest_on_triangles(first[:, i], second))
        keep(closest_on_triangles(second[:, i], first), second[:, i])
        for j in range(3):
            i0, i1 = EDGES[i]
            j0, j1 = EDGES[j]
            keep(*_closest_segments(first[:, i0], first[:, i1], second[:, j0], second[:, j1]))
    for i0, i1 in EDGES:
        for edge_of, other in ((first, second), (second, first)):
            point, crosses = _crossing(edge_of[:, i0], edge_of[:, i1], other)
            keep(point, point, np.where(crosses, 0.0, np.inf))
    return np.sqrt(best), points


def _box_gaps(low_a, high_a, low_b, high_b):
    gap = np.maximum(0.0, np.maximum(low_a - high_b, low_b - high_a))
    return np.sqrt(_dot(gap, gap))


def surface_distance(first, second):
    """Shortest distance between two triangle sets, and the closest point on each.

    Bounding boxes only rule pairs out, so the result is exact up to rounding.
    """
    low_a, high_a = first.min(axis=1), first.max(axis=1)
    low_b, high_b = second.min(axis=1), second.max(axis=1)

    # a first upper bound, from corners that are close to each other
    distance, index = cKDTree(second.reshape(-1, 3)).query(first.reshape(-1, 3))
    corner = int(np.argmin(distance))
    best = float(distance[corner])
    points = np.array([first.reshape(-1, 3)[corner], second.reshape(-1, 3)[index[corner]]])

    def improve(i, j):
        nonlocal best, points
        for start in range(0, len(i), BATCH):
            d, p = _pair_distance(first[i[start : start + BATCH]], second[j[start : start + BATCH]])
            k = int(np.argmin(d))
            if d[k] < best:
                best, points = float(d[k]), p[k]

    # Compare the boxes of small groups of neighbors first, and triangles only within groups that
    # are close enough. The nearest groups go first, so that `best` drops quickly.
    groups_a, groups_b = _groups(first), _groups(second)
    corners_a, corners_b = _group_boxes(low_a, high_a, groups_a), _group_boxes(low_b, high_b, groups_b)
    near_a, near_b, near_gap = [], [], []
    rows = max(1, 2_000_000 // len(groups_b))
    for start in range(0, len(groups_a), rows):
        chunk = slice(start, start + rows)
        gaps = _box_gaps(corners_a[0][chunk, None], corners_a[1][chunk, None], corners_b[0][None], corners_b[1][None])
        i, j = np.nonzero(gaps < best)
        near_a.append(i + start)
        near_b.append(j)
        near_gap.append(gaps[i, j])
    near_a, near_b, near_gap = (np.concatenate(x) for x in (near_a, near_b, near_gap))
    order = np.argsort(near_gap, kind="stable")
    step = 64
    for start in range(0, len(order), step):
        pairs = order[start : start + step]
        pairs = pairs[near_gap[pairs] < best]
        if len(pairs) == 0:
            break  # all groups that follow are farther apart than the best pair
        i, j = groups_a[near_a[pairs]], groups_b[near_b[pairs]]
        i, j = np.repeat(i, j.shape[1], axis=1).ravel(), np.tile(j, i.shape[1]).ravel()
        close = _box_gaps(low_a[i], high_a[i], low_b[j], high_b[j]) < best
        improve(i[close], j[close])
        step = min(2 * step, 4096)
    return best, points


def _groups(triangles, size=16):
    """Split triangles into groups of neighbors, as an index array with `size` columns."""
    middle = triangles.mean(axis=1)
    pending, done = [np.arange(len(triangles))], []
    while pending:
        index = pending.pop()
        if len(index) <= size:
            done.append(np.resize(index, size))  # repeats some entries to fill the row
            continue
        axis = np.argmax(np.ptp(middle[index], axis=0))
        half = len(index) // 2
        index = index[np.argpartition(middle[index, axis], half)]
        pending += [index[:half], index[half:]]
    return np.array(done)


def _group_boxes(low, high, groups):
    return low[groups].min(axis=1), high[groups].max(axis=1)


def points_to_surface(points, triangles):
    """Distance from each point to the nearest triangle, and the nearest point."""
    points = np.atleast_2d(np.asarray(points, dtype=float))
    low, high = triangles.min(axis=1), triangles.max(axis=1)
    distances, nearest = np.zeros(len(points)), np.zeros((len(points), 3))
    for k, point in enumerate(points):
        farthest = np.sqrt((np.maximum(np.abs(point - low), np.abs(point - high)) ** 2).sum(axis=1)).min()
        near = triangles[_box_gaps(point, point, low, high) <= farthest]
        candidates = closest_on_triangles(np.broadcast_to(point, (len(near), 3)), near)
        d = np.linalg.norm(candidates - point, axis=1)
        distances[k], nearest[k] = d.min(), candidates[np.argmin(d)]
    return distances, nearest
