"""Find defects that make inside and outside ambiguous in a triangle mesh.

Plain numpy, because Blender ships numpy but not SciPy.
"""

from dataclasses import dataclass, field

import numpy as np

# A triangle counts as zero-area when its height is below this share of its longest edge.
SLIVER = 1e-6
# Distances below this share of the largest coordinate are single-precision noise.
NOISE = 1e-6
SAMPLES = 3

DEFECTS = {
    "open_edges": ("open edge", "the surface has a hole or unmerged vertices"),
    "non_manifold_edges": ("non-manifold edge", "more than two triangles meet there"),
    "zero_area_triangles": ("zero-area triangle", "it has no usable normal"),
    "duplicate_triangles": ("duplicate triangle", "the same surface is present twice"),
    "flipped_triangles": ("flipped triangle", "its normal points into the solid"),
    "self_intersections": ("self-intersecting triangle pair", "parts of the surface touch or cross"),
}


@dataclass
class MeshReport:
    """Defect counts, up to three locations for each, and basic measurements."""

    vertices: int
    triangles: int
    shells: int
    volume: float
    bounds: list[list[float]]
    counts: dict[str, int]
    locations: dict[str, list[list[float]]] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return not any(self.counts.values())

    def messages(self) -> list[str]:
        """Return one plain sentence for each kind of defect found."""
        result = []
        for key, count in self.counts.items():
            if count:
                name, meaning = DEFECTS[key]
                near = ", ".join("(%.4g, %.4g, %.4g)" % tuple(p) for p in self.locations[key])
                result.append(f"{count} {name}{'s' if count > 1 else ''} ({meaning}), near {near}")
        return result

    def as_dict(self) -> dict:
        return {
            "ok": self.ok,
            "vertices": self.vertices,
            "triangles": self.triangles,
            "shells": self.shells,
            "volume": self.volume,
            "bounds": self.bounds,
            "defects": {k: n for k, n in self.counts.items() if n},
            "messages": self.messages(),
        }


def signed_volume(v: np.ndarray, t: np.ndarray) -> float:
    if not len(t):
        return 0.0
    a, b, c = np.moveaxis(v[t] - v[t].mean(axis=(0, 1)), 1, 0)
    return float(np.einsum("ij,ij->", a, np.cross(b, c)) / 6.0)


def zero_area(v: np.ndarray, t: np.ndarray) -> np.ndarray:
    p = v[t]
    longest = np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2).max(axis=1)
    double_area = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
    return double_area <= SLIVER * longest**2


@dataclass
class Edges:
    """Undirected edges, and for each directed triangle edge the one it belongs to."""

    ends: np.ndarray  # (m, 2) vertex indices
    count: np.ndarray  # (m,) triangles on each edge
    pairs: np.ndarray  # (k, 2) triangles on each edge that has exactly two
    agree: np.ndarray  # (k,) True where the two triangles have the same orientation


def build_edges(t: np.ndarray) -> Edges:
    start, end = t.ravel(), np.roll(t, -1, axis=1).ravel()
    low, high = np.minimum(start, end), np.maximum(start, end)
    size = int(t.max()) + 1
    key, inverse, count = np.unique(low * size + high, return_inverse=True, return_counts=True)
    ends = np.column_stack([key // size, key % size])
    order = np.argsort(inverse, kind="stable")
    two = order[(count == 2)[inverse[order]]].reshape(-1, 2)
    forward = start < end
    return Edges(ends, count, two // 3, forward[two[:, 0]] != forward[two[:, 1]])


def connected_components(size: int, links: np.ndarray) -> np.ndarray:
    """Label each node with the smallest node index in its component."""
    label = np.arange(size)
    while len(links):
        a, b = label[links[:, 0]], label[links[:, 1]]
        different = a != b
        links, a, b = links[different], a[different], b[different]
        np.minimum.at(label, np.maximum(a, b), np.minimum(a, b))
        while not np.array_equal(label, label[label]):
            label = label[label]
    return label


def winding_number(point: np.ndarray, corners: np.ndarray) -> float:
    """Return how often a closed surface wraps around a point (0 means outside)."""
    a, b, c = np.moveaxis(corners - point, 1, 0)
    la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))
    dot = lambda x, y: np.einsum("ij,ij->i", x, y)  # noqa: E731
    top = dot(a, np.cross(b, c))
    bottom = la * lb * lc + dot(a, b) * lc + dot(b, c) * la + dot(c, a) * lb
    return float(np.arctan2(top, bottom).sum() / (2 * np.pi))


def find_flipped(v: np.ndarray, t: np.ndarray, edges: Edges) -> tuple[np.ndarray, int]:
    """Return the triangles to reverse so that normals leave the solid, and the shell count.

    A shell inside another one is a cavity, so its normals must point into the cavity.
    A shell with a gap has no volume to decide by, so only its minority side is reported.
    """
    n = len(t)
    # Each triangle is two nodes, "as is" and "reversed". Neighbours that agree link like
    # to like, and neighbours that disagree link crosswise.
    i, j = edges.pairs.T
    cross = np.where(edges.agree, 0, n)
    links = np.vstack([np.column_stack([i, j + cross]), np.column_stack([i + n, j + n - cross])])
    side = connected_components(2 * n, links)
    shell = np.minimum(side[:n], side[n:])
    flip = side[:n] != shell
    # On a one-sided surface both nodes share a component, so no orientation is right.
    # Report the disagreement itself.
    one_sided = side[:n] == side[n:]

    ids, index = np.unique(shell, return_inverse=True)
    oriented = np.where(flip[:, None], t[:, ::-1], t)
    is_open = np.zeros(len(ids), dtype=bool)
    if (edges.count != 2).any():
        bad = np.zeros(len(v), dtype=bool)
        bad[edges.ends[edges.count != 2].ravel()] = True
        is_open[index[bad[t].any(axis=1)]] = True

    corners = v[oriented]
    order = np.argsort(index, kind="stable")
    parts = np.split(order, np.cumsum(np.bincount(index, minlength=len(ids)))[:-1])
    low = np.array([corners[p].min(axis=(0, 1)) for p in parts])
    high = np.array([corners[p].max(axis=(0, 1)) for p in parts])
    for k, part in enumerate(parts):
        if one_sided[part].any():
            flip[part] = False
            continue
        if is_open[k]:
            if flip[part].sum() * 2 > len(part):
                flip[part] = ~flip[part]
            continue
        point = corners[part[0], 0]
        around = np.flatnonzero((low < point).all(axis=1) & (high > point).all(axis=1) & ~is_open)
        depth = sum(abs(winding_number(point, corners[parts[o]])) > 0.5 for o in around if o != k)
        if (signed_volume(v, oriented[part]) > 0) != (depth % 2 == 0):
            flip[part] = ~flip[part]
    if one_sided.any():
        wrong = edges.pairs[~edges.agree & one_sided[edges.pairs[:, 0]]]
        flip[wrong[:, 0]] = True
    return flip, len(ids)


def overlapping_boxes(low: np.ndarray, high: np.ndarray) -> np.ndarray:
    """Return all index pairs (i < j) whose boxes overlap, using a tree over a Z-order."""
    n = len(low)
    span = np.maximum((high.max(axis=0) - low.min(axis=0)), 1e-300)
    cell = ((((low + high) / 2 - low.min(axis=0)) / span) * 1023).astype(np.int64)
    code = np.zeros(n, dtype=np.int64)
    for bit in range(10):
        for axis in range(3):
            code |= ((cell[:, axis] >> bit) & 1) << (3 * bit + axis)
    order = np.argsort(code, kind="stable")

    depth = max(int(np.ceil(np.log2(n))), 0) if n > 1 else 0
    pad = (1 << depth) - n
    lows = [np.vstack([low[order], np.full((pad, 3), np.inf)])]
    highs = [np.vstack([high[order], np.full((pad, 3), -np.inf)])]
    for _ in range(depth):
        lows.append(lows[-1].reshape(-1, 2, 3).min(axis=1))
        highs.append(highs[-1].reshape(-1, 2, 3).max(axis=1))

    a = b = np.zeros(1, dtype=np.int64)
    for level in range(depth - 1, -1, -1):
        same = a == b
        # Children of (a, b): (0,0), (0,1), (1,1), plus (1,0) when a and b differ.
        first = np.concatenate([2 * a, 2 * a, 2 * a + 1, 2 * a[~same] + 1])
        second = np.concatenate([2 * b, 2 * b + 1, 2 * b + 1, 2 * b[~same]])
        lo, hi = lows[level], highs[level]
        hit = ((lo[first] <= hi[second]) & (lo[second] <= hi[first])).all(axis=1)
        a, b = first[hit], second[hit]
    keep = a != b
    pairs = np.column_stack([order[a[keep]], order[b[keep]]])
    pairs.sort(axis=1)
    return pairs


def _edges_pierce(p: np.ndarray, q: np.ndarray, noise: float) -> np.ndarray:
    """For triangle pairs, tell whether an edge of `p` passes through triangle `q`."""
    a, ab, ac = q[:, 0], q[:, 1] - q[:, 0], q[:, 2] - q[:, 0]
    normal = np.cross(ab, ac)
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    height = np.einsum("kij,kj->ki", p - a[:, None], normal)
    hit = np.zeros(len(p), dtype=bool)
    for i in range(3):
        j = (i + 1) % 3
        h0, h1 = height[:, i], height[:, j]
        k = np.flatnonzero((h0 * h1 < 0) & (np.minimum(abs(h0), abs(h1)) > noise))
        x = p[k, i] + (p[k, j] - p[k, i]) * (h0[k] / (h0[k] - h1[k]))[:, None]
        inside = np.ones(len(k), dtype=bool)
        for c in range(3):
            side = np.cross(q[k, (c + 1) % 3] - q[k, c], x - q[k, c])
            inside &= np.einsum("ij,ij->i", side, normal[k]) >= 0
        hit[k[inside]] = True
    return hit


def find_self_intersections(v: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Return pairs of triangles that cross. Overlaps within one plane are not found."""
    good = np.flatnonzero(~zero_area(v, t))
    if len(good) < 2:
        return np.empty((0, 2), dtype=np.int64)
    corners = v[t[good]]
    pairs = overlapping_boxes(corners.min(axis=1), corners.max(axis=1))
    noise = NOISE * np.abs(v).max()
    found = []
    for start in range(0, len(pairs), 500_000):
        part = pairs[start : start + 500_000]
        p, q = corners[part[:, 0]], corners[part[:, 1]]
        found.append(part[_edges_pierce(p, q, noise) | _edges_pierce(q, p, noise)])
    return good[np.concatenate(found)] if found else np.empty((0, 2), dtype=np.int64)


def find_duplicates(v: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Mark every triangle after the first that has the same three corner positions."""
    _, vertex = np.unique(v, axis=0, return_inverse=True)
    _, first = np.unique(np.sort(vertex.ravel()[t], axis=1), axis=0, return_index=True)
    duplicate = np.ones(len(t), dtype=bool)
    duplicate[first] = False
    return duplicate


def check_mesh(vertices: np.ndarray, triangles: np.ndarray) -> MeshReport:
    """Check a mesh as Moris will see it, with single-precision coordinates."""
    v = np.asarray(vertices, dtype=np.float32).astype(float)
    t = np.asarray(triangles, dtype=np.int64)
    if not len(t):
        raise ValueError("the mesh has no faces")
    if not np.isfinite(v).all():
        raise ValueError("the mesh has coordinates that are not finite numbers")
    edges = build_edges(t)
    flipped, shells = find_flipped(v, t, edges)
    centers = v[t].mean(axis=1)
    middles = v[edges.ends].mean(axis=1)
    crossing = find_self_intersections(v, t)
    where = {
        "open_edges": middles[edges.count == 1],
        "non_manifold_edges": middles[edges.count > 2],
        "zero_area_triangles": centers[zero_area(v, t)],
        "duplicate_triangles": centers[find_duplicates(v, t)],
        "flipped_triangles": centers[flipped],
        "self_intersections": centers[crossing[:, 0]],
    }
    used = v[np.unique(t)]
    return MeshReport(
        vertices=len(used),
        triangles=len(t),
        shells=shells,
        volume=signed_volume(v, t),
        bounds=[used.min(axis=0).tolist(), used.max(axis=0).tolist()],
        counts={k: len(p) for k, p in where.items()},
        locations={k: p[:SAMPLES].tolist() for k, p in where.items() if len(p)},
    )
