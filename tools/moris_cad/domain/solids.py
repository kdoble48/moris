"""Solids as Moris sees them, with the two queries this package needs.

``Lattice crossings``: where grid lines hit a surface. They give the sign of every node (by parity)
and show grid edges that a surface crosses twice.

``Line crossings``: where arbitrary lines hit a surface. They give wall thickness and gaps.

Spheres and planes stay analytic, because Moris has both as built-in fields. Every other kind is a
closed triangle mesh, because that is how it reaches the mesh generator.
"""

from __future__ import annotations

import numpy as np

SEGMENTS = 96  # facets around a full turn; an inscribed 96-gon is 0.05 % of the radius off
_CHUNK = 4_000_000


def _unit(vector) -> np.ndarray:
    vector = np.asarray(vector, float)
    length = np.linalg.norm(vector)
    if vector.shape != (3,) or not np.isfinite(length) or length == 0.0:
        raise ValueError(f"expected a non-zero 3D direction, got {vector.tolist()}")
    return vector / length


class Mesh:
    """A closed triangle mesh. Signs come from parity, so facet orientation does not matter."""

    native = False  # Moris reads it from an object file

    def __init__(self, vertices, faces):
        self.vertices = np.asarray(vertices, float).reshape(-1, 3)
        self.faces = np.asarray(faces, int).reshape(-1, 3)
        if len(self.faces) == 0:
            raise ValueError("the mesh has no faces")
        if self.faces.min() < 0 or self.faces.max() >= len(self.vertices):
            raise ValueError("a face refers to a vertex that does not exist")
        if not np.isfinite(self.vertices).all():
            raise ValueError("a vertex coordinate is not finite")
        self.triangles = self.vertices[self.faces]
        cross = np.cross(
            self.triangles[:, 1] - self.triangles[:, 0], self.triangles[:, 2] - self.triangles[:, 0]
        )
        double_area = np.linalg.norm(cross, axis=1)
        self.areas = 0.5 * double_area
        self.normals = cross / np.where(double_area > 0.0, double_area, 1.0)[:, None]
        used = self.vertices[np.unique(self.faces)]
        self.bounds = np.array([used.min(axis=0), used.max(axis=0)])
        self.area = float(self.areas.sum())

    # -- topology ---------------------------------------------------------------------------------

    def _edges(self):
        """Welded edges: (triangle ids sorted by edge, start of each edge, triangles per edge, length)."""
        points, welded = np.unique(self.vertices, axis=0, return_inverse=True)
        faces = welded.reshape(-1)[self.faces]
        edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
        owner = np.tile(np.arange(len(faces)), 3)
        order = np.lexsort((edges[:, 1], edges[:, 0]))
        edges, owner = edges[order], owner[order]
        start = np.flatnonzero(np.r_[True, np.any(edges[1:] != edges[:-1], axis=1)])
        ends = points[edges[start]]
        length = np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1)
        return owner, start, np.diff(np.r_[start, len(edges)]), length

    def open_edges(self) -> int:
        """Edges with an odd number of triangles. Any such edge makes inside/outside unreliable."""
        return int(np.count_nonzero(self._edges()[2] % 2))

    def min_radius(self, sharp_angle=np.radians(40.0)) -> float:
        """Smallest radius of curvature that the facets describe; infinite if all edges are sharp or flat."""
        owner, start, count, length = self._edges()
        start, length = start[count == 2], length[count == 2]
        first, second = owner[start], owner[start + 1]
        dots = np.abs(np.einsum("ij,ij->i", self.normals[first], self.normals[second]))
        angle = np.arccos(np.clip(dots, 0.0, 1.0))
        smooth = (angle > np.radians(0.5)) & (angle < sharp_angle)
        if not smooth.any():
            return float("inf")
        first, second, angle = first[smooth], second[smooth], angle[smooth]
        width = (self.areas[first] + self.areas[second]) / length[smooth]  # mean of both facet heights
        radius = width / (2.0 * np.sin(0.5 * angle))
        return float(np.percentile(radius, 1.0))

    def flat_faces(self) -> list[list[tuple[float, float]]]:
        """Per axis, (coordinate, area) of every facet perpendicular to that axis."""
        result = []
        for axis in range(3):
            facing = (np.abs(self.normals[:, axis]) > 1.0 - 1e-9) & (self.areas > 0.0)
            result.append(
                list(zip(self.triangles[facing, 0, axis].tolist(), self.areas[facing].tolist()))
            )
        return result

    def samples(self, count, rng):
        """Points on the surface with normals: one per triangle, or a random mix for large meshes."""
        usable = np.flatnonzero(self.areas > 0.0)
        by_area = rng.choice(usable, count // 2, p=self.areas[usable] / self.areas[usable].sum())
        rest = count - len(by_area)
        by_facet = usable if len(usable) <= rest else rng.choice(usable, rest, replace=False)
        chosen = np.concatenate([by_area, by_facet])
        weights = rng.dirichlet((2.0, 2.0, 2.0), len(chosen))
        return np.einsum("ij,ijk->ik", weights, self.triangles[chosen]), self.normals[chosen]

    # -- crossings --------------------------------------------------------------------------------

    def lattice_crossings(self, axis, u, v):
        """Crossings with lines along ``axis`` through every (u, v), the next two axes in cyclic order.

        Each projected edge is evaluated from the same end point for both of its triangles, so a line
        through an edge or a vertex is still counted once, not twice or never.
        """
        ku, kv = (axis + 1) % 3, (axis + 2) % 3
        tri = self.triangles
        low, high = tri.min(axis=1), tri.max(axis=1)
        u0, u1 = np.searchsorted(u, low[:, ku], "left"), np.searchsorted(u, high[:, ku], "right")
        v0, v1 = np.searchsorted(v, low[:, kv], "left"), np.searchsorted(v, high[:, kv], "right")
        nu, nv = u1 - u0, v1 - v0
        pairs = nu * nv
        hit = np.flatnonzero(pairs)
        out = []
        begin = 0
        cumulative = np.cumsum(pairs[hit])
        while begin < len(hit):
            done = cumulative[begin - 1] if begin else 0
            end = max(begin + 1, int(np.searchsorted(cumulative, done + _CHUNK, "right")))
            ids = hit[begin:end]
            begin = end
            owner = np.repeat(ids, pairs[ids])
            local = np.arange(len(owner)) - np.repeat(np.cumsum(pairs[ids]) - pairs[ids], pairs[ids])
            iu, iv = u0[owner] + local // nv[owner], v0[owner] + local % nv[owner]
            pu, pv = u[iu], v[iv]
            inside = np.zeros(len(owner), bool)
            for i, j in ((0, 1), (1, 2), (2, 0)):
                a, b = tri[ids, i][:, [ku, kv]], tri[ids, j][:, [ku, kv]]
                swap = (a[:, 1] > b[:, 1]) | ((a[:, 1] == b[:, 1]) & (a[:, 0] > b[:, 0]))
                a, b = np.where(swap[:, None], b, a), np.where(swap[:, None], a, b)
                rise = np.where(b[:, 1] > a[:, 1], b[:, 1] - a[:, 1], 1.0)
                slope = (b[:, 0] - a[:, 0]) / rise
                a, bv, slope = (np.repeat(x, pairs[ids], axis=0) for x in (a, b[:, 1], slope))
                inside ^= (a[:, 1] <= pv) & (pv < bv) & (pu < a[:, 0] + (pv - a[:, 1]) * slope)
            owner, iu, iv, pu, pv = (x[inside] for x in (owner, iu, iv, pu, pv))
            normal, corner = self.normals[owner], tri[owner, 0]
            steep = np.where(normal[:, axis] == 0.0, 1.0, normal[:, axis])
            t = corner[:, axis] - (
                (pu - corner[:, ku]) * normal[:, ku] + (pv - corner[:, kv]) * normal[:, kv]
            ) / steep
            out.append((iu, iv, np.clip(t, low[owner, axis], high[owner, axis])))
        if not out:
            return np.empty(0, int), np.empty(0, int), np.empty(0)
        return tuple(np.concatenate(part) for part in zip(*out))

    def starts_inside(self, axis, u, v) -> np.ndarray:
        """Whether lattice lines are inside the solid at minus infinity."""
        return np.zeros((len(u), len(v)), bool)

    def line_crossings(self, origins, directions):
        """For each line: (sorted t, |cos| between the line and the surface normal, inside at +infinity)."""
        a = self.triangles[:, 0]
        e1, e2 = self.triangles[:, 1] - a, self.triangles[:, 2] - a
        step = max(1, _CHUNK // (4 * len(a)))
        lines = []
        for begin in range(0, len(origins), step):
            o, d = origins[begin : begin + step, None], directions[begin : begin + step, None]
            p = np.cross(d, e2[None])
            det = np.einsum("ijk,jk->ij", p, e1)
            with np.errstate(divide="ignore", invalid="ignore"):
                s = o - a[None]
                bu = np.einsum("ijk,ijk->ij", s, p) / det
                q = np.cross(s, e1[None])
                bv = np.einsum("ijk,ijk->ij", np.broadcast_to(d, q.shape), q) / det
                t = np.einsum("ijk,jk->ij", q, e2) / det
                hit = (bu >= 0.0) & (bv >= 0.0) & (bu + bv <= 1.0) & (det != 0.0)
            for k in range(hit.shape[0]):
                ids = np.flatnonzero(hit[k])
                order = np.argsort(t[k, ids])
                ids = ids[order]
                lines.append((t[k, ids], np.abs(self.normals[ids] @ directions[begin + k]), False))
        return lines


class Sphere:
    """An analytic sphere: distance minus radius, as in Moris."""

    native = True

    def __init__(self, center, radius):
        self.center, self.radius = np.asarray(center, float), float(radius)
        if self.center.shape != (3,) or not self.radius > 0.0:
            raise ValueError("a sphere needs a 3D center and a positive radius")
        self.bounds = np.array([self.center - self.radius, self.center + self.radius])
        self.area = 4.0 * np.pi * self.radius**2

    def open_edges(self) -> int:
        return 0

    def min_radius(self) -> float:
        return self.radius

    def flat_faces(self):
        return [[], [], []]

    def samples(self, count, rng):
        normals = rng.normal(size=(count, 3))
        normals /= np.linalg.norm(normals, axis=1)[:, None]
        return self.center + self.radius * normals, normals

    def lattice_crossings(self, axis, u, v):
        ku, kv = (axis + 1) % 3, (axis + 2) % 3
        rest = (
            self.radius**2 - (u[:, None] - self.center[ku]) ** 2 - (v[None, :] - self.center[kv]) ** 2
        )
        iu, iv = np.nonzero(rest > 0.0)
        half = np.sqrt(rest[iu, iv])
        middle = self.center[axis]
        return np.tile(iu, 2), np.tile(iv, 2), np.concatenate([middle - half, middle + half])

    starts_inside = Mesh.starts_inside

    def line_crossings(self, origins, directions):
        lines = []
        for o, d in zip(origins - self.center, directions):
            b = o @ d
            rest = b * b - o @ o + self.radius**2
            t = np.array([-b - np.sqrt(rest), -b + np.sqrt(rest)]) if rest > 0.0 else np.empty(0)
            lines.append((t, np.abs((o + t[:, None] * d) @ d) / self.radius, False))
        return lines


class Plane:
    """A half space. ``axis`` is the outward normal: Moris is negative (inside) behind the plane."""

    native = True

    def __init__(self, center, axis):
        self.center, self.normal = np.asarray(center, float), _unit(axis)
        self.bounds = np.array([[-np.inf] * 3, [np.inf] * 3])
        for k in range(3):
            if abs(self.normal[k]) > 1.0 - 1e-12:
                self.bounds[1 if self.normal[k] > 0 else 0, k] = self.center[k]
        self.area = 0.0  # unbounded; the counted cells include it, the quick estimate does not

    def open_edges(self) -> int:
        return 0

    def min_radius(self) -> float:
        return float("inf")

    def flat_faces(self):
        aligned = np.abs(self.normal) > 1.0 - 1e-9
        return [[(float(self.center[k]), np.inf)] if aligned[k] else [] for k in range(3)]

    def samples(self, count, rng):
        return np.empty((0, 3)), np.empty((0, 3))

    def lattice_crossings(self, axis, u, v):
        ku, kv = (axis + 1) % 3, (axis + 2) % 3
        if self.normal[axis] == 0.0:
            return np.empty(0, int), np.empty(0, int), np.empty(0)
        iu, iv = (x.ravel() for x in np.indices((len(u), len(v))))
        t = self.center[axis] - (
            (u[iu] - self.center[ku]) * self.normal[ku] + (v[iv] - self.center[kv]) * self.normal[kv]
        ) / self.normal[axis]
        return iu, iv, t

    def starts_inside(self, axis, u, v):
        if self.normal[axis] != 0.0:
            return np.full((len(u), len(v)), self.normal[axis] > 0.0)
        ku, kv = (axis + 1) % 3, (axis + 2) % 3
        side = (u[:, None] - self.center[ku]) * self.normal[ku]
        return side + (v[None, :] - self.center[kv]) * self.normal[kv] < 0.0

    def line_crossings(self, origins, directions):
        lines = []
        for o, d in zip(origins, directions):
            slope, height = self.normal @ d, self.normal @ (o - self.center)
            if abs(slope) < 1e-14:
                lines.append((np.empty(0), np.empty(0), bool(height < 0.0)))
            else:
                lines.append((np.array([-height / slope]), np.array([abs(slope)]), bool(slope < 0.0)))
        return lines


# -- primitives as meshes ------------------------------------------------------------------------


def _frame(axis) -> np.ndarray:
    """Rows are two perpendicular directions and the axis; coordinate axes give an unrotated frame."""
    w = _unit(axis)
    helper = np.eye(3)[(int(np.argmax(np.abs(w))) + 1) % 3]
    u = helper - (helper @ w) * w
    u /= np.linalg.norm(u)
    return np.array([u, np.cross(w, u), w])


def _revolve(profile, center, axis, segments, closed=False) -> Mesh:
    """Turn (radius, height) points around ``axis``. Radius 0 becomes a single pole vertex."""
    turn = 2.0 * np.pi * np.arange(segments) / segments
    circle = np.stack([np.cos(turn), np.sin(turn)], axis=1)
    # exact zeros and ones keep facets that should be axis-aligned aligned
    circle[np.abs(circle) < 1e-15] = 0.0
    frame, points, rings = _frame(axis), [], []
    for radius, height in profile:
        begin = len(points)
        if radius == 0.0:
            points.append([0.0, 0.0, height])
            rings.append(np.full(segments, begin))
        else:
            points.extend([radius * c, radius * s, height] for c, s in circle)
            rings.append(begin + np.arange(segments))
    faces = []
    pairs = list(zip(rings, rings[1:])) + ([(rings[-1], rings[0])] if closed else [])
    for low, high in pairs:
        low_next, high_next = np.roll(low, -1), np.roll(high, -1)
        for a, b, c in ((low, low_next, high_next), (low, high_next, high)):
            quad = np.stack([a, b, c], axis=1)
            faces.append(quad[(a != b) & (b != c) & (a != c)])
    return Mesh(np.asarray(center, float) + np.array(points) @ frame, np.concatenate(faces))


def _positive(**values):
    for name, value in values.items():
        if not np.all(np.asarray(value, float) > 0.0):
            raise ValueError(f"{name} must be positive, got {value}")


def box(center, size) -> Mesh:
    """An axis-aligned box; ``size`` holds full lengths."""
    size = np.asarray(size, float)
    _positive(size=size)
    corners = np.array([[x, y, z] for x in (-0.5, 0.5) for y in (-0.5, 0.5) for z in (-0.5, 0.5)])
    faces = [[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5], [0, 4, 5], [0, 5, 1],
             [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]]  # fmt: skip
    return Mesh(np.asarray(center, float) + corners * size, faces)


def cylinder(center, axis, radius, height, segments=SEGMENTS) -> Mesh:
    """``center`` is halfway along the height."""
    _positive(radius=radius, height=height)
    h = 0.5 * height
    return _revolve([(0.0, -h), (radius, -h), (radius, h), (0.0, h)], center, axis, segments)


def cone(center, axis, radius, height, segments=SEGMENTS) -> Mesh:
    """Base at minus half the height, tip at plus half the height along ``axis``."""
    _positive(radius=radius, height=height)
    return _revolve([(0.0, -0.5 * height), (radius, -0.5 * height), (0.0, 0.5 * height)], center, axis, segments)


def capsule(center, axis, radius, height, segments=SEGMENTS) -> Mesh:
    """``height`` includes both round ends."""
    _positive(radius=radius, height=height)
    straight = height - 2.0 * radius
    if straight < 0.0:
        raise ValueError("a capsule needs a height of at least twice its radius")
    angle = np.linspace(-0.5 * np.pi, 0.0, segments // 4 + 1)
    bottom = [(radius * np.cos(a), radius * np.sin(a) - 0.5 * straight) for a in angle]
    bottom[0] = (0.0, -0.5 * height)
    top = [(r, -z) for r, z in reversed(bottom)]
    return _revolve(bottom + (top if straight > 0.0 else top[1:]), center, axis, segments)


def torus(center, axis, major_radius, minor_radius, segments=SEGMENTS) -> Mesh:
    _positive(major_radius=major_radius, minor_radius=minor_radius)
    if minor_radius >= major_radius:
        raise ValueError("a torus needs minor_radius smaller than major_radius")
    angle = 2.0 * np.pi * np.arange(segments) / segments
    ring = [(major_radius + minor_radius * np.cos(a), minor_radius * np.sin(a)) for a in angle]
    return _revolve(ring, center, axis, segments, closed=True)


def ellipsoid(center, size, segments=SEGMENTS) -> Mesh:
    """An axis-aligned ellipsoid; ``size`` holds full lengths."""
    size = np.asarray(size, float)
    _positive(size=size)
    angle = np.linspace(-0.5 * np.pi, 0.5 * np.pi, segments // 2 + 1)
    profile = [(np.cos(a), np.sin(a)) for a in angle]
    profile[0], profile[-1] = (0.0, -1.0), (0.0, 1.0)
    unit = _revolve(profile, (0, 0, 0), (0, 0, 1), segments)
    return Mesh(np.asarray(center, float) + unit.vertices * 0.5 * size, unit.faces)
