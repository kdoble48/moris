"""Extrude or revolve a profile into a closed triangle mesh.

Triangles face outward and remember which part of the sketch made them, so that
loads can be placed on "the face made by line base" after a dimension changes.
"""

import math
from dataclasses import dataclass, field

import manifold3d
import numpy as np

from .errors import ProfileError, SketchError
from .profile import Profile, arc_steps


@dataclass
class Placement:
    """Where the sketch plane sits in space. `normal` is the extrude direction."""

    origin: tuple[float, float, float] = (0.0, 0.0, 0.0)
    x_axis: tuple[float, float, float] = (1.0, 0.0, 0.0)
    normal: tuple[float, float, float] = (0.0, 0.0, 1.0)

    def matrix(self) -> np.ndarray:
        """Columns are the sketch x, sketch y and normal directions."""
        normal = np.array(self.normal, dtype=float)
        x_axis = np.array(self.x_axis, dtype=float)
        if normal.shape != (3,) or x_axis.shape != (3,) or len(self.origin) != 3:
            raise SketchError("A placement needs three numbers for origin, x_axis and normal.")
        if not np.linalg.norm(normal) > 0 or not np.linalg.norm(x_axis) > 0:
            raise SketchError("The placement's normal and x_axis must not be zero.")
        normal /= np.linalg.norm(normal)
        x_axis /= np.linalg.norm(x_axis)
        x_axis = x_axis - normal * (x_axis @ normal)
        if np.linalg.norm(x_axis) < 1e-6:
            raise SketchError("The placement's x_axis must not point along its normal.")
        x_axis /= np.linalg.norm(x_axis)
        return np.column_stack((x_axis, np.cross(normal, x_axis), normal))


@dataclass
class Mesh:
    vertices: np.ndarray
    triangles: np.ndarray  # Zero-based.
    faces: dict[str, list[int]] = field(default_factory=dict)  # Sketch part to triangles.
    exact_volume: float = 0.0  # With true arcs, before they became chords.

    @property
    def volume(self) -> float:
        a, b, c = (self.vertices[self.triangles[:, i]] for i in range(3))
        return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)

    def open_edges(self) -> int:
        """Edges not shared by exactly two oppositely directed triangles."""
        count: dict[tuple[int, int], int] = {}
        for triangle in self.triangles.tolist():
            for i in range(3):
                edge = (triangle[i], triangle[(i + 1) % 3])
                count[edge] = count.get(edge, 0) + 1
        return sum(n != 1 or count.get((b, a)) != 1 for (a, b), n in count.items())


def _triangulate(profile: Profile) -> np.ndarray:
    triangles = manifold3d.triangulate([loop.points for loop in profile.loops])
    return np.asarray(triangles, dtype=int)


def _edges(profile: Profile):
    """Yield (from vertex, to vertex, entity id) around every loop."""
    offset = 0
    for loop in profile.loops:
        count = len(loop.points)
        for i in range(count):
            yield offset + i, offset + (i + 1) % count, loop.edges[i]
        offset += count


def _finish(points, triangles, names, placement: Placement, exact: float) -> Mesh:
    vertices = np.asarray(points) @ placement.matrix().T + np.array(placement.origin, dtype=float)
    faces: dict[str, list[int]] = {}
    for i, name in enumerate(names):
        faces.setdefault(name, []).append(i)
    mesh = Mesh(vertices, np.asarray(triangles, dtype=int), faces, exact)
    if mesh.open_edges() or mesh.volume <= 0:
        raise SketchError("The solid did not come out watertight. This is a bug in moris_cad.")
    return mesh


def extrude(
    profile: Profile, height: float, placement: Placement | None = None, symmetric: bool = False
) -> Mesh:
    """Push the profile along the sketch normal, or half each way if `symmetric`.

    The flat ends are the faces 'cap:start' and 'cap:end'. The others are named
    after the sketch entity that made them.
    """
    if not math.isfinite(height) or height <= 0:
        raise SketchError("The extrude height must be a positive number.")
    flat = np.vstack([loop.points for loop in profile.loops])
    count = len(flat)
    low = -height / 2 if symmetric else 0.0
    points = np.vstack(
        [np.column_stack((flat, np.full(count, z))) for z in (low, low + height)]
    )
    caps = _triangulate(profile)
    triangles = [*caps[:, ::-1].tolist(), *(caps + count).tolist()]
    names = ["cap:start"] * len(caps) + ["cap:end"] * len(caps)
    for a, b, name in _edges(profile):
        triangles += [[a, b, b + count], [a, b + count, a + count]]
        names += [name, name]
    return _finish(points, triangles, names, placement or Placement(), profile.area * height)


def revolve(
    profile: Profile,
    axis_point: tuple[float, float],
    axis_direction: tuple[float, float],
    angle: float = 360.0,
    placement: Placement | None = None,
    tolerance: float | None = None,
) -> Mesh:
    """Turn the profile around a line in the sketch plane, by `angle` degrees.

    The profile may touch the axis along an edge but must not cross it.
    """
    if not math.isfinite(angle) or not 0 < angle <= 360:
        raise SketchError("The revolve angle must be above 0 and at most 360 degrees.")
    along = np.array(axis_direction, dtype=float)
    if not np.linalg.norm(along) > 0:
        raise SketchError("The revolve axis has no direction.")
    along /= np.linalg.norm(along)
    out = np.array([along[1], -along[0]])
    base = np.array(axis_point, dtype=float)
    flat = np.vstack([loop.points for loop in profile.loops])
    radii = (flat - base) @ out
    size = float(np.ptp(flat, axis=0).max())
    if radii.sum() < 0:
        out, radii = -out, -radii
    if radii.min() < -1e-7 * size:
        raise ProfileError("The outline crosses the revolve axis. Keep it on one side.")
    on_axis = radii <= 1e-7 * size
    radii[on_axis] = 0.0
    heights = (flat - base) @ along

    sweep = math.radians(angle)
    full = angle == 360
    if tolerance is None:
        tolerance = size / 1000
    steps = max(arc_steps(float(radii.max()), sweep, tolerance), 3)
    edges = list(_edges(profile))
    if full:
        # An axis corner between two off-axis edges would pinch the solid to a point.
        beside: dict[int, int] = {}
        for a, b, _ in edges:
            if on_axis[a] and on_axis[b]:
                beside[a] = beside.get(a, 0) + 1
                beside[b] = beside.get(b, 0) + 1
        if any(on_axis[i] and not beside.get(i) for i in range(len(flat))):
            raise ProfileError(
                "The outline touches the revolve axis at a single point, which would pinch "
                "the solid. Move it off the axis or give it an edge on the axis."
            )

    # Ring 0 is the sketch plane itself. Points on the axis exist only once.
    rings = steps if full else steps + 1
    index = np.empty((rings, len(flat)), dtype=int)
    points: list[np.ndarray] = []
    normal = np.array([0.0, 0.0, 1.0])
    for ring in range(rings):
        turn = sweep * ring / steps
        spoke = np.append(out, 0) * math.cos(turn) + normal * math.sin(turn)
        for i in range(len(flat)):
            if on_axis[i] and ring:
                index[ring, i] = index[0, i]
                continue
            index[ring, i] = len(points)
            points.append(np.append(base + along * heights[i], 0) + spoke * radii[i])

    triangles, names = [], []
    for ring in range(steps):
        here, there = index[ring], index[(ring + 1) % rings]
        for a, b, name in edges:
            if not on_axis[a]:
                triangles.append([here[a], here[b], there[a]])
                names.append(name)
            if not on_axis[b]:
                triangles.append([here[b], there[b], there[a]])
                names.append(name)
    if not full:
        caps = _triangulate(profile)
        triangles += index[0][caps[:, ::-1]].tolist() + index[-1][caps].tolist()
        names += ["cap:start"] * len(caps) + ["cap:end"] * len(caps)
    exact = profile.area * sweep * abs(float((np.array(profile.centroid) - base) @ out))
    return _finish(points, triangles, names, placement or Placement(), exact)
