"""Closed outlines of a solved sketch, with exact areas and straight-line versions."""

import math
from dataclasses import dataclass, field

import numpy as np

from .errors import ProfileError
from .model import Entity, Sketch


@dataclass
class Segment:
    """One line or arc of a loop, in the direction the loop is walked."""

    entity: str
    start: np.ndarray
    end: np.ndarray
    center: np.ndarray | None = None
    sweep: float = 0.0  # Signed angle in radians, positive counter-clockwise.

    def reversed(self) -> "Segment":
        return Segment(self.entity, self.end, self.start, self.center, -self.sweep)

    @property
    def radius(self) -> float:
        return float(np.linalg.norm(self.start - self.center))

    def heading(self, at_end: bool) -> np.ndarray:
        """Unit direction of travel at one end."""
        if self.center is None:
            along = self.end - self.start
        else:
            x, y = (self.end if at_end else self.start) - self.center
            along = np.array([-y, x]) * math.copysign(1, self.sweep)
        return along / np.linalg.norm(along)

    def points(self, tolerance: float) -> np.ndarray:
        """Points from start up to, but not including, end."""
        if self.center is None:
            return self.start[None, :]
        count = arc_steps(self.radius, abs(self.sweep), tolerance)
        first = math.atan2(*(self.start - self.center)[::-1])
        angles = first + self.sweep * np.arange(count) / count
        points = self.center + self.radius * np.column_stack((np.cos(angles), np.sin(angles)))
        points[0] = self.start
        return points

    def moments(self) -> np.ndarray:
        """This segment's share of (area, integral of x, integral of y)."""
        (x0, y0), (x1, y1) = self.start, self.end
        if self.center is None:
            cross = x0 * y1 - x1 * y0
            return np.array([cross / 2, cross * (x0 + x1) / 6, cross * (y0 + y1) / 6])
        # Green's theorem on the arc, with u the angle: x = cx + r cos u, y = cy + r sin u.
        cx, cy = self.center
        r = self.radius
        a = math.atan2(y0 - cy, x0 - cx)
        b = a + self.sweep
        sin, cos = math.sin, math.cos
        c1, s1 = sin(b) - sin(a), cos(a) - cos(b)
        c2 = self.sweep / 2 + (sin(2 * b) - sin(2 * a)) / 4
        s2 = self.sweep / 2 - (sin(2 * b) - sin(2 * a)) / 4
        c3 = c1 - (sin(b) ** 3 - sin(a) ** 3) / 3
        s3 = s1 - (cos(a) ** 3 - cos(b) ** 3) / 3
        area = r / 2 * (cx * c1 + cy * s1 + r * self.sweep)
        moment_x = r / 2 * (cx * cx * c1 + 2 * cx * r * c2 + r * r * c3)
        moment_y = r / 2 * (cy * cy * s1 + 2 * cy * r * s2 + r * r * s3)
        return np.array([area, moment_x, moment_y])


@dataclass
class Polygon:
    """A loop as straight edges. `edges[i]` names the entity behind edge i to i+1."""

    points: np.ndarray
    edges: list[str]

    @property
    def area(self) -> float:
        x, y = self.points.T
        return float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y) / 2)

    def reversed(self) -> "Polygon":
        return Polygon(self.points[::-1], (self.edges[:-1][::-1] + self.edges[-1:]))


@dataclass
class Profile:
    """Material between counter-clockwise outer loops and clockwise holes."""

    loops: list[Polygon]
    area: float  # Exact, with true arcs.
    centroid: tuple[float, float]  # Exact, with true arcs.
    outer_count: int = field(default=1)

    @property
    def polygon_area(self) -> float:
        return sum(loop.area for loop in self.loops)


def arc_steps(radius: float, angle: float, tolerance: float) -> int:
    """Chords needed so that none strays more than `tolerance` from the arc."""
    ratio = min(max(tolerance / radius, 1e-9), 1.0)
    largest = min(2 * math.acos(1 - ratio), math.pi / 4)
    return max(int(math.ceil(angle / largest - 1e-9)), 1)


def drawing_size(sketch: Sketch) -> float:
    low, high = [], []
    for point in sketch.points.values():
        low.append(point)
        high.append(point)
    for entity in sketch.entities.values():
        if entity.kind == "circle":
            x, y = sketch.points[entity.points[0]]
            low.append((x - entity.radius, y - entity.radius))
            high.append((x + entity.radius, y + entity.radius))
    return float((np.max(high, axis=0) - np.min(low, axis=0)).max())


def build_profile(sketch: Sketch, tolerance: float | None = None) -> Profile:
    """Trace the outlines of a solved sketch.

    `tolerance` is the largest gap allowed between an arc and its chords. The
    default is one thousandth of the sketch size.
    """
    size = drawing_size(sketch)
    if tolerance is None:
        tolerance = size / 1000
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ProfileError("The tolerance must be a positive number.")

    loops = _trace(sketch, size * 1e-7)
    if not loops:
        raise ProfileError("The sketch has no outline: every entity is construction geometry.")
    polygons, moments = [], []
    for loop in loops:
        _check_folds(loop)
    for loop in loops:
        points = [segment.points(tolerance) for segment in loop]
        edges = [s.entity for s, part in zip(loop, points) for _ in part]
        polygon = Polygon(np.vstack(points), edges)
        if len(polygon.points) < 3:
            raise ProfileError(f"The outline through '{loop[0].entity}' encloses no area.")
        _check_crossings([polygon], size * 1e-9)
        exact = sum(segment.moments() for segment in loop)
        if exact[0] < 0:
            polygon, exact = polygon.reversed(), -exact
        polygons.append(polygon)
        moments.append(exact)
    _check_crossings(polygons, size * 1e-9)

    total, outer = np.zeros(3), 0
    for i, polygon in enumerate(polygons):
        depth = sum(
            _inside(other.points, polygon.points[0]) for j, other in enumerate(polygons) if j != i
        )
        if depth % 2:
            polygons[i] = polygon.reversed()
            total -= moments[i]
        else:
            outer += 1
            total += moments[i]
    return Profile(
        polygons, float(total[0]), (float(total[1] / total[0]), float(total[2] / total[0])), outer
    )


def _check_folds(loop: list[Segment]) -> None:
    """Reject joints where the outline doubles back, leaving a spike of no width."""
    for before, after in zip(loop, loop[1:] + loop[:1]):
        a, b = before.heading(at_end=True), after.heading(at_end=False)
        if a @ b < 0 and abs(a[0] * b[1] - a[1] * b[0]) < 1e-6:
            raise ProfileError(
                f"The outline folds back on itself where '{before.entity}' meets "
                f"'{after.entity}'. A radius may be too large for the lines next to it."
            )


def _trace(sketch: Sketch, near: float) -> list[list[Segment]]:
    loops: list[list[Segment]] = []
    open_segments: list[tuple[Segment, int, int]] = []
    places: list[np.ndarray] = []
    names: list[str] = []

    def place(name: str) -> int:
        """Points that coincide count as one corner."""
        point = np.array(sketch.points[name])
        for i, other in enumerate(places):
            if np.linalg.norm(point - other) <= near:
                return i
        places.append(point)
        names.append(name)
        return len(places) - 1

    for entity in sketch.entities.values():
        if entity.construction:
            continue
        if entity.kind == "circle":
            center = np.array(sketch.points[entity.points[0]])
            start = center + np.array([entity.radius, 0.0])
            loops.append([Segment(entity.id, start, start, center, 2 * math.pi)])
            continue
        a, b = place(entity.points[-2]), place(entity.points[-1])
        open_segments.append((_segment(sketch, entity, places[a], places[b]), a, b))

    at: dict[int, list[int]] = {}
    for i, (_, a, b) in enumerate(open_segments):
        at.setdefault(a, []).append(i)
        at.setdefault(b, []).append(i)
    loose = [names[corner] for corner, used in at.items() if len(used) == 1]
    if loose:
        listed = " and ".join(f"'{name}'" for name in loose)
        raise ProfileError(
            f"The outline is open at {listed}. Join the ends with a shared point or a "
            "'coincident' constraint, or mark guide lines as construction."
        )
    for corner, used in at.items():
        if len(used) > 2:
            listed = ", ".join(f"'{open_segments[i][0].entity}'" for i in used)
            raise ProfileError(
                f"More than two lines or arcs meet at '{names[corner]}': {listed}. "
                "An outline cannot branch. Mark guide lines as construction."
            )

    left = set(range(len(open_segments)))
    while left:
        first = min(left)
        segment, begin, corner = open_segments[first]
        left.discard(first)
        loop = [segment]
        while corner != begin:
            i = next(i for i in at[corner] if i in left)
            left.discard(i)
            segment, a, b = open_segments[i]
            loop.append(segment if a == corner else segment.reversed())
            corner = b if a == corner else a
        loops.append(loop)
    return loops


def _segment(sketch: Sketch, entity: Entity, start: np.ndarray, end: np.ndarray) -> Segment:
    if entity.kind == "line":
        return Segment(entity.id, start, end)
    center = np.array(sketch.points[entity.points[0]])
    a = math.atan2(*(start - center)[::-1])
    b = math.atan2(*(end - center)[::-1])
    return Segment(entity.id, start, end, center, (b - a) % (2 * math.pi) or 2 * math.pi)


def _inside(polygon: np.ndarray, point: np.ndarray) -> bool:
    x, y = polygon.T
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    crosses = (y > point[1]) != (y2 > point[1])
    with np.errstate(all="ignore"):
        at = x + (point[1] - y) * (x2 - x) / (y2 - y)
    return bool(np.count_nonzero(crosses & (point[0] < at)) % 2)


def _check_crossings(polygons: list[Polygon], near: float) -> None:
    """Reject outlines that cross, touch or overlap, themselves or each other."""
    starts = np.vstack([p.points for p in polygons])
    ends = np.vstack([np.roll(p.points, -1, axis=0) for p in polygons])
    owners = [name for p in polygons for name in p.edges]
    following = np.concatenate(
        [np.roll(np.arange(len(p.points)), -1) + offset
         for p, offset in zip(polygons, np.cumsum([0] + [len(p.points) for p in polygons]))]
    )
    for i in range(len(starts) - 1):
        others = np.arange(i + 1, len(starts))
        a, b = starts[i], ends[i]
        c, d = starts[others], ends[others]
        # Edges touch if either end of one lies on the other, or if they cross.
        gap = np.minimum.reduce(
            [_to_edge(c, a, b), _to_edge(d, a, b), _to_edge(a, c, d), _to_edge(b, c, d)]
        )
        cross = (_side(a, b, c) * _side(a, b, d) < 0) & (_side(c, d, a) * _side(c, d, b) < 0)
        bad = cross | (gap <= near)
        for k in np.flatnonzero(bad):
            j = others[k]
            if j == following[i]:
                neighbor = _to_edge(ends[j][None], a, b)[0] <= near or (
                    _to_edge(a[None], starts[j], ends[j])[0] <= near
                )
            elif i == following[j]:
                neighbor = _to_edge(starts[j][None], a, b)[0] <= near or (
                    _to_edge(b[None], starts[j], ends[j])[0] <= near
                )
            else:
                neighbor = True
            if neighbor:
                x, y = (a + b) / 2
                same = owners[i] == owners[j]
                what = f"'{owners[i]}' crosses itself" if same else (
                    f"'{owners[i]}' and '{owners[j]}' cross or touch"
                )
                raise ProfileError(f"{what} near ({x:.6g}, {y:.6g}).")


def _side(start: np.ndarray, end: np.ndarray, point: np.ndarray) -> np.ndarray:
    along, to = end - start, point - start
    return along[..., 0] * to[..., 1] - along[..., 1] * to[..., 0]


def _to_edge(point: np.ndarray, start: np.ndarray, end: np.ndarray) -> np.ndarray:
    along = end - start
    length = np.maximum((along * along).sum(axis=-1), 1e-300)
    t = np.clip(((point - start) * along).sum(axis=-1) / length, 0, 1)
    return np.linalg.norm(point - start - t[..., None] * along, axis=-1)
