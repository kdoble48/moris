"""Turn a sketch into equations that are zero when every constraint holds.

Lengths are divided by the size of the drawing and directions are normalized, so
all equations are dimensionless and one tolerance fits all of them. Derivatives
use the complex step, which is exact to rounding, so the functions below must
stay analytic: no abs() or max() on unknowns.
"""

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from .errors import SketchError
from .model import Constraint, Sketch

STEP = 1e-30


@dataclass
class Equation:
    """One scalar equation. `owner` is a constraint id, or None for arc geometry."""

    owner: str | None
    variables: list[int]
    function: Callable[[np.ndarray], complex]


def _norm(v):
    return np.sqrt(v[0] * v[0] + v[1] * v[1])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def _cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _atan2(y, x):
    """atan2 that also carries the complex step."""
    y, x = complex(y), complex(x)
    slope = (x.real * y.imag - y.real * x.imag) / (x.real**2 + y.real**2)
    return complex(math.atan2(y.real, x.real), slope)


class Equations:
    """The equations of one sketch, with the unknowns in units of its size."""

    def __init__(self, sketch: Sketch):
        self.sketch = sketch
        self.index: dict[str, int] = {}
        start: list[float] = []
        for name, coords in sketch.points.items():
            self.index[name] = len(start)
            start.extend(coords)
        points = np.array(start).reshape(-1, 2)
        if len(points) == 0:
            raise SketchError("The sketch has no points.")
        sizes = [float(np.ptp(points, axis=0).max())]
        for entity in sketch.entities.values():
            if entity.kind == "circle":
                self.index[entity.id] = len(start)
                start.append(entity.radius)
                sizes.append(2 * entity.radius)
        # A fixed frame keeps the unknowns near 1 even for a drawing far from zero.
        self.scale = max(sizes) or 1.0
        self.shift = points.mean(axis=0)
        self.values = {
            c.id: sketch.value_of(c) for c in sketch.constraints.values() if c.value is not None
        }
        self.start = self.pack(np.array(start))
        self.contacts = self._find_contacts()
        self.equations: list[Equation] = []
        for entity in sketch.entities.values():
            if entity.kind == "arc":
                self._add_arc(entity.points)
        for constraint in sketch.constraints.values():
            self._add(constraint)

    # ---- unknowns ----

    def pack(self, raw: np.ndarray) -> np.ndarray:
        x = np.array(raw, dtype=float)
        count = 2 * len(self.sketch.points)
        x[:count] = (x[:count].reshape(-1, 2) - self.shift).ravel()
        return x / self.scale

    def unpack(self, x: np.ndarray) -> np.ndarray:
        raw = x * self.scale
        count = 2 * len(self.sketch.points)
        raw[:count] = (raw[:count].reshape(-1, 2) + self.shift).ravel()
        return raw

    def p(self, x, name: str):
        i = self.index[name]
        return x[i : i + 2]

    def direction(self, x, line: str):
        start, end = self.sketch.entities[line].points
        return self.p(x, end) - self.p(x, start)

    def center(self, x, item: str):
        return self.p(x, self.sketch.entities[item].points[0])

    def radius(self, x, item: str):
        entity = self.sketch.entities[item]
        if entity.kind == "circle":
            return x[self.index[item]]
        return _norm(self.p(x, entity.points[1]) - self.p(x, entity.points[0]))

    def _variables(self, items: tuple[str, ...]) -> list[int]:
        found: set[int] = set()
        for item in items:
            if item in self.sketch.points:
                found.update((self.index[item], self.index[item] + 1))
            else:
                entity = self.sketch.entities[item]
                found.update(self._variables(entity.points))
                if entity.kind == "circle":
                    found.add(self.index[item])
        return sorted(found)

    # ---- touching points ----

    def _find_contacts(self) -> dict[str, str]:
        """For each tangency, a point known to lie on both items, if there is one.

        At such a point, 'distance to the center equals the radius' is a double
        root, which hides the constraint from the solver. Comparing directions at
        the point instead keeps the equation well behaved.
        """
        parent = {name: name for name in self.sketch.points}

        def root(name: str) -> str:
            while parent[name] != name:
                name = parent[name]
            return name

        on_curve: dict[str, set[str]] = {}
        for entity in self.sketch.entities.values():
            on_curve[entity.id] = set(
                entity.points if entity.kind == "line" else entity.points[1:]
            )
        for constraint in self.sketch.constraints.values():
            if constraint.kind in ("coincident", "midpoint"):
                first, second = constraint.of
                if second in self.sketch.points:
                    parent[root(first)] = root(second)
                else:
                    on_curve[second].add(first)
        contacts = {}
        for constraint in self.sketch.constraints.values():
            if constraint.kind != "tangent":
                continue
            first, second = constraint.of
            roots = {root(name) for name in on_curve[second]}
            shared = [name for name in sorted(on_curve[first]) if root(name) in roots]
            if shared:
                contacts[constraint.id] = shared[0]
        return contacts

    def contact_side(self, x: np.ndarray, name: str) -> float:
        """Sign that tells a smooth joint from a fold at a tangent contact."""
        first, second = self.sketch.constraints[name].of
        point = self.p(x, self.contacts[name])
        to_second = self.center(x, second) - point
        if self.sketch.entities[first].kind == "line":
            return float(np.sign(_cross(self.direction(x, first), to_second)))
        return float(np.sign(_dot(self.center(x, first) - point, to_second)))

    # ---- equations ----

    def _add_arc(self, points: tuple[str, ...]) -> None:
        center, start, end = points
        self.equations.append(
            Equation(
                None,
                self._variables(points),
                lambda x: _norm(self.p(x, end) - self.p(x, center))
                - _norm(self.p(x, start) - self.p(x, center)),
            )
        )

    def _add(self, constraint: Constraint) -> None:
        for function in self._functions(constraint):
            self.equations.append(
                Equation(constraint.id, self._variables(constraint.of), function)
            )

    def _side(self, value: float) -> float:
        return -1.0 if value < 0 else 1.0

    def _functions(self, constraint: Constraint) -> list[Callable]:
        kind, of, name = constraint.kind, constraint.of, constraint.id
        first = of[0]
        second = of[1] if len(of) > 1 else None
        types = tuple(self.sketch.type_of(item) for item in of)
        p, direction, start = self.p, self.direction, self.start

        def target() -> float:
            return self.values[name] / self.scale

        def offset(x):
            """Signed distance from a point to a line, positive on its left."""
            line = self.sketch.entities[second]
            along = direction(x, second)
            return _cross(along, p(x, first) - p(x, line.points[0])) / _norm(along)

        if kind == "fixed":
            place = p(start, first).copy()
            return [lambda x: p(x, first)[0] - place[0], lambda x: p(x, first)[1] - place[1]]

        if kind == "coincident":
            if types == ("point", "point"):
                return [
                    lambda x: p(x, first)[0] - p(x, second)[0],
                    lambda x: p(x, first)[1] - p(x, second)[1],
                ]
            if types == ("point", "line"):
                return [offset]
            return [
                lambda x: _norm(p(x, first) - self.center(x, second)) - self.radius(x, second)
            ]

        if kind == "midpoint":
            a, b = self.sketch.entities[second].points
            return [
                lambda x: p(x, first)[0] - (p(x, a)[0] + p(x, b)[0]) / 2,
                lambda x: p(x, first)[1] - (p(x, a)[1] + p(x, b)[1]) / 2,
            ]

        if kind in ("horizontal", "vertical"):
            axis = 1 if kind == "horizontal" else 0
            if types == ("line",):
                return [lambda x: direction(x, first)[axis] / _norm(direction(x, first))]
            return [lambda x: p(x, first)[axis] - p(x, second)[axis]]

        if kind in ("parallel", "perpendicular"):
            product = _cross if kind == "parallel" else _dot

            def turned(x):
                a, b = direction(x, first), direction(x, second)
                return product(a, b) / (_norm(a) * _norm(b))

            return [turned]

        if kind == "tangent":
            return [self._tangent(constraint)]

        if kind == "equal":
            if types == ("line", "line"):
                return [lambda x: _norm(direction(x, first)) - _norm(direction(x, second))]
            return [lambda x: self.radius(x, first) - self.radius(x, second)]

        if kind == "distance":
            if types == ("line",):
                return [lambda x: _norm(direction(x, first)) - target()]
            if types == ("point", "point"):
                return [lambda x: _norm(p(x, first) - p(x, second)) - target()]
            side = self._side(offset(start))
            return [lambda x: side * offset(x) - target()]

        if kind in ("distance_x", "distance_y"):
            axis = 0 if kind == "distance_x" else 1
            side = self._side(p(start, second)[axis] - p(start, first)[axis])
            return [lambda x: side * (p(x, second)[axis] - p(x, first)[axis]) - target()]

        if kind == "radius":
            return [lambda x: self.radius(x, first) - target()]

        if kind == "diameter":
            return [lambda x: self.radius(x, first) - target() / 2]

        # What is left is an angle, measured between the directions of two lines.
        def turn(x):
            a, b = direction(x, first), direction(x, second)
            return _atan2(_cross(a, b), _dot(a, b))

        side = self._side(turn(start).real)

        def angle(x):
            error = side * turn(x) - math.radians(self.values[name])
            return error - 2 * math.pi * round(error.real / (2 * math.pi))

        return [angle]

    def _tangent(self, constraint: Constraint) -> Callable:
        first, second = constraint.of
        first_is_line = self.sketch.entities[first].kind == "line"
        contact = self.contacts.get(constraint.id)
        if contact is not None:

            def at_contact(x):
                point = self.p(x, contact)
                b = self.center(x, second) - point
                if first_is_line:
                    a = self.direction(x, first)
                    return _dot(a, b) / (_norm(a) * _norm(b))
                a = self.center(x, first) - point
                return _cross(a, b) / (_norm(a) * _norm(b))

            return at_contact

        if first_is_line:

            def offset(x):
                along = self.direction(x, first)
                base = self.p(x, self.sketch.entities[first].points[0])
                return _cross(along, self.center(x, second) - base) / _norm(along)

            side = self._side(offset(self.start))
            return lambda x: side * offset(x) - self.radius(x, second)

        def gap(x):
            return _norm(self.center(x, first) - self.center(x, second))

        r1, r2 = self.radius(self.start, first), self.radius(self.start, second)
        now = gap(self.start)
        if abs(now - (r1 + r2)) <= abs(now - abs(r1 - r2)):
            return lambda x: gap(x) - self.radius(x, first) - self.radius(x, second)
        side = self._side(r1 - r2)
        return lambda x: gap(x) - side * (self.radius(x, first) - self.radius(x, second))

    # ---- evaluation ----

    def residual(self, x: np.ndarray, rows: list[int]) -> np.ndarray:
        with np.errstate(all="ignore"):
            values = [complex(self.equations[row].function(x)).real for row in rows]
        return np.nan_to_num(np.array(values), nan=1.0, posinf=1.0, neginf=-1.0)

    def jacobian(self, x: np.ndarray, rows: list[int]) -> np.ndarray:
        matrix = np.zeros((len(rows), len(x)))
        z = x.astype(complex)
        with np.errstate(all="ignore"):
            for i, row in enumerate(rows):
                equation = self.equations[row]
                for variable in equation.variables:
                    z[variable] += 1j * STEP
                    matrix[i, variable] = complex(equation.function(z)).imag / STEP
                    z[variable] = x[variable]
        return np.nan_to_num(matrix, nan=0.0, posinf=0.0, neginf=0.0)

    def ran_away(self, x: np.ndarray) -> bool:
        """Whether lines grew so long that a wrong direction no longer shows.

        A line of near-infinite length can miss horizontal by any distance and
        still pass on its angle, so such solutions are not real.
        """
        lengths = sum(
            value
            for name, value in self.values.items()
            if self.sketch.constraints[name].kind != "angle"
        )
        return bool(np.abs(x).max() > 100 * (1 + lengths / self.scale))

    def collapsed(self, x: np.ndarray) -> list[str]:
        """Entities the solver shrank to nothing in order to satisfy the rest."""
        found = []
        for entity in self.sketch.entities.values():
            size = (
                _norm(self.direction(x, entity.id))
                if entity.kind == "line"
                else self.radius(x, entity.id)
            )
            if size < 1e-7:
                found.append(entity.id)
        return found
