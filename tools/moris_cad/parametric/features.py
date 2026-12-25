"""Evaluate the ordered feature list into solids and Boolean trees.

Each feature reads bodies made by earlier features and produces one body under
its own id. Nothing here needs a mesh, so a rebuild takes milliseconds.
"""

import math
import re
from dataclasses import dataclass, field

import numpy as np

from . import solids as so
from .errors import ExpressionError, FeatureError, ParametricError

MAX_COUNT = 1000
_ID = re.compile(r"[A-Za-z_][A-Za-z0-9_-]*\Z")


class _Invalid(ValueError):
    """A plain reason, turned into a FeatureError by `evaluate`."""


@dataclass
class Step:
    """What a modifying feature did, in numbers. The Blender builder replays this."""

    type: str
    target: str | None = None
    tools: list = field(default_factory=list)
    op: str | None = None
    count: int = 1
    matrix: np.ndarray | None = None    # one instance to the next, the mirror, or the move
    keep: bool = True


@dataclass
class History:
    bodies: dict        # feature id -> Solid, Node, or None when suppressed
    steps: dict         # feature id -> Step
    status: list


class _Reader:
    """Reads the values of one feature, naming the field in every message."""

    def __init__(self, feature, parameters):
        self.feature = feature
        self.parameters = parameters
        self.links = {}

    def scalar(self, source, key, kind, default=None, link=None):
        item = source.get(key, default)
        if item is None:
            raise _Invalid(f"'{key}' is missing")
        return self._value(item, kind, key, link)

    def _value(self, item, kind, label, link=None):
        try:
            value = self.parameters.resolve(item, kind)
            if link:
                name = self.parameters.reference(item)
                # Linked dimensions are read elsewhere as plain numbers in design units.
                if name and (kind != "length" or self.parameters.kind(name) == "length"):
                    self.links[link] = name
            return value
        except ExpressionError as error:
            shown = f" (in '{item}')" if isinstance(item, str) else ""
            raise _Invalid(f"{label}: {error}{shown}") from None

    def vector(self, source, key, kind="length", default=None, length=3, link=False):
        item = source.get(key, default)
        if item is None:
            raise _Invalid(f"'{key}' is missing")
        if not isinstance(item, (list, tuple)) or len(item) != length:
            raise _Invalid(f"'{key}' needs {length} values")
        return np.array([
            self._value(entry, kind, f"{key}[{i}]", (key, i) if link else None)
            for i, entry in enumerate(item)])

    def direction(self, source, key, default=None):
        vector = self.vector(source, key, "number", default)
        if np.linalg.norm(vector) < 1e-12:
            raise _Invalid(f"'{key}' cannot be a zero vector")
        return so.unit(vector)


def references(feature):
    """Ids of the bodies a feature reads."""
    if feature.get("type") == "boolean":
        tools = feature.get("tools", [])
        return [feature.get("target"), *(tools if isinstance(tools, list) else [])]
    if feature.get("type") in ("pattern", "mirror", "transform"):
        return [feature.get("target")]
    return []


# -- the feature types ------------------------------------------------------------

def _positive(dims):
    for key, value in dims.items():
        if np.min(value) <= 0:
            raise _Invalid(f"'{key}' must be larger than zero, got {np.min(value):g}")


def _primitive(feature, read, bodies):
    kind = feature.get("kind")
    if kind not in so.PRIMITIVES:
        raise _Invalid(f"unknown primitive '{kind}', use one of {', '.join(so.PRIMITIVES)}")
    params = feature.get("params", {})
    allowed = {"center", *so.PRIMITIVES[kind]}
    allowed |= {"size"} if kind in so.SIZED else set()
    allowed |= {"axis"} if kind in so.AXIAL else set()
    if unknown := sorted(set(params) - allowed):
        raise _Invalid(f"a {kind} has no '{unknown[0]}', use {', '.join(sorted(allowed))}")

    matrix = so.translation(read.vector(params, "center", default=[0, 0, 0], link=True))
    dims = {key: read.scalar(params, key, "length", link=(key, None))
            for key in so.PRIMITIVES[kind]}
    if kind in so.SIZED:
        dims["size"] = read.vector(params, "size", link=True)
    if kind in so.AXIAL:
        matrix[:3, :3] = so.frame(read.direction(params, "axis", [0, 0, 1]))
    _positive(dims)
    if kind == "torus" and dims["minor_radius"] >= dims["major_radius"]:
        raise _Invalid("'minor_radius' must be smaller than 'major_radius'")
    if kind == "capsule" and dims["height"] <= 2 * dims["radius"]:
        raise _Invalid("'height' includes both round ends, so it must exceed twice the radius")
    return so.Solid(feature["id"], kind, dims, matrix, feature.get("material"), read.links), None


def _crossing(points):
    """Indices of two polygon edges that touch without being neighbors, or None."""
    def side(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    def on_segment(a, b, c):
        return (min(a[0], b[0]) <= c[0] <= max(a[0], b[0])
                and min(a[1], b[1]) <= c[1] <= max(a[1], b[1]))

    count = len(points)
    for i in range(count):
        a, b = points[i], points[(i + 1) % count]
        for j in range(i + 2, count):
            if (j + 1) % count == i:
                continue
            c, d = points[j], points[(j + 1) % count]
            s = [side(a, b, c), side(a, b, d), side(c, d, a), side(c, d, b)]
            if s[0] * s[1] < 0 and s[2] * s[3] < 0:
                return i, j
            touching = ((a, b, c), (a, b, d), (c, d, a), (c, d, b))
            if any(value == 0 and on_segment(*points) for value, points in zip(s, touching)):
                return i, j
    return None


def _extrude(feature, read, bodies):
    profile = feature.get("profile")
    if not isinstance(profile, list) or len(profile) < 3:
        raise _Invalid("'profile' needs at least three [x, y] points")
    points = [tuple(read.vector({"profile": point}, "profile", length=2)) for point in profile]
    area = sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(points, points[1:] + points[:1])) / 2
    if crossing := _crossing(points):
        raise _Invalid(f"profile edges {crossing[0]} and {crossing[1]} cross or touch")
    if abs(area) < 1e-14 * max(max(map(abs, point)) for point in points) ** 2:
        raise _Invalid("the profile has no area")
    dims = {"height": read.scalar(feature, "height", "length")}
    _positive(dims)
    dims["profile"] = np.array(points if area > 0 else points[::-1])

    matrix = so.translation(read.vector(feature, "origin", default=[0, 0, 0]))
    axis = read.direction(feature, "axis", [0, 0, 1])
    matrix[:3, :3] = so.frame(axis)
    if "x_axis" in feature:
        x = read.direction(feature, "x_axis")
        if abs(x @ axis) > 1e-9:
            raise _Invalid("'x_axis' must be at a right angle to 'axis'")
        matrix[:3, :3] = np.column_stack([x, np.cross(axis, x), axis])
    return so.Solid(feature["id"], "extrude", dims, matrix, feature.get("material")), None


def _boolean(feature, read, bodies):
    op, target, tools = feature.get("op"), feature.get("target"), feature.get("tools")
    if op not in ("union", "intersection", "difference"):
        raise _Invalid(f"unknown operation '{op}', use union, intersection or difference")
    if not isinstance(tools, list) or not tools:
        raise _Invalid("'tools' needs at least one body")
    if target in tools or len(set(tools)) != len(tools):
        raise _Invalid("the same body is used twice")
    active = [tool for tool in tools if bodies[tool] is not None]
    body = so.combine(op, [bodies[target], *(bodies[tool] for tool in active)])
    return body, Step("boolean", target, active, op)


def _pattern(feature, read, bodies):
    kind = feature.get("pattern")
    count = read.scalar(feature, "count", "count")
    if not 1 <= count <= MAX_COUNT:
        raise _Invalid(f"'count' must be between 1 and {MAX_COUNT}, got {count}")
    if kind == "linear":
        spacing = read.scalar(feature, "spacing", "length")
        if spacing == 0 and count > 1:
            raise _Invalid("'spacing' cannot be zero")
        matrix = so.translation(read.direction(feature, "direction") * spacing)
    elif kind == "circular":
        total = read.scalar(feature, "angle", "angle", "360 deg")
        if not 0 < abs(total) <= 2 * math.pi * (1 + 1e-9):
            raise _Invalid("'angle' must be between 0 and 360 deg")
        full = abs(total) > 2 * math.pi * (1 - 1e-9)
        step = total / (count if full else max(count - 1, 1))
        matrix = so.about(read.vector(feature, "center", default=[0, 0, 0]),
                          so.rotation(read.direction(feature, "axis", [0, 0, 1]), step))
    else:
        raise _Invalid(f"unknown pattern '{kind}', use linear or circular")

    target = feature["target"]
    instances, placement = [bodies[target]], np.eye(4)
    for index in range(1, count):
        placement = placement @ matrix
        instances.append(so.moved(bodies[target], placement, f"{feature['id']}.{index}"))
    return so.combine("union", instances), Step("pattern", target, count=count, matrix=matrix)


def _mirror(feature, read, bodies):
    matrix = so.about(read.vector(feature, "point", default=[0, 0, 0]),
                      so.reflection(read.direction(feature, "normal")))
    keep = feature.get("keep_original", True)
    if not isinstance(keep, bool):
        raise _Invalid("'keep_original' must be true or false")
    target = feature["target"]
    copy = so.moved(bodies[target], matrix, feature["id"])
    body = so.combine("union", [bodies[target], copy]) if keep else copy
    return body, Step("mirror", target, matrix=matrix, keep=keep)


def _transform(feature, read, bodies):
    scale = read.scalar(feature, "scale", "number", 1)
    if scale <= 0:
        raise _Invalid(f"'scale' must be larger than zero, got {scale:g}")
    angle = read.scalar(feature, "angle", "angle", 0)
    linear = scale * so.rotation(read.direction(feature, "axis", [0, 0, 1]), angle)
    matrix = (so.translation(read.vector(feature, "translate", default=[0, 0, 0]))
              @ so.about(read.vector(feature, "center", default=[0, 0, 0]), linear))
    target = feature["target"]
    return so.moved(bodies[target], matrix, feature["id"]), Step("transform", target, matrix=matrix)


TYPES = {
    "primitive": _primitive,
    "extrude": _extrude,
    "boolean": _boolean,
    "pattern": _pattern,
    "mirror": _mirror,
    "transform": _transform,
}


# -- the history ----------------------------------------------------------------------

def _check(feature, bodies, later):
    if not isinstance(feature.get("id"), str) or not _ID.match(feature["id"]):
        raise _Invalid("the id needs letters, digits, '_' or '-', and cannot start with a digit")
    if feature["id"] in bodies:
        raise _Invalid("another feature already has this id")
    if feature.get("type") not in TYPES:
        raise _Invalid(f"unknown type '{feature.get('type')}', use one of {', '.join(TYPES)}")
    for name in references(feature):
        if not isinstance(name, str):
            raise _Invalid("'target' and 'tools' need the ids of earlier features")
        if name not in bodies:
            if name == feature["id"]:
                raise _Invalid("the feature refers to itself")
            hint = "comes later in the history" if name in later else "does not exist"
            raise _Invalid(f"body '{name}' {hint}")


def evaluate(features, parameters, inspect=None):
    """Run every feature in order. `inspect(feature, bodies, body)` may reject a result."""
    if not isinstance(features, list) or not all(isinstance(f, dict) for f in features):
        raise ParametricError("history.features must be a list of features")
    if not features:
        raise ParametricError("the history has no features")
    ids = [feature.get("id") for feature in features]
    history = History({}, {}, [{"id": name, "state": "skipped"} for name in ids])
    for index, feature in enumerate(features):
        state = history.status[index]
        try:
            _check(feature, history.bodies, ids[index + 1:])
            target = feature.get("target") if references(feature) else None
            if feature.get("suppressed"):
                body, step = history.bodies.get(target), None
                state["state"] = "suppressed"
            else:
                if target and history.bodies[target] is None:
                    raise _Invalid(f"body '{target}' is suppressed")
                read = _Reader(feature, parameters)
                body, step = TYPES[feature["type"]](feature, read, history.bodies)
                if inspect:
                    state.update(inspect(feature, history.bodies, body) or {})
                state["state"] = "ok"
        except (_Invalid, ParametricError) as error:
            state.update(state="failed", error=str(error))
            raise FeatureError(ids[index], index, str(error), history.status) from None
        history.bodies[feature["id"]] = body
        if step:
            history.steps[feature["id"]] = step
        elif target:
            history.steps[feature["id"]] = Step("pass", target)
    return history
