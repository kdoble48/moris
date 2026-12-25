"""The sketch itself: points, entities, constraints and named dimensions.

Coordinates in a sketch are a drawing, not a result. The solver starts from them,
and they decide which side a dimension or tangency falls on.
"""

import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .errors import SketchError

SCHEMA = "moris-cad-sketch/1"
ENTITY_KINDS = ("line", "arc", "circle")

# What each constraint kind may refer to, as lists of accepted signatures.
SIGNATURES: dict[str, list[tuple[str, ...]]] = {
    "fixed": [("point",)],
    "coincident": [("point", "point"), ("point", "line"), ("point", "round")],
    "midpoint": [("point", "line")],
    "horizontal": [("line",), ("point", "point")],
    "vertical": [("line",), ("point", "point")],
    "parallel": [("line", "line")],
    "perpendicular": [("line", "line")],
    "tangent": [("line", "round"), ("round", "round")],
    "equal": [("line", "line"), ("round", "round")],
    "distance": [("line",), ("point", "point"), ("point", "line")],
    "distance_x": [("point", "point")],
    "distance_y": [("point", "point")],
    "radius": [("round",)],
    "diameter": [("round",)],
    "angle": [("line", "line")],
}
VALUED = {"distance", "distance_x", "distance_y", "radius", "diameter", "angle"}
ZERO_ALLOWED = {"distance_x", "distance_y"}


@dataclass
class Entity:
    """A line, circle, or arc. Arcs run counter-clockwise from start to end.

    `points` is (start, end) for a line, (center, start, end) for an arc and
    (center,) for a circle. Construction entities guide the solver but are not
    part of the outline.
    """

    id: str
    kind: str
    points: tuple[str, ...]
    radius: float | None = None
    construction: bool = False


@dataclass
class Constraint:
    """A rule the solved sketch must satisfy. Angles are in degrees."""

    id: str
    kind: str
    of: tuple[str, ...]
    value: float | dict | None = None


@dataclass
class Sketch:
    name: str = "sketch"
    units: str = "m"
    parameters: dict[str, Any] = field(default_factory=dict)
    points: dict[str, tuple[float, float]] = field(default_factory=dict)
    entities: dict[str, Entity] = field(default_factory=dict)
    constraints: dict[str, Constraint] = field(default_factory=dict)
    extra: dict[str, Any] = field(default_factory=dict)

    # ---- building ----

    def _new_id(self, name: str) -> str:
        if not isinstance(name, str) or not name:
            raise SketchError(f"An id must be a non-empty string, not {name!r}.")
        if name in self.points or name in self.entities or name in self.constraints:
            raise SketchError(f"The id '{name}' is used twice.")
        return name

    def _need_points(self, owner: str, names: tuple[str, ...]) -> None:
        for name in names:
            if name not in self.points:
                raise SketchError(f"'{owner}' uses the point '{name}', which does not exist.")
        if len(set(names)) != len(names):
            raise SketchError(f"'{owner}' uses the same point twice.")

    def point(self, name: str, x: float, y: float) -> str:
        coords = (_number(x, f"point '{name}'"), _number(y, f"point '{name}'"))
        self.points[self._new_id(name)] = coords
        return name

    def line(self, name: str, start: str, end: str, construction: bool = False) -> str:
        self._need_points(name, (start, end))
        self.entities[self._new_id(name)] = Entity(name, "line", (start, end), None, construction)
        return name

    def arc(self, name: str, center: str, start: str, end: str, construction: bool = False) -> str:
        self._need_points(name, (center, start, end))
        self.entities[self._new_id(name)] = Entity(
            name, "arc", (center, start, end), None, construction
        )
        return name

    def circle(self, name: str, center: str, radius: float, construction: bool = False) -> str:
        self._need_points(name, (center,))
        radius = _number(radius, f"circle '{name}'")
        if radius <= 0:
            raise SketchError(f"Circle '{name}' needs a positive radius.")
        self.entities[self._new_id(name)] = Entity(name, "circle", (center,), radius, construction)
        return name

    def constrain(
        self, kind: str, *of: str, value: float | dict | None = None, name: str | None = None
    ) -> str:
        if name is None:
            count = 1
            while f"{kind}_{count}" in self.constraints:
                count += 1
            name = f"{kind}_{count}"
        self._new_id(name)
        if kind not in SIGNATURES:
            raise SketchError(
                f"Constraint '{name}' has the unknown kind '{kind}'. "
                f"Use one of: {', '.join(SIGNATURES)}."
            )
        for item in of:
            if item not in self.points and item not in self.entities:
                raise SketchError(f"Constraint '{name}' refers to '{item}', which does not exist.")
        if len(set(of)) != len(of):
            raise SketchError(f"Constraint '{name}' refers to the same item twice.")
        constraint = Constraint(name, kind, self._ordered(name, kind, of), value)
        if kind in VALUED:
            self.value_of(constraint)
        elif value is not None:
            raise SketchError(f"Constraint '{name}' ({kind}) does not take a value.")
        self.constraints[name] = constraint
        return name

    def _ordered(self, name: str, kind: str, of: tuple[str, ...]) -> tuple[str, ...]:
        """Match `of` to a signature, accepting either order of two items."""
        for order in (of, of[::-1]):
            if tuple(self.type_of(item) for item in order) in SIGNATURES[kind]:
                return tuple(order)
        wanted = " or ".join(
            " and ".join("circle/arc" if part == "round" else part for part in signature)
            for signature in SIGNATURES[kind]
        )
        raise SketchError(f"Constraint '{name}' ({kind}) needs {wanted}.")

    # ---- reading ----

    def type_of(self, item: str) -> str:
        if item in self.points:
            return "point"
        return "line" if self.entities[item].kind == "line" else "round"

    def parameter(self, name: str) -> float:
        if name not in self.parameters:
            raise SketchError(f"There is no dimension named '{name}'.")
        entry = self.parameters[name]
        return _number(
            entry.get("value") if isinstance(entry, dict) else entry, f"dimension '{name}'"
        )

    def value_of(self, constraint: Constraint) -> float:
        """The number a dimension asks for, with `$param` looked up."""
        value = constraint.value
        where = f"constraint '{constraint.id}'"
        if isinstance(value, dict):
            if set(value) != {"$param"}:
                raise SketchError(f'The value of {where} must be a number or {{"$param": name}}.')
            number = self.parameter(value["$param"])
        else:
            number = _number(value, where)
        if number < 0 or (number == 0 and constraint.kind not in ZERO_ALLOWED):
            raise SketchError(
                f"The value of {where} must be positive, but it is {number:g}. "
                "Which side it falls on comes from the drawing."
            )
        if constraint.kind == "angle" and number >= 180:
            raise SketchError(f"The value of {where} must be below 180 degrees.")
        return number

    def set_parameters(self, values: dict[str, float]) -> None:
        """Change named dimensions. Unknown names are an error, not ignored."""
        for name, value in values.items():
            self.parameter(name)
            number = _number(value, f"dimension '{name}'")
            entry = self.parameters[name]
            changed = {**entry, "value": number} if isinstance(entry, dict) else number
            self.parameters[name] = changed

    def describe(self, name: str) -> str:
        """For example: 'width' (distance of base = 4)."""
        constraint = self.constraints[name]
        text = f"'{name}' ({constraint.kind.replace('_', ' ')} of {' and '.join(constraint.of)}"
        if constraint.kind in VALUED:
            text += f" = {self.value_of(constraint):g}"
            if constraint.kind == "angle":
                text += " degrees"
        return text + ")"

    # ---- files ----

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "Sketch":
        if not isinstance(data, dict) or data.get("schema") != SCHEMA:
            raise SketchError(f'A sketch file must have "schema": "{SCHEMA}".')
        try:
            known = {"schema", "name", "units", "parameters", "points", "entities", "constraints"}
            sketch = cls(
                name=data.get("name", "sketch"),
                units=data.get("units", "m"),
                parameters=json.loads(json.dumps(data.get("parameters", {}))),
                extra={key: value for key, value in data.items() if key not in known},
            )
            for name, (x, y) in data["points"].items():
                sketch.point(name, x, y)
            for item in data["entities"]:
                construction = bool(item.get("construction", False))
                if item["kind"] == "line":
                    sketch.line(item["id"], item["start"], item["end"], construction)
                elif item["kind"] == "arc":
                    sketch.arc(item["id"], item["center"], item["start"], item["end"], construction)
                elif item["kind"] == "circle":
                    sketch.circle(item["id"], item["center"], item["radius"], construction)
                else:
                    raise SketchError(
                        f"Entity '{item['id']}' has the unknown kind '{item['kind']}'. "
                        f"Use one of: {', '.join(ENTITY_KINDS)}."
                    )
            for item in data.get("constraints", []):
                sketch.constrain(
                    item["kind"], *item["of"], value=item.get("value"), name=item.get("id")
                )
        except KeyError as error:
            raise SketchError(f"The sketch file is missing {error}.") from error
        except (TypeError, AttributeError, ValueError) as error:
            if isinstance(error, SketchError):
                raise
            raise SketchError(f"The sketch file is malformed: {error}.") from error
        return sketch

    def to_dict(self) -> dict[str, Any]:
        entities = []
        for entity in self.entities.values():
            roles = {"line": ("start", "end"), "arc": ("center", "start", "end")}.get(
                entity.kind, ("center",)
            )
            item: dict[str, Any] = {"id": entity.id, "kind": entity.kind}
            item.update(zip(roles, entity.points))
            if entity.radius is not None:
                item["radius"] = entity.radius
            if entity.construction:
                item["construction"] = True
            entities.append(item)
        constraints = []
        for constraint in self.constraints.values():
            item = {"id": constraint.id, "kind": constraint.kind, "of": list(constraint.of)}
            if constraint.value is not None:
                item["value"] = constraint.value
            constraints.append(item)
        return {
            "schema": SCHEMA,
            "name": self.name,
            "units": self.units,
            "parameters": self.parameters,
            "points": {name: list(coords) for name, coords in self.points.items()},
            "entities": entities,
            "constraints": constraints,
            **self.extra,
        }

    @classmethod
    def load(cls, path: str | Path) -> "Sketch":
        try:
            data = json.loads(Path(path).read_text(encoding="utf-8"))
        except json.JSONDecodeError as error:
            raise SketchError(f"{path} is not valid JSON: {error}.") from error
        return cls.from_dict(data)

    def save(self, path: str | Path) -> None:
        Path(path).write_text(json.dumps(self.to_dict(), indent=2) + "\n", encoding="utf-8")


def _number(value: Any, where: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
        raise SketchError(f"The value of {where} must be a finite number, not {value!r}.")
    return float(value)
