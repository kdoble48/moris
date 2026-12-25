"""Named dimensions stored in the `parameters` section of design.json.

`value`, `min` and `max` are always numbers in the design's units (angles in
radians), which is what every other tool reads. This package adds three optional
keys: `kind` (length, angle, number or count), `expr` for a dimension computed
from others, and `unit` for the unit the designer typed.

`expr` decides the value of a computed dimension; `value` decides all others.
"""

import math

from . import expressions as ex
from .errors import CycleError, ExpressionError, ParameterError

KINDS = {"length": (1, 0), "angle": (0, 1), "number": (0, 0), "count": (0, 0)}


def _is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


class Parameters:
    """The dimensions of one design. Edits happen in the design's own dictionary."""

    def __init__(self, table, units):
        if units not in ex.LENGTH_UNITS:
            raise ParameterError("units", f"'{units}' is not one of {', '.join(ex.LENGTH_UNITS)}")
        self.table = table
        self.scale = ex.LENGTH_UNITS[units]
        self.units = units
        self._cache = {}

    # -- conversion between design units and quantities ------------------------

    def _to_quantity(self, value, kind):
        length, angle = KINDS[kind]
        return ex.Quantity(value * self.scale if length else float(value),
                           ex.Fraction(length), ex.Fraction(angle))

    def _from_quantity(self, quantity, kind):
        """Convert to design units. A plain number is accepted as a length in design units."""
        if quantity.dims == KINDS[kind]:
            value = quantity.value / self.scale if kind == "length" else quantity.value
        elif kind == "length" and quantity.is_number:
            value = quantity.value
        elif kind == "angle" and quantity.is_number:
            if quantity.value != 0.0:
                raise ExpressionError("an angle needs a unit, such as 45 deg")
            value = 0.0
        else:
            expected = "a plain number" if kind in ("number", "count") else f"a {kind}"
            raise ExpressionError(
                f"expected {expected.replace('a angle', 'an angle')}, got {quantity.describe()}")
        if kind == "count":
            if abs(value - round(value)) > 1e-9 * max(1.0, abs(value)):
                raise ExpressionError(f"a count must be a whole number, got {value:g}")
            return int(round(value))
        return value

    # -- reading ----------------------------------------------------------------

    def kind(self, name):
        kind = self.table[name].get("kind", "length")
        if kind not in KINDS:
            raise ParameterError(name, f"unknown kind '{kind}', use one of {', '.join(KINDS)}")
        return kind

    def expression(self, name):
        return self.table[name].get("expr")

    def depends_on(self, name):
        """Dimensions that `name` refers to directly."""
        text = self.expression(name)
        if text is None:
            return []
        try:
            return ex.names(ex.parse(text))
        except ExpressionError as error:
            raise ParameterError(name, str(error)) from None

    def drivers(self, names):
        """All dimensions that the given names depend on, including themselves."""
        found, stack = set(), list(names)
        while stack:
            name = stack.pop()
            if name in self.table and name not in found:
                found.add(name)
                stack.extend(self.depends_on(name))
        return found

    def quantity(self, name, _path=()):
        if name not in self.table:
            raise ExpressionError(f"there is no dimension named '{name}'")
        if name in _path:
            raise CycleError([*_path[_path.index(name):], name])
        if name not in self._cache:
            kind, text = self.kind(name), self.expression(name)
            if text is None:
                value = self.table[name].get("value")
                if not _is_number(value) or not math.isfinite(value):
                    raise ParameterError(name, f"value {value!r} is not a finite number")
                if kind == "count" and value != round(value):
                    raise ParameterError(name, f"a count must be a whole number, got {value:g}")
            else:
                try:
                    tree = ex.parse(text)
                    result = ex.evaluate(tree, lambda other: self.quantity(other, (*_path, name)))
                    value = self._from_quantity(result, kind)
                except ExpressionError as error:
                    raise ParameterError(name, f"{error} (in '{text}')") from None
            self._cache[name] = self._to_quantity(value, kind)
        return self._cache[name]

    def value(self, name):
        """Value in design units."""
        return self._from_quantity(self.quantity(name), self.kind(name))

    def resolve(self, item, kind):
        """Value in design units of a number, an expression string or `{"$param": name}`."""
        if isinstance(item, dict) and set(item) == {"$param"}:
            item = item["$param"]
            if not isinstance(item, str):
                raise ExpressionError("$param needs the name of a dimension")
        if _is_number(item):
            if not math.isfinite(item):
                raise ExpressionError("value is not a finite number")
            if kind == "angle" and item != 0:
                raise ExpressionError(f"an angle needs a unit, such as '{item:g} deg'")
            if kind == "count" and item != round(item):
                raise ExpressionError(f"a count must be a whole number, got {item:g}")
            return int(item) if kind == "count" else float(item)
        if not isinstance(item, str):
            raise ExpressionError(f"expected a number or an expression, got {item!r}")
        return self._from_quantity(ex.evaluate(ex.parse(item), self.quantity), kind)

    @staticmethod
    def reference(item):
        """The dimension name if `item` is exactly one name, otherwise None."""
        if isinstance(item, dict):
            item = item.get("$param")
        if isinstance(item, str):
            tree = ex.parse(item)
            if tree[0] == "name" and tree[1] not in ex.CONSTANTS:
                return tree[1]
        return None

    # -- checking and refreshing --------------------------------------------------

    def refresh(self):
        """Recompute every dimension, check bounds, and store the values."""
        self._cache.clear()
        values = {}
        for name, entry in self.table.items():
            try:
                ex.check_name(name)
            except ExpressionError as error:
                raise ParameterError(name, str(error)) from None
            values[name] = self.value(name)
            self._check(name, entry, values[name])
        for name, value in values.items():
            self.table[name]["value"] = value
        return values

    def _check(self, name, entry, value):
        low, high = entry.get("min"), entry.get("max")
        for label, bound in (("min", low), ("max", high)):
            if bound is not None and (not _is_number(bound) or not math.isfinite(bound)):
                raise ParameterError(name, f"{label} {bound!r} is not a finite number")
        if low is not None and high is not None and low > high:
            raise ParameterError(name, f"min {low:g} is above max {high:g}")
        slack = 1e-9 * max(abs(value), abs(low or 0), abs(high or 0))
        if low is not None and value < low - slack:
            raise ParameterError(name, f"{value:g} is below its minimum {low:g}")
        if high is not None and value > high + slack:
            raise ParameterError(name, f"{value:g} is above its maximum {high:g}")
        if entry.get("design_variable"):
            if entry.get("expr") is not None:
                raise ParameterError(
                    name, "is computed from other dimensions, so it cannot be a design variable")
            if self.kind(name) == "count":
                raise ParameterError(name, "is a count, so it cannot be a design variable")
            if low is None or high is None:
                raise ParameterError(name, "a design variable needs both min and max")

    # -- editing ------------------------------------------------------------------

    def set(self, name, value, *, kind=None, min=None, max=None, design_variable=None):
        """Create or change a dimension. `value` is a number or an expression."""
        try:
            ex.check_name(name)
            entry = dict(self.table.get(name, {}))
            bounds = {"min": min, "max": max}
            self._cache.clear()

            if isinstance(value, str):
                tree = ex.parse(value)
                if kind is None and name not in self.table:
                    kind = self._infer_kind(tree)
                kind = kind or self.kind(name)
                entry.pop("expr", None)
                entry.pop("unit", None)
                if ex.names(tree):
                    entry.update(expr=value.strip(), value=None)
                else:
                    entry["value"] = self.resolve(value, kind)
                    if unit := ex.unit_of(value):
                        entry["unit"] = unit
            else:
                kind = kind or (self.kind(name) if name in self.table else "length")
                entry.pop("expr", None)
                entry["value"] = self.resolve(value, kind)
            if kind not in KINDS:
                raise ExpressionError(f"unknown kind '{kind}', use one of {', '.join(KINDS)}")
            entry["kind"] = kind
            for key, bound in bounds.items():
                if bound is not None:
                    entry[key] = self.resolve(bound, kind)
            if design_variable is not None:
                entry["design_variable"] = bool(design_variable)
        except ExpressionError as error:
            raise ParameterError(name, str(error)) from None
        self.table[name] = entry
        self._cache.clear()

    def _infer_kind(self, tree):
        dims = ex.evaluate(tree, self.quantity).dims
        for kind in ("length", "angle", "number"):
            if KINDS[kind] == dims:
                return kind
        raise ExpressionError("a dimension must be a length, an angle or a plain number")
