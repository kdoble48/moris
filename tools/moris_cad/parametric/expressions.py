"""A small, safe expression language with units.

Expressions are parsed by hand into tuples and never reach Python's `eval`.
A unit follows a number directly: `5 mm`, `45 deg`. An area is `(5 mm)^2` or
`25 * (1 mm)^2`; `5 mm^2` is rejected because it could mean either.

Every value is a `Quantity`: a number in base units (metres and radians) with
powers of length and angle, so `wall_t + 45 deg` is an error and not a surprise.
"""

import math
import re
from dataclasses import dataclass
from fractions import Fraction

from .errors import ExpressionError, ParametricError

LENGTH_UNITS = {
    "um": 1e-6,
    "mm": 1e-3,
    "cm": 1e-2,
    "m": 1.0,
    "in": 0.0254,
    "ft": 0.3048,
}
ANGLE_UNITS = {"deg": math.pi / 180.0, "rad": 1.0}
CONSTANTS = {"pi": math.pi}

MAX_LENGTH = 500
MAX_DEPTH = 50
MAX_POWER = 16

_TOKEN = re.compile(
    r"\s*(?:(?P<number>(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)"
    r"|(?P<name>[A-Za-z_][A-Za-z0-9_]*)"
    r"|(?P<op>\*\*|[-+*/^(),]))"
)
_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\Z")


@dataclass(frozen=True)
class Quantity:
    """A number in metres and radians, with its powers of length and angle."""

    value: float
    length: Fraction = Fraction(0)
    angle: Fraction = Fraction(0)

    @property
    def dims(self):
        return (self.length, self.angle)

    @property
    def is_number(self):
        return self.dims == (0, 0)

    def describe(self):
        known = {(0, 0): "a plain number", (1, 0): "a length", (2, 0): "an area",
                 (3, 0): "a volume", (0, 1): "an angle"}
        return known.get(self.dims, f"length^{self.length} * angle^{self.angle}")


def number(value):
    return Quantity(float(value))


def _tokenize(text):
    tokens, position = [], 0
    end = len(text.rstrip())
    while position < end:
        match = _TOKEN.match(text, position)
        if not match:
            bad = text[position:].lstrip()[0]
            raise ExpressionError(f"unexpected character '{bad}' in '{text}'")
        tokens.append((match.lastgroup, match.group(match.lastgroup)))
        position = match.end()
    return tokens


class _Parser:
    def __init__(self, text):
        self.text = text
        self.tokens = _tokenize(text)
        self.index = 0
        self.depth = 0

    def peek(self):
        return self.tokens[self.index] if self.index < len(self.tokens) else (None, None)

    def take(self):
        token = self.peek()
        self.index += 1
        return token

    def accept(self, *operators):
        kind, value = self.peek()
        if kind == "op" and value in operators:
            self.index += 1
            return value
        return None

    def expect(self, operator):
        if not self.accept(operator):
            found = self.peek()[1] or "the end"
            raise ExpressionError(f"expected '{operator}' but found '{found}' in '{self.text}'")

    def parse(self):
        node = self.sum()
        if self.peek()[0] is not None:
            raise ExpressionError(f"unexpected '{self.peek()[1]}' in '{self.text}'")
        return node

    def nested(self, rule):
        self.depth += 1
        if self.depth > MAX_DEPTH:
            raise ExpressionError("expression is nested too deeply")
        node = rule()
        self.depth -= 1
        return node

    def sum(self):
        node = self.product()
        while operator := self.accept("+", "-"):
            node = (operator, node, self.product())
        return node

    def product(self):
        node = self.unary()
        while operator := self.accept("*", "/"):
            node = (operator, node, self.unary())
        return node

    def unary(self):
        if self.accept("-"):
            return ("neg", self.nested(self.unary))
        if self.accept("+"):
            return self.nested(self.unary)
        return self.power()

    def power(self):
        start = self.index
        base = self.atom()
        if self.accept("^", "**"):
            if self.tokens[start][0] == "number" and self.index == start + 3:
                value, unit = (token[1] for token in self.tokens[start:start + 2])
                raise ExpressionError(f"'{self.text}' is ambiguous: write "
                                      f"({value} {unit})^2 or {value} * (1 {unit})^2")
            return ("^", base, self.nested(self.unary))
        return base

    def atom(self):
        kind, value = self.take()
        if kind == "number":
            next_kind, unit = self.peek()
            if next_kind != "name":
                return ("num", number(value))
            self.index += 1
            if unit in LENGTH_UNITS:
                return ("num", Quantity(float(value) * LENGTH_UNITS[unit], length=Fraction(1)))
            if unit in ANGLE_UNITS:
                return ("num", Quantity(float(value) * ANGLE_UNITS[unit], angle=Fraction(1)))
            raise ExpressionError(
                f"unknown unit '{unit}' in '{self.text}' (use '*' to multiply by a dimension)")
        if kind == "name":
            if not self.accept("("):
                return ("name", value)
            if value not in FUNCTIONS:
                raise ExpressionError(f"unknown function '{value}' in '{self.text}'")
            arguments = [self.nested(self.sum)]
            while self.accept(","):
                arguments.append(self.nested(self.sum))
            self.expect(")")
            return ("call", value, arguments)
        if kind == "op" and value == "(":
            node = self.nested(self.sum)
            self.expect(")")
            return node
        raise ExpressionError(f"unexpected '{value or 'end'}' in '{self.text}'")


def parse(text):
    """Parse an expression into a tree of tuples."""
    if not isinstance(text, str) or not text.strip():
        raise ExpressionError("expression is empty")
    if len(text) > MAX_LENGTH:
        raise ExpressionError(f"expression is longer than {MAX_LENGTH} characters")
    return _Parser(text).parse()


def unit_of(text):
    """The unit of a plain value such as `5 mm`, or None for anything else."""
    tokens = _tokenize(text)
    if [kind for kind, _ in tokens] in (["number", "name"], ["op", "number", "name"]):
        return tokens[-1][1]
    return None


def names(node):
    """Names of the dimensions an expression tree refers to, in order of appearance."""
    found = []

    def walk(item):
        if isinstance(item, list):
            for child in item:
                walk(child)
        elif isinstance(item, tuple):
            if item[0] == "name":
                if item[1] not in CONSTANTS and item[1] not in found:
                    found.append(item[1])
            elif item[0] != "num":
                for child in item[1:]:
                    walk(child)

    walk(node)
    return found


def check_name(name):
    """Raise unless `name` can be used as a dimension name."""
    if not isinstance(name, str) or not _NAME.match(name):
        raise ExpressionError("a name needs letters, digits and '_', and cannot start with a digit")
    if name in LENGTH_UNITS or name in ANGLE_UNITS or name in CONSTANTS or name in FUNCTIONS:
        raise ExpressionError(f"'{name}' is reserved for a unit, constant or function")


def _same(what, items):
    for item in items[1:]:
        if item.dims != items[0].dims:
            raise ExpressionError(f"cannot {what} {items[0].describe()} and {item.describe()}")


def _arity(name, items, count):
    if len(items) != count:
        raise ExpressionError(f"{name}() takes {count} argument{'s' if count > 1 else ''}")


def _trig(name, function):
    def call(items):
        _arity(name, items, 1)
        if items[0].dims != (0, 1):
            raise ExpressionError(f"{name}() needs an angle, such as 30 deg")
        return number(function(items[0].value))
    return call


def _inverse_trig(name, function):
    def call(items):
        _arity(name, items, 1)
        if not items[0].is_number:
            raise ExpressionError(f"{name}() needs a plain number")
        return Quantity(function(items[0].value), angle=Fraction(1))
    return call


def _atan2(items):
    _arity("atan2", items, 2)
    _same("compare", items)
    return Quantity(math.atan2(items[0].value, items[1].value), angle=Fraction(1))


def _sqrt(items):
    _arity("sqrt", items, 1)
    return Quantity(math.sqrt(items[0].value), items[0].length / 2, items[0].angle / 2)


def _abs(items):
    _arity("abs", items, 1)
    return Quantity(abs(items[0].value), *items[0].dims)


def _pick(name, function):
    def call(items):
        _same("compare", items)
        return function(items, key=lambda item: item.value)
    return call


def _whole(name, function):
    def call(items):
        _arity(name, items, 1)
        if not items[0].is_number:
            raise ExpressionError(
                f"{name}() needs a plain number; divide by a length first, as in {name}(w / 1 mm)")
        return number(function(items[0].value))
    return call


FUNCTIONS = {
    "sin": _trig("sin", math.sin),
    "cos": _trig("cos", math.cos),
    "tan": _trig("tan", math.tan),
    "asin": _inverse_trig("asin", math.asin),
    "acos": _inverse_trig("acos", math.acos),
    "atan": _inverse_trig("atan", math.atan),
    "atan2": _atan2,
    "sqrt": _sqrt,
    "abs": _abs,
    "min": _pick("min", min),
    "max": _pick("max", max),
    "floor": _whole("floor", math.floor),
    "ceil": _whole("ceil", math.ceil),
    "round": _whole("round", round),
}


def _power(base, exponent):
    if not exponent.is_number:
        raise ExpressionError("a power must be a plain number")
    if abs(exponent.value) > MAX_POWER:
        raise ExpressionError(f"a power cannot be larger than {MAX_POWER}")
    if base.value < 0 and not float(exponent.value).is_integer():
        raise ExpressionError("cannot raise a negative value to a fractional power")
    power = Fraction(exponent.value).limit_denominator(1000)
    return Quantity(base.value ** exponent.value, base.length * power, base.angle * power)


def _evaluate(node, lookup):
    kind = node[0]
    if kind == "num":
        return node[1]
    if kind == "name":
        return number(CONSTANTS[node[1]]) if node[1] in CONSTANTS else lookup(node[1])
    if kind == "neg":
        item = _evaluate(node[1], lookup)
        return Quantity(-item.value, *item.dims)
    if kind == "call":
        return FUNCTIONS[node[1]]([_evaluate(child, lookup) for child in node[2]])

    left, right = _evaluate(node[1], lookup), _evaluate(node[2], lookup)
    if kind == "+":
        _same("add", [left, right])
        return Quantity(left.value + right.value, *left.dims)
    if kind == "-":
        _same("subtract", [left, right])
        return Quantity(left.value - right.value, *left.dims)
    if kind == "*":
        return Quantity(left.value * right.value,
                        left.length + right.length, left.angle + right.angle)
    if kind == "/":
        return Quantity(left.value / right.value,
                        left.length - right.length, left.angle - right.angle)
    return _power(left, right)


def evaluate(node, lookup):
    """Evaluate a parsed expression. `lookup(name)` returns the `Quantity` of a dimension."""
    try:
        result = _evaluate(node, lookup)
    except ZeroDivisionError:
        raise ExpressionError("division by zero") from None
    except OverflowError:
        raise ExpressionError("the result is too large") from None
    except RecursionError:
        raise ExpressionError("the chain of dimensions is too long") from None
    except ParametricError:
        raise
    except ValueError as error:
        raise ExpressionError(f"value outside the range of a function ({error})") from None
    if not math.isfinite(result.value):
        raise ExpressionError("the result is not a finite number")
    return result
