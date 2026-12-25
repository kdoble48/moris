import math
import re

import pytest

from moris_cad.parametric import expressions as ex
from moris_cad.parametric.errors import CycleError, ExpressionError, ParameterError
from moris_cad.parametric.parameters import Parameters


def dimensions(units="mm", **values):
    parameters = Parameters({}, units)
    for name, value in values.items():
        parameters.set(name, value)
    return parameters


@pytest.mark.parametrize("text, expected", [
    ("1 + 2 * 3", 7),
    ("-2 ^ 2", -4),
    ("2 ^ 3 ^ 2", 512),
    ("2 ** -1", 0.5),
    ("8 / 4 / 2", 1),
    ("10 mm / 1 cm", 1),
    ("sin(30 deg) + cos(pi * 1 rad)", -0.5),
    ("max(1, 3, 2) - min(4, 5)", -1),
    ("ceil(10.2) + floor(1.9) + round(2.6)", 15),
    ("sqrt((3 mm)^2 + (4 mm)^2) / 1 mm", 5),
    ("atan2(1 m, 1 m) / 1 deg", 45),
    (".5e1", 5),
])
def test_values(text, expected):
    result = ex.evaluate(ex.parse(text), None)
    assert result.is_number
    assert result.value == pytest.approx(expected)


@pytest.mark.parametrize("text, message", [
    ("", "empty"),
    ("1 +", "unexpected 'end'"),
    ("(1", "expected ')'"),
    ("1 2", "unexpected '2'"),
    ("5 furlong", "unknown unit 'furlong'"),
    ("5 mm^2", "write (5 mm)^2"),
    ("1 / 0", "division by zero"),
    ("1e300 * 1e300", "finite"),
    ("sqrt(-1)", "outside the range"),
    ("(-8) ^ 0.5", "fractional power"),
    ("9 ^ 99", "power"),
    ("1 mm + 1", "cannot add a length and a plain number"),
    ("sin(30)", "needs an angle"),
    ("__import__('os')", "unexpected character"),
    ("open(1)", "unknown function 'open'"),
    ("(1).__class__", "unexpected character '.'"),
    ("a[0]", "unexpected character"),
    ("1 if 1 else 2", "unknown unit 'if'"),
    ("(" * 200 + "1" + ")" * 200, "nested too deeply"),
    ("1+" * 400 + "1", "longer than"),
])
def test_rejected(text, message):
    with pytest.raises(ExpressionError, match=re.escape(message)):
        ex.evaluate(ex.parse(text), lambda name: ex.number(1))


def test_dimensions_follow_each_other():
    p = dimensions(wall_t="3 mm", rib_t="wall_t * 0.6", draft="2 deg", n=4)
    p.refresh()
    assert p.table["rib_t"]["value"] == pytest.approx(1.8)
    assert p.table["wall_t"]["unit"] == "mm"
    assert p.table["draft"]["value"] == pytest.approx(math.radians(2))
    p.set("wall_t", "1 cm")
    p.refresh()
    assert p.table["rib_t"]["value"] == pytest.approx(6)


def test_values_are_stored_in_design_units():
    p = dimensions("in", a="25.4 mm", b=2, c="a + b", d="c * c / 1 in")
    assert p.refresh() == pytest.approx({"a": 1, "b": 2, "c": 3, "d": 9})


def test_cycle_names_the_loop():
    p = dimensions(a="1 mm", b="a", c="b")
    p.set("a", "c * 2")
    with pytest.raises(CycleError) as error:
        p.refresh()
    assert error.value.path == ["a", "c", "b", "a"]


def test_errors_name_the_dimension():
    p = dimensions(a="1 mm")
    p.set("b", "a * missing", kind="length")
    with pytest.raises(ParameterError, match="'b': there is no dimension named 'missing'"):
        p.refresh()
    p.set("b", "a * a")
    with pytest.raises(ParameterError, match="expected a length, got an area"):
        p.refresh()


@pytest.mark.parametrize("options, message", [
    ({"value": "5 mm", "max": "4 mm"}, "above its maximum 4"),
    ({"value": "5 mm", "min": 6}, "below its minimum 6"),
    ({"value": "5 mm", "min": 6, "max": 4}, "min 6 is above max 4"),
    ({"value": "5 mm", "design_variable": True}, "needs both min and max"),
    ({"value": "other", "min": 0, "max": 9, "design_variable": True}, "computed from other"),
    ({"value": 2.5, "kind": "count"}, "whole number"),
    ({"value": 45, "kind": "angle"}, "needs a unit, such as '45 deg'"),
    ({"value": "45", "kind": "angle"}, "needs a unit"),
])
def test_bounds_and_kinds(options, message):
    p = dimensions(other="1 mm")
    with pytest.raises(ParameterError, match=message):
        p.set("x", **options)
        p.refresh()


@pytest.mark.parametrize("name", ["mm", "pi", "sin", "2a", "a b", "a.b", ""])
def test_reserved_and_invalid_names(name):
    with pytest.raises(ParameterError):
        dimensions().set(name, 1)


def test_long_chains_do_not_crash():
    p = dimensions(d0="1 mm")
    for i in range(1, 2000):
        p.table[f"d{i}"] = {"kind": "length", "expr": f"d{i - 1}"}
    p.table["d0"], first = {"kind": "length", "expr": "d1999"}, p.table["d0"]
    with pytest.raises((ParameterError, CycleError)):
        p.refresh()
    p.table["d0"] = first
    p.refresh()
    assert p.table["d1999"]["value"] == pytest.approx(1)
