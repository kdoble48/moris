import copy
import math

import numpy as np
import pytest

from moris_cad.sketch import ConflictError, Sketch, SketchError, solve
from moris_cad.sketch.equations import Equations

from .helpers import EXAMPLE, rectangle


def distance(sketch, a, b):
    return math.dist(sketch.points[a], sketch.points[b])


def test_example_bracket_is_fully_constrained():
    solution = solve(Sketch.load(EXAMPLE))
    assert solution.report.status == "fully constrained"
    assert solution.report.degrees_of_freedom == 0
    points = solution.sketch.points
    assert points["c"] == pytest.approx((0.08, 0.01))
    assert points["m"] == pytest.approx((0.018, 0.018))
    assert points["h2"] == pytest.approx((0.005, 0.045))
    assert solution.sketch.entities["hole_back"].radius == pytest.approx(0.0025)


def test_changing_a_dimension_moves_only_what_depends_on_it():
    sketch = Sketch.load(EXAMPLE)
    before = solve(sketch).sketch.points
    after = solve(sketch, {"width": 0.12}).sketch.points
    assert after["b"] == pytest.approx((0.12, 0))
    assert after["h1"] == pytest.approx((0.105, 0.005))
    for name in ("a", "d", "e", "f", "g", "h2"):
        assert after[name] == pytest.approx(before[name], abs=1e-9)
    assert sketch.parameters["width"]["value"] == 0.08


@pytest.mark.parametrize("factor", [0.01, 100, 1e4])
def test_dimensions_far_from_the_drawing(factor):
    points = solve(rectangle(2 * factor, factor)).sketch.points
    assert points["c"] == pytest.approx((2 * factor, factor))


def test_drawing_far_from_the_origin():
    points = solve(rectangle(2, 1, x=1000, y=-500)).sketch.points
    assert points["c"] == pytest.approx((1002, -499), abs=1e-6)


def test_every_constraint_kind_holds_on_a_solved_sketch():
    s = Sketch()
    for name, x, y in [
        ("o", 0, 0), ("a", 3, 0.2), ("b", 2, 2), ("c", 5, 1), ("d", 6, 4), ("m", 1, 1),
        ("p", 4, 0.3), ("q", 7, 1), ("k", -3, 3), ("n", -5, 1),
    ]:  # fmt: skip
        s.point(name, x, y)
    s.line("base", "o", "a")
    s.line("slope", "o", "b")
    s.line("other", "c", "d")
    s.circle("wheel", "k", 0.8)
    s.circle("small", "n", 0.7)
    s.constrain("fixed", "o")
    s.constrain("horizontal", "base")
    s.constrain("angle", "base", "slope", value=30)
    s.constrain("distance", "slope", value=4)
    s.constrain("equal", "base", "slope")
    s.constrain("parallel", "slope", "other")
    s.constrain("distance", "c", "slope", value=2)
    s.constrain("distance", "other", value=1.5)
    s.constrain("distance_x", "o", "c", value=5)
    s.constrain("midpoint", "m", "slope")
    s.constrain("coincident", "p", "base")
    s.constrain("distance", "p", "a", value=1)
    s.constrain("vertical", "q", "c")
    s.constrain("distance_y", "q", "d", value=2)
    s.constrain("diameter", "wheel", value=2)
    s.constrain("tangent", "wheel", "small")
    s.constrain("radius", "small", value=0.5)
    s.constrain("distance_y", "o", "k", value=3)
    s.constrain("distance_x", "k", "o", value=3)
    s.constrain("horizontal", "n", "k")
    solution = solve(s)
    r, p = solution.sketch, solution.sketch.points
    assert solution.report.status == "fully constrained"
    assert p["b"] == pytest.approx((4 * math.cos(math.pi / 6), 2))
    assert p["a"] == pytest.approx((4, 0))
    assert p["m"] == pytest.approx((p["b"][0] / 2, 1))
    assert distance(r, "c", "d") == pytest.approx(1.5)
    slope = np.subtract(p["b"], p["o"]) / 4
    other = np.subtract(p["d"], p["c"]) / 1.5
    assert abs(slope[0] * other[1] - slope[1] * other[0]) < 1e-9
    assert abs(slope[0] * p["c"][1] - slope[1] * p["c"][0]) == pytest.approx(2)
    assert p["q"][0] == pytest.approx(p["c"][0])
    assert p["k"] == pytest.approx((-3, 3))
    assert distance(r, "k", "n") == pytest.approx(1.5)


def test_a_full_circle_can_be_tangent_to_a_line_and_inside_another_circle():
    s = rectangle(4, 4)
    s.point("k", 1.5, 1.2)
    s.point("n", 1.2, 1.4)
    s.circle("big", "k", 0.9)
    s.circle("little", "n", 0.2)
    s.constrain("tangent", "big", "bottom")
    s.constrain("tangent", "left", "big")
    s.constrain("radius", "big", value=1)
    s.constrain("tangent", "big", "little")
    s.constrain("radius", "little", value=0.25)
    s.constrain("horizontal", "n", "k")
    r = solve(s).sketch
    assert r.points["k"] == pytest.approx((1, 1))
    assert r.points["n"] == pytest.approx((0.25, 1))


def test_tangent_at_a_joint_made_by_a_coincident_constraint():
    s = Sketch()
    for name, x, y in [("a", 0, 0), ("b", 2, 0.1), ("b2", 2.1, 0), ("c", 2, 1), ("d", 3, 1.1)]:
        s.point(name, x, y)
    s.line("run", "a", "b")
    s.arc("bend", "c", "b2", "d")
    s.constrain("fixed", "a")
    s.constrain("horizontal", "run")
    s.constrain("distance", "run", value=2)
    s.constrain("coincident", "b", "b2")
    s.constrain("tangent", "run", "bend")
    s.constrain("radius", "bend", value=1)
    s.constrain("horizontal", "c", "d")
    solution = solve(s)
    assert solution.report.status == "fully constrained"
    assert solution.sketch.points["d"] == pytest.approx((3, 1))


def test_derivatives_match_finite_differences():
    system = Equations(Sketch.load(EXAMPLE))
    rows = list(range(len(system.equations)))
    x = system.start + 0.01 * np.random.default_rng(3).uniform(-1, 1, len(system.start))
    numeric = np.empty((len(rows), len(x)))
    for i in range(len(x)):
        step = np.zeros(len(x))
        step[i] = 1e-6
        numeric[:, i] = (system.residual(x + step, rows) - system.residual(x - step, rows)) / 2e-6
    assert np.abs(numeric - system.jacobian(x, rows)).max() < 1e-6


# ---- explanations ----


def test_under_constrained_names_what_can_move():
    s = rectangle()
    del s.constraints["width"]
    report = solve(s).report
    assert (report.status, report.degrees_of_freedom) == ("under-constrained", 1)
    assert "1 dimension or constraint is missing" in report.messages[0]
    assert "Point 'b' can still move left and right" in report.messages[0]
    assert "point 'c' can still move left and right" in report.messages[0]
    assert "'a'" not in report.messages[0]


def test_unpinned_sketch_says_the_whole_thing_moves():
    s = rectangle()
    del s.constraints["origin"]
    report = solve(s).report
    assert report.degrees_of_freedom == 2
    assert report.free == ["The whole sketch can still slide: fix a point."]


def test_sketch_that_can_turn():
    s = Sketch()
    s.point("a", 0, 0)
    s.point("b", 1, 0.3)
    s.line("l", "a", "b")
    s.constrain("fixed", "a")
    s.constrain("distance", "l", value=1)
    report = solve(s).report
    assert report.degrees_of_freedom == 1
    assert report.free[0].startswith("The whole sketch can still turn")
    assert len(report.free) == 1


def test_loose_circle_radius_is_named():
    s = rectangle()
    s.point("k", 1, 0.5)
    s.circle("hole", "k", 0.1)
    s.constrain("fixed", "k")
    assert "The radius of 'hole' can still change." in solve(s).report.free


def test_over_constrained_but_consistent_solves_and_names_the_extra():
    s = rectangle()
    s.constrain("distance", "right", value=1, name="again")
    solution = solve(s)
    assert solution.report.status == "over-constrained"
    assert list(solution.report.redundant) == ["again"]
    assert "height" in solution.report.redundant["again"]
    assert "'again' (distance of right = 1) already follows from" in solution.report.messages[0]
    assert solution.sketch.points["c"] == pytest.approx((2, 1))


def test_conflict_is_named_with_the_value_the_rest_gives():
    s = rectangle()
    s.constrain("distance", "right", value=1.5, name="again")
    with pytest.raises(ConflictError) as caught:
        solve(s)
    assert "again" in caught.value.constraints
    assert "height" in caught.value.constraints
    assert "width" not in caught.value.constraints
    assert "'again' (distance of right = 1.5) conflicts with" in str(caught.value)
    assert "already makes it 1 m, not 1.5 m" in str(caught.value)


def test_conflict_between_directions():
    s = rectangle()
    s.constrain("angle", "bottom", "right", value=80, name="lean")
    with pytest.raises(ConflictError) as caught:
        solve(s)
    assert set(caught.value.constraints) == {"flat", "right_up", "lean"}
    assert "already makes it 90 degrees, not 80 degrees" in str(caught.value)


def test_impossible_triangle_is_a_conflict():
    s = Sketch()
    s.point("a", 0, 0)
    s.point("b", 1, 0)
    s.point("c", 0.5, 1)
    s.line("ab", "a", "b")
    s.line("bc", "b", "c")
    s.line("ca", "c", "a")
    for name, value in (("ab", 1), ("bc", 1), ("ca", 5)):
        s.constrain("distance", name, value=value, name=f"len_{name}")
    with pytest.raises(ConflictError) as caught:
        solve(s)
    assert set(caught.value.constraints) == {"len_ab", "len_bc", "len_ca"}
    assert "already makes" not in str(caught.value)


def test_a_long_chain_of_dimensions_that_does_not_add_up():
    """A staircase whose left side disagrees with the sum of its steps."""
    steps = 6
    corners = [(0, 0), (steps, 0)]
    for i in range(steps):
        corners += [(steps - i, i + 1), (steps - i - 1, i + 1)]
    s = Sketch()
    for i, (x, y) in enumerate(corners):
        s.point(f"p{i}", x + 0.1 * (i % 3), y - 0.1 * (i % 2))
    count = len(corners)
    for i in range(count):
        s.line(f"l{i}", f"p{i}", f"p{(i + 1) % count}")
        s.constrain("vertical" if i % 2 else "horizontal", f"l{i}")
    s.constrain("fixed", "p0")
    for i in range(1, count - 1, 2):
        s.constrain("distance", f"l{i}", value=1, name=f"rise_{i}")
    s.constrain("distance", f"l{count - 1}", value=steps + 1, name="side")
    with pytest.raises(ConflictError) as caught:
        solve(s)
    assert {"side", "rise_1", "rise_3"} <= set(caught.value.constraints)
    assert "already makes it 6 m, not 7 m" in str(caught.value)
    assert " more. " in str(caught.value)


def test_a_line_may_not_vanish_to_satisfy_constraints():
    s = rectangle()
    s.constrain("coincident", "a", "b", name="pinch")
    with pytest.raises(ConflictError) as caught:
        solve(s)
    assert "pinch" in caught.value.constraints


def test_special_position_is_not_called_redundant():
    s = Sketch()
    s.point("a", 0, 0)
    s.point("b", 1, 0.2)
    s.point("c", 2, 0)
    s.constrain("fixed", "a")
    s.constrain("fixed", "c")
    s.constrain("distance", "a", "b", value=1)
    s.constrain("distance", "b", "c", value=1, name="tight")
    solution = solve(s)
    assert solution.report.redundant == {}
    assert any("only just holds" in message for message in solution.report.messages)


def test_too_large_a_fillet_is_reported():
    solution = None
    try:
        solution = solve(Sketch.load(EXAMPLE), {"fillet": 0.09})
    except ConflictError:
        pytest.fail("The equations can be met, so this is not a conflict.")
    assert any("folds back on itself" in message for message in solution.report.messages)


# ---- bad input ----


@pytest.mark.parametrize(
    "call, text",
    [
        (lambda s: s.constrain("glued", "a", "b"), "unknown kind 'glued'"),
        (lambda s: s.constrain("distance", "a", "z", value=1), "'z', which does not exist"),
        (lambda s: s.constrain("parallel", "a", "bottom"), "needs line and line"),
        (lambda s: s.constrain("distance", "a", "b", value=-1), "must be positive"),
        (lambda s: s.constrain("distance", "a", "b"), "must be a finite number"),
        (lambda s: s.constrain("distance", "a", "b", value=float("nan")), "finite number"),
        (lambda s: s.constrain("distance", "a", "b", value={"$param": "w"}), "named 'w'"),
        (lambda s: s.constrain("horizontal", "top", value=3), "does not take a value"),
        (lambda s: s.line("bottom", "a", "b"), "used twice"),
        (lambda s: solve(s, {"nope": 1}), "named 'nope'"),
    ],
)
def test_mistakes_are_explained(call, text):
    s = rectangle()
    with pytest.raises(SketchError, match=text):
        call(s)
    assert len(s.constraints) == 7


def test_file_round_trip_keeps_unknown_keys(tmp_path):
    data = Sketch.load(EXAMPLE).to_dict() | {"note": {"by": "someone"}}
    sketch = Sketch.from_dict(copy.deepcopy(data))
    sketch.save(tmp_path / "s.json")
    assert Sketch.load(tmp_path / "s.json").to_dict() == data


def test_malformed_files_are_explained(tmp_path):
    (tmp_path / "s.json").write_text("{")
    with pytest.raises(SketchError, match="not valid JSON"):
        Sketch.load(tmp_path / "s.json")
    with pytest.raises(SketchError, match="schema"):
        Sketch.from_dict({})
    with pytest.raises(SketchError, match="missing 'points'"):
        Sketch.from_dict({"schema": "moris-cad-sketch/1"})
