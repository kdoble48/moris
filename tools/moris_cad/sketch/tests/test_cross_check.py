"""Compare with SolveSpace, an independent solver. Skipped when it is not installed.

`python-solvespace` is GPL, so it may only ever be used here.
"""

import pytest

from moris_cad.sketch import Sketch, solve

slvs = pytest.importorskip("python_solvespace")


def solvespace(sketch: Sketch, drawn: Sketch):
    system = slvs.SolverSystem()
    system.set_group(1)
    plane = system.create_2d_base()
    normal = system.add_normal_3d(1, 0, 0, 0)
    system.set_group(2)  # The plane is given, not solved for.
    items = {name: system.add_point_2d(x, y, plane) for name, (x, y) in drawn.points.items()}
    for e in drawn.entities.values():
        points = [items[name] for name in e.points]
        if e.kind == "line":
            items[e.id] = system.add_line_2d(*points, plane)
        elif e.kind == "arc":
            items[e.id] = system.add_arc(normal, *points, plane)
        else:
            items[e.id] = system.add_circle(
                normal, points[0], system.add_distance(e.radius, plane), plane
            )
    for c in sketch.constraints.values():
        of = [items[name] for name in c.of]
        value = sketch.value_of(c) if c.value is not None else None
        if c.kind == "fixed":
            system.dragged(of[0], plane)
        elif c.kind in ("horizontal", "vertical", "parallel", "perpendicular", "equal"):
            getattr(system, c.kind)(*of, plane)
        elif c.kind == "tangent":
            line, arc = c.of
            ends = drawn.entities[line].points
            at_end = drawn.entities[arc].points[2] in ends
            system.add_constraint(
                slvs.Constraint.ARC_LINE_TANGENT, plane, 0.0, slvs.Entity.NONE, slvs.Entity.NONE,
                items[arc], items[line], other=int(at_end),
            )  # fmt: skip
        elif c.kind == "distance":
            ends = [items[name] for name in drawn.entities[c.of[0]].points]
            system.distance(*ends, value, plane)
        elif c.kind == "radius":
            system.diameter(of[0], 2 * value)
        elif c.kind == "diameter":
            system.diameter(of[0], value)
        else:
            raise NotImplementedError(c.kind)
    flag = system.solve()
    points = {name: system.params(items[name].params) for name in drawn.points}
    return flag, system.dof(), points


@pytest.mark.parametrize("width, fillet", [(0.08, 0.008), (0.11, 0.004), (0.06, 0.012)])
def test_same_bracket(width, fillet):
    from .helpers import EXAMPLE

    sketch = Sketch.load(EXAMPLE)
    # SolveSpace has no direct match for the hole positions, so leave the holes out.
    sketch.constraints = {
        name: c for name, c in sketch.constraints.items() if not name.startswith("hole_b")
    }
    sketch.set_parameters({"width": width, "fillet": fillet})
    ours = solve(sketch)
    flag, freedom, theirs = solvespace(sketch, sketch)
    assert flag == slvs.ResultFlag.OKAY
    assert freedom == ours.report.degrees_of_freedom == 4
    for name in "abcdefgm":
        assert ours.sketch.points[name] == pytest.approx(theirs[name], abs=1e-8)
