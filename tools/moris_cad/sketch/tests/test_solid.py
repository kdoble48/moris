import math

import pytest

from moris_cad.sketch import ProfileError, Sketch, SketchError, solve
from moris_cad.sketch.files import write_mesh_obj, write_outline_obj
from moris_cad.sketch.profile import build_profile
from moris_cad.sketch.solid import Placement, extrude, revolve

from .helpers import EXAMPLE, read_like_moris, rectangle

BRACKET_AREA = 0.08 * 0.01 + 0.05 * 0.01 + (1 - math.pi / 4) * 0.008**2 - 2 * math.pi * 0.0025**2


def test_bracket_area_and_volume():
    profile = build_profile(solve(Sketch.load(EXAMPLE)).sketch, 1e-6)
    assert profile.outer_count == 1 and len(profile.loops) == 3
    assert profile.area == pytest.approx(BRACKET_AREA, rel=1e-9)
    mesh = extrude(profile, 0.02)
    assert mesh.open_edges() == 0
    assert mesh.exact_volume == pytest.approx(BRACKET_AREA * 0.02, rel=1e-9)
    assert mesh.volume == pytest.approx(BRACKET_AREA * 0.02, rel=1e-3)
    assert set(mesh.faces) >= {"cap:start", "cap:end", "base", "corner", "hole_back"}
    members = sorted(i for part in mesh.faces.values() for i in part)
    assert members == list(range(len(mesh.triangles)))


def test_faces_point_at_the_entity_that_made_them():
    mesh = extrude(build_profile(solve(rectangle()).sketch), 3, symmetric=True)
    for i in mesh.faces["top"]:
        assert mesh.vertices[mesh.triangles[i]][:, 1] == pytest.approx([1, 1, 1])
    assert mesh.vertices[:, 2].min() == -1.5
    assert mesh.volume == pytest.approx(6)


def test_placement_keeps_volume_and_orientation():
    profile = build_profile(solve(rectangle()).sketch)
    mesh = extrude(profile, 1, Placement((1, 2, 3), (0, 1, 0), (1, 0, 0)))
    assert mesh.volume == pytest.approx(2)
    assert mesh.vertices.min(axis=0) == pytest.approx((1, 2, 3))
    assert mesh.vertices.max(axis=0) == pytest.approx((2, 4, 4))
    with pytest.raises(SketchError, match="along its normal"):
        extrude(profile, 1, Placement(normal=(1, 0, 0)))


@pytest.mark.parametrize("x", [3, -5])
@pytest.mark.parametrize("side", [1, -1])
@pytest.mark.parametrize("angle", [360, 90, 270])
def test_revolved_ring(side, angle, x):
    s = solve(rectangle(2, 1, x=x)).sketch
    # Turning the axis around must not turn the solid inside out.
    mesh = revolve(build_profile(s), (0, 0), (0, side), angle, tolerance=1e-4)
    expected = math.pi * (25 - 9) * angle / 360
    assert mesh.open_edges() == 0
    assert mesh.exact_volume == pytest.approx(expected)
    assert mesh.volume == pytest.approx(expected, rel=1e-3)


@pytest.mark.parametrize("angle", [360, 120])
def test_revolved_sphere_touches_the_axis(angle):
    s = Sketch()
    s.point("c", 0, 0)
    s.point("south", 0, -1)
    s.point("north", 0, 1)
    s.arc("half", "c", "south", "north")
    s.line("axis", "north", "south")
    mesh = revolve(build_profile(s, 1e-4), (0, 0), (0, 1), angle, tolerance=1e-4)
    expected = 4 / 3 * math.pi * angle / 360
    assert mesh.exact_volume == pytest.approx(expected)
    assert mesh.volume == pytest.approx(expected, rel=1e-3)
    assert "axis" not in mesh.faces


def test_revolve_refuses_bad_axes():
    profile = build_profile(solve(rectangle()).sketch)
    with pytest.raises(ProfileError, match="crosses the revolve axis"):
        revolve(profile, (1, 0), (0, 1))
    # A square standing on its corner touches the axis at one point.
    d = Sketch()
    for name, x, y in (("w", 0, 0), ("s", 1, -1), ("e", 2, 0), ("n", 1, 1)):
        d.point(name, x, y)
    for a, b in ("ws", "se", "en", "nw"):
        d.line(a + b, a, b)
    with pytest.raises(ProfileError, match="single point"):
        revolve(build_profile(d), (0, 0), (0, 1))


def test_nested_loops_alternate_between_material_and_hole():
    s = solve(rectangle(10, 10)).sketch
    s.point("k", 5, 5)
    s.circle("hole", "k", 3)
    s.circle("island", "k", 1)
    profile = build_profile(s, 1e-4)
    assert profile.outer_count == 2
    assert profile.area == pytest.approx(100 - 9 * math.pi + math.pi)
    assert extrude(profile, 1).volume == pytest.approx(profile.area, rel=1e-3)


def test_vertices_in_a_straight_line_stay_watertight():
    s = Sketch()
    corners = [(0, 0), (1, 0), (2, 0), (3, 0), (3, 3), (2, 3), (1, 3), (0, 3)]
    for i, (x, y) in enumerate(corners):
        s.point(f"p{i}", x, y)
    for i in range(8):
        s.line(f"l{i}", f"p{i}", f"p{(i + 1) % 8}")
    for i, (x, y) in enumerate([(1, 1), (2, 1), (2, 2), (1, 2)]):
        s.point(f"h{i}", x, y)
    for i in range(4):
        s.line(f"k{i}", f"h{i}", f"h{(i + 1) % 4}")
    mesh = extrude(build_profile(s), 1)
    assert mesh.open_edges() == 0
    assert mesh.volume == pytest.approx(8)


def test_bad_outlines_are_explained():
    s = rectangle()
    del s.entities["top"]
    with pytest.raises(ProfileError, match="open at 'c' and 'd'"):
        build_profile(s)

    s = rectangle()
    s.line("diagonal", "a", "c")
    with pytest.raises(ProfileError, match="More than two lines"):
        build_profile(s)
    s.entities["diagonal"].construction = True
    build_profile(s)

    s = solve(rectangle()).sketch
    s.points["b"], s.points["c"] = s.points["c"], s.points["b"]
    with pytest.raises(ProfileError, match="cross or touch"):
        build_profile(s)

    s = solve(rectangle()).sketch
    s.point("k", 2, 0.5)
    s.circle("hole", "k", 0.2)
    with pytest.raises(ProfileError, match="'hole' and 'right' cross or touch"):
        build_profile(s)


def test_a_folded_fillet_does_not_become_a_solid():
    with pytest.raises(ProfileError, match="folds back on itself"):
        build_profile(solve(Sketch.load(EXAMPLE), {"fillet": 0.09}).sketch)


def test_outline_obj_is_2d_and_matches_the_repository_example(tmp_path):
    rhombus = next(
        parent / "projects/GEN/SDF/test/data/rhombus.obj"
        for parent in EXAMPLE.parents
        if (parent / "projects/GEN").is_dir()
    )
    dimension, points, faces = read_like_moris(rhombus)
    assert dimension == 2

    s = Sketch()
    for i, (x, y) in enumerate(points):
        s.point(f"p{i}", x, y)
    for i in range(4):
        s.line(f"l{i}", f"p{i}", f"p{(i + 1) % 4}")
    parts = write_outline_obj(tmp_path / "r.obj", build_profile(s))
    assert read_like_moris(tmp_path / "r.obj") == (dimension, points, faces)
    assert parts["l2"] == [2]


def test_mesh_obj_reads_back(tmp_path):
    mesh = extrude(build_profile(solve(Sketch.load(EXAMPLE)).sketch), 0.02)
    write_mesh_obj(tmp_path / "b.obj", mesh)
    dimension, points, faces = read_like_moris(tmp_path / "b.obj")
    assert dimension == 3
    assert (len(points), len(faces)) == (len(mesh.vertices), len(mesh.triangles))


def test_details_lost_in_single_precision_are_refused(tmp_path):
    mesh = extrude(build_profile(solve(rectangle(1e-3, 1e-3, x=1e6)).sketch), 1)
    with pytest.raises(SketchError, match="single precision"):
        write_mesh_obj(tmp_path / "b.obj", mesh)
