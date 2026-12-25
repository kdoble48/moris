"""Measurements against exact values."""

import numpy as np
import pytest

from moris_cad.measure import measure
from moris_cad.measure.design import Design, DesignError
from moris_cad.measure.proximity import surface_distance
from moris_cad.measure.solids import Shapes

PI = np.pi
STEEL = {"steel": {"density": 7850.0}, "aluminium": {"density": 2700.0}}


def shapes(*solids, folder=".", **keys):
    data = {"schema": "moris-cad/1", "units": "m", "materials": STEEL, "solids": list(solids), **keys}
    return Shapes(Design(data, folder))


def solid(name, kind, material="steel", **params):
    return {"id": name, "kind": kind, "material": material, "params": params}


def cylinder_inertia(m, r, h):
    return [m * (3 * r**2 + h**2) / 12] * 2 + [m * r**2 / 2]


@pytest.mark.parametrize(
    ("kind", "params", "volume", "area", "inertia"),
    [
        ("box", {"size": [1, 2, 3]}, 6, 22, [6 * 13 / 12, 6 * 10 / 12, 6 * 5 / 12]),
        ("cylinder", {"radius": 0.5, "height": 2}, PI / 2, 2.5 * PI, cylinder_inertia(PI / 2, 0.5, 2)),
        ("cone", {"radius": 1, "height": 2}, 2 * PI / 3, PI * (1 + 5**0.5), None),
        ("sphere", {"radius": 1}, 4 * PI / 3, 4 * PI, [8 * PI / 15] * 3),
        ("capsule", {"radius": 0.5, "height": 3}, PI / 6 + PI / 2, 3 * PI, None),
        ("capsule", {"radius": 0.5, "height": 1}, PI / 6, PI, None),
        ("ellipsoid", {"size": [2, 4, 6]}, 8 * PI, None, [8 * PI * x / 5 for x in (13, 10, 5)]),
        ("torus", {"major_radius": 2, "minor_radius": 0.5}, PI**2, 4 * PI**2, None),
    ],
)
def test_primitives_match_exact_values(kind, params, volume, area, inertia):
    center = [10, -20, 30]
    result = measure.properties(shapes(solid("s", kind, center=center, **params)))
    tolerance = result["tolerance"]["volume"]
    assert tolerance <= 0.004 * volume
    assert abs(result["volume"] - volume) <= tolerance + 1e-12
    assert result["mass"] == pytest.approx(7850 * result["volume"])
    if area:
        assert result["area"] == pytest.approx(area, rel=2e-3)
    if inertia:
        assert np.array(result["inertia"]) == pytest.approx(7850 * np.diag(inertia), rel=3e-3, abs=1e-6)
    if kind != "cone":
        assert result["centroid"] == pytest.approx(center, abs=1e-9)


def test_cone_points_along_its_axis():
    result = measure.properties(shapes(solid("s", "cone", radius=1, height=4, axis=[1, 0, 0])))
    assert result["centroid"] == pytest.approx([-1, 0, 0], abs=1e-9)
    assert result["bounding_box"]["min"][0] == pytest.approx(-2)


def test_axis_rotates_a_solid():
    result = measure.properties(shapes(solid("s", "cylinder", radius=0.1, height=10, axis=[1, 1, 0])))
    assert result["bounding_box"]["size"] == pytest.approx([10.1 / 2**0.5 + 0.1 / 2**0.5] * 2 + [0.2], rel=2e-3)


def test_mass_and_inertia_in_millimeters():
    meters = measure.properties(shapes(solid("s", "box", size=[1, 2, 3], center=[5, 0, 0])))
    small = measure.properties(shapes(solid("s", "box", size=[1000, 2000, 3000], center=[5000, 0, 0]), units="mm"))
    assert small["mass"] == pytest.approx(meters["mass"])
    assert np.array(small["inertia"]) == pytest.approx(np.array(meters["inertia"]), abs=1e-6)
    assert small["center_of_mass"] == pytest.approx([5000, 0, 0])


def test_two_materials_and_overlap_in_a_union():
    s = shapes(
        solid("a", "box", size=[2, 1, 1]),
        solid("b", "box", "aluminium", size=[2, 1, 1], center=[1, 0, 0]),
    )
    result = measure.properties(s)
    assert result["volume"] == pytest.approx(3)
    assert result["mass"] == pytest.approx(2 * 7850 + 2700)
    assert result["center_of_mass"][0] == pytest.approx(1.5 * 2700 / result["mass"])
    # the parallel axis theorem for the two pieces, about y
    masses, places = np.array([2 * 7850, 2700]), np.array([0.0, 1.5])
    own = masses * (np.array([4, 1]) + 1) / 12
    expected = (own + masses * (places - result["center_of_mass"][0]) ** 2).sum()
    assert result["inertia"][1][1] == pytest.approx(expected)


def test_missing_density_gives_no_mass():
    result = measure.properties(shapes(solid("s", "box", "wood", size=[1, 1, 1])))
    assert result["mass"] is None and result["inertia"] is None
    assert result["missing_density"] == ["wood"]


def test_parameters_and_nested_csg():
    data = {
        "parameters": {"r": {"value": 0.25}},
        "solids": [
            solid("body", "box", size=[1, 1, 1]),
            solid("hole", "cylinder", radius={"$param": "r"}, height=2),
            solid("half", "plane", center=[0, 0, 0], axis=[1, 0, 0]),
        ],
        "csg": {"op": "intersection", "args": [{"op": "difference", "args": ["body", "hole"]}, "half"]},
        "domain": {"origin": [-2, -2, -2], "size": [4, 4, 4], "elements": [8, 8, 8]},
    }
    result = measure.properties(Shapes(Design(data)))
    assert result["volume"] == pytest.approx(0.5 - PI * 0.0625 / 2, rel=1e-3)
    assert result["centroid"][0] < 0  # a plane is solid on the side opposite to its normal
    changed = measure.properties(Shapes(Design(data, parameters={"r": 0.1})))
    assert changed["volume"] == pytest.approx(0.5 - PI * 0.01 / 2, rel=1e-3)
    with pytest.raises(DesignError, match="unknown parameter 'x'"):
        Design(data, parameters={"x": 1})


CUBE = """v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 1 0 1
v 1 1 1
v 0 1 1
f 4 3 2 1
f 5/1 6/1 7/1 8/1
f 1//1 2//1 6//1 5//1
f 2 3 7 6
f 3 4 8 7
"""


def test_mesh_file(tmp_path):
    (tmp_path / "cube.obj").write_text(CUBE + "f 4 1 5 8\n")
    s = shapes({"id": "c", "kind": "mesh", "file": "cube.obj"}, folder=tmp_path)
    result = measure.properties(s)
    assert result["volume"] == pytest.approx(1, abs=1e-12)
    assert result["tolerance"]["length"] == 0


@pytest.mark.parametrize(
    ("last_face", "message"),
    [("", "not closed"), ("f 8 5 1 4\n", "consistently oriented"), ("f 4 1 5 99\n", "missing vertex")],
)
def test_broken_mesh_is_rejected(tmp_path, last_face, message):
    (tmp_path / "cube.obj").write_text(CUBE + last_face)
    s = shapes({"id": "c", "kind": "mesh", "file": "cube.obj"}, folder=tmp_path)
    with pytest.raises(DesignError, match=message):
        measure.properties(s)


def test_distance_between_solids():
    s = shapes(
        solid("a", "sphere", radius=1),
        solid("b", "sphere", radius=0.5, center=[2, 2, 1]),
        solid("c", "box", size=[1, 1, 1], center=[0, 0, 5]),
        solid("d", "box", size=[1, 1, 1], center=[1, 0, 5]),
        solid("e", "sphere", radius=0.2),
    )
    result = measure.distance(s, "a", "b")
    assert abs(result["distance"] - 1.5) <= result["tolerance"]
    assert result["from"] == pytest.approx([2 / 3, 2 / 3, 1 / 3], abs=0.05)
    assert measure.distance(s, "c", "d")["distance"] == 0
    assert not measure.distance(s, "c", "d")["interferes"]  # contact is not an overlap
    assert measure.distance(s, "a", "e")["interferes"]  # a solid inside another one


def test_distance_to_points_and_faces():
    s = shapes(
        solid("a", "box", size=[2, 2, 2]),
        regions=[{"id": "top", "kind": "fixed", "solid": "a",
                  "selector": {"type": "plane", "point": [0, 0, 1], "normal": [0, 0, 1]}}],
    )
    assert measure.distance(s, [0, 0, 0], [3, 4, 0])["distance"] == 5
    outside = measure.distance(s, "a", [2, 0.3, 0.2])
    assert outside["distance"] == pytest.approx(1) and not outside["point_inside"]
    assert outside["from"] == pytest.approx([1, 0.3, 0.2])
    inside = measure.distance(s, [0.9, 0, 0], "a")
    assert inside["distance"] == pytest.approx(0.1) and inside["point_inside"]
    assert measure.distance(s, {"region": "top"}, [0, 0, -1])["distance"] == pytest.approx(2)


def test_surface_distance_matches_brute_force():
    random = np.random.default_rng(3)
    for _ in range(20):
        first = random.random((12, 1, 3)) + 0.3 * random.random((12, 3, 3))
        second = random.random((15, 1, 3)) + 0.3 * random.random((15, 3, 3)) + [1.4, 0, 0]
        value, (p, q) = surface_distance(first, second)
        assert np.linalg.norm(p - q) == pytest.approx(value, abs=1e-12)
        weights = random.dirichlet([0.4] * 3, 400)
        a, b = ((weights @ t).reshape(-1, 3) for t in (first, second))
        sampled = np.sqrt(((a[:, None] - b[None, ::4]) ** 2).sum(axis=2).min())
        assert value <= sampled + 1e-12
        assert sampled < value + 0.1


def test_crossing_triangles_have_no_distance():
    first = np.array([[[-1.0, -1, 0], [1, -1, 0], [0, 1, 0]]])
    second = np.array([[[0.0, 0, -1], [0, 0, 1], [5, 5, 0]]])
    assert surface_distance(first, second)[0] == 0


def test_interference():
    s = shapes(solid("a", "box", size=[1, 1, 1]), solid("b", "box", size=[1, 1, 1], center=[0.9, 0, 0]))
    result = measure.interference(s, "a", "b")
    assert result["volume"] == pytest.approx(0.1)
    assert result["centroid"] == pytest.approx([0.45, 0, 0])
    assert not measure.interference(s, "a", {"op": "difference", "args": ["b", "a"]})["interferes"]


def test_angle():
    s = shapes(solid("a", "box", size=[2, 2, 2]))
    top = {"solid": "a", "selector": {"type": "plane", "point": [0, 0, 1], "normal": [0, 0, 1]}}
    side = {"solid": "a", "selector": {"type": "plane", "point": [1, 0, 0], "normal": [1, 0, 0]}}
    assert measure.angle(s, top, side)["between_directions"] == pytest.approx(90)
    result = measure.angle(s, top, [1, 0, -1])
    assert result["between_directions"] == pytest.approx(135)
    assert result["between_planes"] == pytest.approx(45)
    everything = {"solid": "a", "selector": {"type": "box", "min": [-2] * 3, "max": [2] * 3}}
    with pytest.raises(DesignError, match="not flat"):
        measure.angle(s, top, everything)


def test_radius_of_a_hole_in_a_mesh(tmp_path):
    source = shapes(
        solid("body", "box", size=[2, 2, 1]),
        solid("hole", "cylinder", radius=0.3, height=3, center=[0.2, 0.1, 0]),
        csg={"op": "difference", "args": ["body", "hole"]},
    )
    mesh = source.shape().to_mesh64()
    lines = ["v {:.17g} {:.17g} {:.17g}".format(*v) for v in mesh.vert_properties]
    lines += ["f {} {} {}".format(*(int(i) + 1 for i in f)) for f in mesh.tri_verts]
    (tmp_path / "part.obj").write_text("\n".join(lines))
    s = shapes({"id": "part", "kind": "mesh", "file": "part.obj"}, folder=tmp_path)
    wall = {"solid": "part", "selector": {"type": "box", "min": [-0.2, -0.3, -1], "max": [0.6, 0.5, 1]}}
    result = measure.radius(s, wall)
    assert result["kind"] == "cylinder" and result["hole"]
    assert result["radius"] == pytest.approx(0.3)
    assert result["axis"] == pytest.approx([0, 0, 1], abs=1e-9)
    assert result["center"][:2] == pytest.approx([0.2, 0.1])


def test_radius_of_other_surfaces():
    s = shapes(
        solid("ball", "sphere", radius=2, center=[1, 2, 3]),
        solid("rod", "cylinder", radius=0.5, height=4, axis=[0, 2, 0]),
        solid("block", "box", size=[1, 2, 3]),
        solid("cone", "cone", radius=1, height=1),
    )
    ball = measure.radius(s, {"solid": "ball", "selector": {"type": "box", "min": [0, 0, 3.2], "max": [3, 4, 6]}})
    assert ball["kind"] == "sphere" and not ball["hole"]
    assert ball["radius"] == pytest.approx(2) and ball["center"] == pytest.approx([1, 2, 3])
    top = {"solid": "block", "selector": {"type": "plane", "point": [0, 0, 1.5], "normal": [0, 0, 1]}}
    with pytest.raises(DesignError, match="flat"):
        measure.radius(s, top)
    side = {"solid": "cone", "selector": {"type": "box", "min": [-2, -2, -2], "max": [2, 2, 2]}}
    with pytest.raises(DesignError, match="neither"):
        measure.radius(s, side)
    rod = measure.radius(s, "rod")
    assert rod["radius"] == 0.5 and rod["axis"] == [0, 1, 0]
    line = rod["annotations"][0]
    assert np.linalg.norm(np.subtract(line["to"], line["from"])) == pytest.approx(0.5)
    with pytest.raises(DesignError, match="pick round faces"):
        measure.radius(s, "block")


def thinnest(s, **options):
    result = measure.wall_thickness(s, **options)
    place = result["places"][0]
    return result["minimum"], 0.5 * (np.array(place["from"]) + place["to"]), result


def test_box_has_no_false_thin_corners():
    value, middle, result = thinnest(shapes(solid("a", "box", size=[1, 2, 3])))
    assert value == pytest.approx(1)
    assert middle == pytest.approx([0, 0, 0], abs=0.1)


def test_wall_between_hole_and_side():
    s = shapes(
        solid("body", "box", size=[2, 2, 1]),
        solid("hole", "cylinder", radius=0.3, height=3, center=[0.65, 0.2, 0]),
        csg={"op": "difference", "args": ["body", "hole"]},
    )
    value, middle, _ = thinnest(s)
    assert value == pytest.approx(0.05, abs=1e-9)
    assert middle[:2] == pytest.approx([0.975, 0.2], abs=0.02)


def test_material_under_a_v_notch():
    notch = solid("notch", "box", size=[0.4, 3, 0.4], center=[0, 0, 0.5], axis=[1, 0, 1])
    s = shapes(solid("plate", "box", size=[4, 1, 1]), notch, csg={"op": "difference", "args": ["plate", "notch"]})
    value, middle, _ = thinnest(s)
    assert value == pytest.approx(1 - 0.2 * 2**0.5)
    assert middle[0] == pytest.approx(0, abs=1e-6)


def test_slot_width():
    s = shapes(
        solid("a", "box", size=[1, 1, 1]),
        solid("slot", "box", size=[0.03, 2, 0.5], center=[0.1, 0, 0.5]),
        csg={"op": "difference", "args": ["a", "slot"]},
    )
    value, middle, _ = thinnest(s, gaps=True)
    assert value == pytest.approx(0.03)
    assert middle[0] == pytest.approx(0.1)


def test_thickness_is_the_same_in_every_direction_and_scale():
    for axis in ([0, 0, 1], [1, 2, 3], [-1, 0.1, 0]):
        for scale in (1e-3, 1.0, 1e4):
            s = shapes(solid("a", "box", size=[scale, scale, 0.01 * scale], axis=axis, center=[3 * scale, 0, 0]))
            assert thinnest(s)[0] == pytest.approx(0.01 * scale, rel=1e-6)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ({"schema": "moris-cad/2"}, "unsupported schema"),
        ({"dimension": 2}, "3D"),
        ({"units": "parsec"}, "unknown units"),
        ({"csg": {"op": "xor", "args": ["a"]}}, "unknown Boolean operation"),
        ({"csg": "b"}, "unknown solid 'b'"),
        ({"solids": [solid("a", "sphere", radius=-1)]}, "must be positive"),
        ({"solids": [solid("a", "capsule", radius=1, height=1)]}, "at least twice"),
        ({"solids": [solid("a", "plane")]}, "needs a 'domain'"),
    ],
)
def test_unusable_designs_are_refused(change, message):
    data = {"solids": [solid("a", "box", size=[1, 1, 1])]} | change
    with pytest.raises(DesignError, match=message):
        measure.properties(Shapes(Design(data)))
