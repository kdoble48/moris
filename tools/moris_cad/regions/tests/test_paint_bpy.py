import json
import math

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")

from moris_cad.regions import emulate, paint_bpy, plan  # noqa: E402
from moris_cad.regions.obj import read_obj, write_obj  # noqa: E402


@pytest.fixture()
def scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    return bpy.context.scene


def _grid_cube(name="body", cuts=3, size=2.0):
    bpy.ops.mesh.primitive_cube_add(size=size)
    obj = bpy.context.active_object
    obj.name = name
    bpy.ops.object.mode_set(mode="EDIT")
    bpy.ops.mesh.select_all(action="SELECT")
    bpy.ops.mesh.subdivide(number_cuts=cuts)
    bpy.ops.object.mode_set(mode="OBJECT")
    return obj


def _polys(obj, test):
    return [p.index for p in obj.data.polygons if test(p.center, p.normal)]


def _tri_sets(obj):
    data = paint_bpy.read_painted(obj)
    out = {}
    for rid, info in data["regions"].items():
        cen = data["vertices"][data["triangles"][info["triangles"]]].mean(axis=1)
        out[rid] = (info["kind"], {tuple(np.round(c, 6)) for c in cen})
    return out


def test_names():
    assert paint_bpy.parse_name("moris:fixed:clamp") == ("fixed", "clamp")
    assert paint_bpy.parse_name("moris:traction:push.001") == ("traction", "push")
    assert paint_bpy.parse_name("moris:glue:x") is None and paint_bpy.parse_name("Material") is None
    with pytest.raises(ValueError):
        paint_bpy.region_name("fixed", "a:b")


def test_units(scene):
    scene.unit_settings.system, scene.unit_settings.scale_length = "METRIC", 1.0
    assert paint_bpy._unit_scale({"units": "um"}) == pytest.approx(1e6)
    assert paint_bpy._unit_scale({"units": "mm"}) == pytest.approx(1e3)
    with pytest.raises(ValueError, match="unknown design units"):
        paint_bpy._unit_scale({"units": "furlong"})


def test_three_ways_to_paint_round_trip(scene, tmp_path):
    obj = _grid_cube()
    left = _polys(obj, lambda c, n: n.x < -0.9)
    top_patch = _polys(obj, lambda c, n: n.z > 0.9 and c.x > 0)
    front = _polys(obj, lambda c, n: n.y < -0.9)
    paint_bpy.paint(obj, "clamp", "fixed", left, method="attribute")
    paint_bpy.paint(obj, "push", "traction", top_patch, method="material", value=[0, 0, -1000.0])
    paint_bpy.paint(obj, "warm", "heat_flux", front, method="vertex_group", value=50.0)
    before = _tri_sets(obj)
    assert {k: v[0] for k, v in before.items()} == {"clamp": "fixed", "push": "traction", "warm": "heat_flux"}
    assert len(before["clamp"][1]) == 32 and len(before["push"][1]) == 16 and len(before["warm"][1]) == 32

    design_path = tmp_path / "design.json"
    design_path.write_text(json.dumps({
        "schema": "moris-cad/1", "name": "cube", "units": "m", "dimension": 3, "future_key": [1, 2],
        "solids": [], "regions": [{"id": "other", "kind": "fixed", "solid": "elsewhere",
                                    "selector": {"type": "face_ids", "ids": [0]}}]}))
    summary = paint_bpy.export_regions(obj, str(design_path))
    assert summary["wrote_obj"] and summary["regions"]["clamp"] == {"kind": "fixed", "faces": 32, "selector": "plane"}
    assert summary["regions"]["push"]["selector"] == "box"
    design = json.loads(design_path.read_text())
    assert design["future_key"] == [1, 2] and design["regions"][0]["id"] == "other"
    by = {r["id"]: r for r in design["regions"]}
    assert by["push"]["value"] == [0, 0, -1000.0] and by["warm"]["value"] == 50.0
    assert by["push"]["painted_with"] == ["material"]
    text = (tmp_path / "body.obj").read_text()
    assert "/" not in text and all(len(line.split()) == 4 for line in text.splitlines())

    # the way back: wipe the paint, apply the design, and the same faces are painted again
    paint_bpy.clear_paint(obj)
    assert paint_bpy.read_painted(obj)["regions"] == {}
    back = paint_bpy.apply_regions(obj, str(design_path))
    assert back["unmatched"] == 0 and back["regions"]["clamp"]["polygons"] == len(left)
    assert _tri_sets(obj) == before
    assert json.loads(obj["moris_regions"])["push"]["value"] == [0, 0, -1000.0]

    # exporting again changes nothing but the record of how each region is painted now
    paint_bpy.export_regions(obj, str(design_path))
    strip = lambda rs: [{k: v for k, v in r.items() if k != "painted_with"} for r in rs]
    assert strip(json.loads(design_path.read_text())["regions"]) == strip(design["regions"])


def test_existing_obj_in_another_triangle_order_and_transformed_object(scene, tmp_path):
    obj = _grid_cube(cuts=2)
    obj.location = (0.5, -0.25, 1.0)
    obj.rotation_euler = (0.3, 0.2, math.radians(40))
    obj.scale = (1.5, 1.0, 0.5)
    bpy.context.view_layer.update()
    paint_bpy.paint(obj, "clamp", "fixed", _polys(obj, lambda c, n: n.x < -0.9))
    data = paint_bpy.read_painted(obj)
    rng = np.random.default_rng(3)
    order = rng.permutation(len(data["triangles"]))
    write_obj(tmp_path / "body.obj", data["vertices"], data["triangles"][order][:, [1, 2, 0]])
    design_path = tmp_path / "design.json"
    design_path.write_text(json.dumps({"schema": "moris-cad/1", "name": "c", "units": "m", "dimension": 3,
                                       "solids": [{"id": "body", "kind": "mesh", "file": "body.obj"}]}))
    summary = paint_bpy.export_regions(obj, str(design_path), geometric=False)
    assert not summary["wrote_obj"]
    ids = json.loads(design_path.read_text())["regions"][0]["selector"]["ids"]
    expected = sorted(np.flatnonzero(np.isin(order, data["regions"]["clamp"]["triangles"])).tolist())
    assert ids == expected and len(ids) == 18
    # a file that is not this object is refused
    v, f = read_obj(tmp_path / "body.obj")
    write_obj(tmp_path / "body.obj", v + 0.3, f)
    with pytest.raises(ValueError, match="does not match"):
        paint_bpy.export_regions(obj, str(design_path))


def test_paint_survives_boolean_and_plan_isolates_it(scene, tmp_path):
    obj = _grid_cube(cuts=3)
    bpy.ops.mesh.primitive_cylinder_add(radius=0.35, depth=4.0, vertices=24)
    cutter = bpy.context.active_object
    cutter.hide_render = True
    mod = obj.modifiers.new("hole", "BOOLEAN")
    mod.operation, mod.object, mod.solver = "DIFFERENCE", cutter, "EXACT"
    paint_bpy.paint(obj, "clamp", "fixed", _polys(obj, lambda c, n: n.x < -0.9))
    paint_bpy.paint(obj, "push", "traction", _polys(obj, lambda c, n: n.x > 0.9 and c.z > 0), value=[0, 0, -1.0])
    design_path = tmp_path / "design.json"
    summary = paint_bpy.export_regions(obj, str(design_path))
    assert summary["regions"]["clamp"]["faces"] > 0 and summary["regions"]["push"]["faces"] > 0
    design = json.loads(design_path.read_text())
    design["domain"] = {"origin": [-1.5, -1.5, -1.5], "size": [3, 3, 3], "elements": [30, 30, 30]}
    p, ctx = plan.plan_regions(design, tmp_path, tmp_path)
    by = {e["id"]: e for e in p["regions"]}
    assert by["clamp"]["area"] == pytest.approx(4.0) and by["push"]["area"] == pytest.approx(2.0)
    assert by["clamp"]["side_sets"] == ["iside_b0_0_b1_2"] and by["push"]["side_sets"] == ["iside_b0_0_b1_3"]
    report = emulate.sampled_test(p, ctx, samples=3000)
    assert report["accuracy"] == 1.0, report
