import json
import math
from pathlib import Path

import pytest

bpy = pytest.importorskip("bpy")

from moris_cad.parametric import FeatureError, Model  # noqa: E402
from moris_cad.parametric import build_bpy as bb  # noqa: E402

EXAMPLE = Path(__file__).parents[1] / "examples" / "plate.json"


@pytest.fixture(autouse=True)
def empty_scene():
    bb.disable_live_updates()
    bpy.ops.wm.read_factory_settings(use_empty=True)


def model():
    m = Model({"schema": "moris-cad/1", "name": "test", "units": "m", "dimension": 3})
    m.design["history"]["segments"] = 32
    return m


def assert_same_as_kernel(m):
    """Blender's modifiers and manifold3d must agree on the volume."""
    report = bb.sync(m)
    unit = {"mm": 1e-3, "m": 1.0}[m.design["units"]]
    expected = m.rebuild().volume * unit**3
    assert bb.volume(report["object"]) == pytest.approx(expected, rel=1e-4)
    return report


def test_plate_updates_in_place():
    m = Model.load(EXAMPLE)
    report = assert_same_as_kernel(m)
    plate = bpy.data.objects[report["object"]]
    assert plate.name == "plate"
    assert [mod.type for mod in plate.modifiers] == ["BOOLEAN"]
    assert plate.dimensions[0] == pytest.approx(0.1)          # 100 mm in a scene set to metres
    plate.modifiers.new("my bevel", "BEVEL").show_viewport = False
    plate.name = "renamed by the user"
    plate.data.materials.append(bpy.data.materials.new("paint"))

    m.set("hole_r", "6 mm")
    m.set("bolts", 9)
    report = assert_same_as_kernel(m)
    assert report["object"] == "renamed by the user"
    assert [mod.name for mod in plate.modifiers] == ["moris: part", "my bevel"]
    assert plate.data.materials[0].name == "paint"


def test_every_feature_matches_the_kernel():
    m = model()
    m.add("extrude", "ell", profile=[[0, 0], [4, 0], [4, 1], [1, 1], [1, 3], [0, 3]], height=1,
          origin=[1, 1, 0], axis=[0, 1, 1])
    m.add("primitive", "pin", kind="cylinder",
          params={"center": [2, 1.5, 0.5], "radius": 0.2, "height": 6, "axis": [0, 1, 1]})
    m.add("boolean", "cut", op="difference", target="ell", tools=["pin"])
    m.add("mirror", "pair", target="cut", point=[0.5, 0, 0], normal=[1, 0.2, 0])
    m.add("transform", "small", target="pair", scale=0.5, axis=[1, 1, 0], angle="25 deg",
          translate=[0, 0, 3], center=[1, 0, 0])
    m.add("mirror", "flipped", target="small", normal=[0, 1, 1], keep_original=False)
    m.add("pattern", "ring", pattern="circular", target="flipped", axis=[0, 0, 1],
          center=[-9, 0, 0], count=5, angle="200 deg")
    m.add("pattern", "rows", pattern="linear", target="ring", direction=[0, 0, 1], spacing=9,
          count=2)
    for feature in list(m.features):
        if feature["id"] == "pin":
            continue
        m.design["history"]["result"] = feature["id"]
        assert_same_as_kernel(m)
        result = bpy.data.objects[bb.sync(m)["object"]].evaluated_get(
            bpy.context.evaluated_depsgraph_get())
        corners = [result.matrix_world @ v.co for v in result.data.vertices]
        low, high = m.rebuild().bounds
        assert [min(c[i] for c in corners) for i in range(3)] == pytest.approx(low, abs=1e-4)
        assert [max(c[i] for c in corners) for i in range(3)] == pytest.approx(high, abs=1e-4)


def test_overlapping_copies_are_counted_once():
    m = model()
    m.add("primitive", "cube", kind="box", params={"size": [1, 1, 1]})
    m.add("pattern", "bar", pattern="linear", target="cube", direction=[1, 0, 0], spacing=0.6,
          count=4)
    assert_same_as_kernel(m)
    m.add("mirror", "wide", target="bar", point=[0.1, 0, 0], normal=[1, 0, 0])
    assert_same_as_kernel(m)


def test_a_body_used_twice_gets_its_own_object():
    m = model()
    m.add("primitive", "a", kind="box", params={"size": [2, 2, 2]})
    m.add("primitive", "b", kind="sphere", params={"radius": 1, "center": [1, 1, 1]})
    m.add("boolean", "left", op="difference", target="a", tools=["b"])
    m.add("boolean", "both", op="intersection", target="a", tools=["b"])
    m.add("pattern", "far", pattern="linear", target="both", direction=[1, 0, 0], spacing=5,
          count=2)
    m.add("boolean", "sum", op="union", target="left", tools=["far"])
    assert_same_as_kernel(m)


def test_edits_in_blender_come_back():
    m = Model.load(EXAMPLE)
    bb.sync(m)
    bb.holder()["dim hole_r"] = 5.0
    bb.holder()["dim bolt_r"] = 1.0             # computed, so ignored
    changed, report = bb.refresh()
    assert report["changed"] == ["hole_r"]
    assert changed.design["parameters"]["hole_r"]["value"] == 5.0
    assert bb.holder()["dim bolt_r"] == pytest.approx(35)
    area = 32 * math.sin(2 * math.pi / 64) * 25
    assert bb.volume("plate") == pytest.approx((1e4 - 6 * area) * 10e-9, rel=1e-4)


def test_a_bad_edit_is_undone():
    bb.sync(Model.load(EXAMPLE))
    before = bb.volume("plate")
    bb.holder()["dim bolts"] = 0
    with pytest.raises(FeatureError):
        bb.refresh()
    assert bb.holder()["dim bolts"] == 6
    assert bb.volume("plate") == pytest.approx(before)


def test_live_updates():
    bb.sync(Model.load(EXAMPLE))
    before = bb.volume("plate")
    bb.enable_live_updates()
    bb.holder()["dim hole_r"] = 6.0
    bb.holder().update_tag()                    # the properties panel does this itself
    bpy.context.view_layer.update()
    assert bb.volume("plate") < before
    assert json.loads(bb.holder()["moris_design"])["parameters"]["hole_r"]["value"] == 6.0


def test_removed_features_leave_nothing_behind():
    m = Model.load(EXAMPLE)
    bb.sync(m)
    mine = bpy.data.objects.new("mine", None)
    bpy.context.scene.collection.objects.link(mine)
    del m.features[1:]
    m.design["history"].pop("result")
    bb.sync(m)
    assert sorted(o.name for o in bpy.data.objects) == ["MORIS_DIMENSIONS", "mine", "plate"]
    assert len(bpy.data.objects["plate"].modifiers) == 0


def test_moving_an_object_by_hand_is_reported():
    m = Model.load(EXAMPLE)
    bb.sync(m)
    bpy.data.objects["plate"].location.x = 1
    assert "moved by hand" in bb.sync(m)["warnings"][0]
    assert bb.sync(m)["warnings"] == []


def test_history_survives_saving_the_blend_file(tmp_path):
    bb.sync(Model.load(EXAMPLE))
    bpy.ops.wm.save_as_mainfile(filepath=str(tmp_path / "a.blend"))
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.wm.open_mainfile(filepath=str(tmp_path / "a.blend"))
    m, changed = bb.read()
    assert changed == []
    assert [f["id"] for f in m.features] == ["plate", "bolt_hole", "bolt_holes", "part"]
