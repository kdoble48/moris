"""Exports of real Blender scenes."""

import json
import math

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")

from moris_cad.export import ExportError  # noqa: E402
from moris_cad.export.checks import check_mesh  # noqa: E402
from moris_cad.export.extract_bpy import export_scene  # noqa: E402
from moris_cad.export.obj import read_obj  # noqa: E402
from moris_cad.export.tools import check_obj_file, export_blend_file, export_code_for_blender  # noqa: E402


@pytest.fixture(autouse=True)
def empty_scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)


def add(shape, name, **options):
    getattr(bpy.ops.mesh, f"primitive_{shape}_add")(**options)
    bpy.context.object.name = name
    return bpy.context.object


def add_drilled_cube():
    """A 2 x 1 x 0.5 block, turned 30 degrees, with a square hole through its thickness."""
    cutter = add("cube", "cutter", size=1)
    body = add("cube", "body", size=1)
    for o, scale in ((body, (2, 1, 0.5)), (cutter, (0.4, 0.4, 2))):
        o.scale = scale
        o.rotation_euler = (0, 0, math.radians(30))
        o.location = (1, 2, 3)
    m = body.modifiers.new("hole", "BOOLEAN")
    m.object, m.operation, m.solver = cutter, "DIFFERENCE", "EXACT"
    return body, cutter


def drilled_bounds():
    c, s = math.cos(math.radians(30)), math.sin(math.radians(30))
    half = np.array([c + 0.5 * s, s + 0.5 * c, 0.25])
    return np.array([[1, 2, 3] - half, [1, 2, 3] + half])


def test_scaled_rotated_cube_with_hole(tmp_path):
    add_drilled_cube()
    report = export_scene(tmp_path, ["body"])
    v, t = read_obj(tmp_path / "body.obj")
    result = check_mesh(v, t)
    assert result.ok
    assert result.volume == pytest.approx(1 - 0.4 * 0.4 * 0.5, rel=1e-5)
    assert np.allclose([v.min(axis=0), v.max(axis=0)], drilled_bounds(), atol=1e-5)
    assert report["solids"][0]["mesh"]["volume"] == pytest.approx(0.92, rel=1e-5)


@pytest.mark.parametrize("units, factor", [("m", 1e-3), ("mm", 1.0)])
def test_scene_units(tmp_path, units, factor):
    settings = bpy.context.scene.unit_settings
    settings.system, settings.scale_length = "METRIC", 0.001
    add_drilled_cube()
    export_scene(tmp_path, ["body"], units=units)
    v, t = read_obj(tmp_path / "body.obj")
    assert check_mesh(v, t).volume == pytest.approx(0.92 * factor**3, rel=1e-5)
    assert np.allclose([v.min(axis=0), v.max(axis=0)], drilled_bounds() * factor, atol=1e-5 * factor)
    assert json.loads((tmp_path / "design.json").read_text())["units"] == units


def test_missing_face_is_rejected_and_repaired(tmp_path):
    body = add("cube", "lid less")
    import bmesh

    bm = bmesh.new()
    bm.from_mesh(body.data)
    bm.faces.ensure_lookup_table()
    bm.faces.remove(bm.faces[0])
    bm.to_mesh(body.data)
    bm.free()
    out = tmp_path / "out"
    with pytest.raises(ExportError, match=r"'lid less': 4 open edges .*hole") as error:
        export_scene(out)
    assert "repair option" in str(error.value)
    assert not out.exists()
    report = export_scene(out, repair=True)
    assert report["solids"][0]["mesh"]["volume"] == pytest.approx(8)
    assert any("filled a hole" in n for n in report["notes"])


def test_mirrored_object_keeps_outward_normals(tmp_path):
    add("cone", "horn").scale = (-1, 2, 1)
    assert export_scene(tmp_path)["solids"][0]["mesh"]["volume"] > 0


def test_round_hole_has_no_flat_triangles(tmp_path):
    drill = add("cylinder", "drill", vertices=48, radius=0.4, depth=5)
    drill.rotation_euler = (0.3, 0.2, 0)
    body = add("cube", "body")
    bevel = body.modifiers.new("bevel", "BEVEL")
    bevel.width, bevel.segments = 0.1, 3
    m = body.modifiers.new("hole", "BOOLEAN")
    m.object, m.solver = drill, "EXACT"
    assert export_scene(tmp_path, ["body"])["solids"][0]["mesh"]["ok"]


def test_collection_is_used_and_cutters_are_skipped(tmp_path):
    body, cutter = add_drilled_cube()
    add("cube", "elsewhere", location=(9, 9, 9))
    group = bpy.data.collections.new("MORIS")
    bpy.context.scene.collection.children.link(group)
    group.objects.link(body)
    group.objects.link(cutter)
    body["moris_id"], body["moris_material"] = "block", "steel"
    report = export_scene(tmp_path, name="part")
    design = json.loads((tmp_path / "design.json").read_text())
    assert design["solids"] == [{"id": "block", "kind": "mesh", "file": "block.obj", "material": "steel"}]
    assert design["csg"] == "block" and design["name"] == "part"
    assert any("Boolean operand" in n for n in report["notes"])


SHAPES = {
    "cylinder": ("cylinder", dict(radius=0.5, depth=3, vertices=7), dict(radius=0.5, height=3)),
    "cone": ("cone", dict(radius1=1, radius2=0, depth=2), dict(radius=1, height=2)),
    "sphere": ("uv_sphere", dict(radius=0.7), dict(radius=0.7)),
    "torus": ("torus", dict(major_radius=2, minor_radius=0.25), dict(major_radius=2, minor_radius=0.25)),
}


@pytest.mark.parametrize("kind", SHAPES)
def test_marked_primitives(tmp_path, kind):
    shape, options, expected = SHAPES[kind]
    o = add(shape, "p", **options)
    o.location, o.rotation_euler, o.scale = (1, 2, 3), (0, math.radians(90), 0), (2, 2, 2)
    o["moris_kind"] = kind
    solid = export_scene(tmp_path)["solids"][0]
    assert solid["kind"] == kind and not list(tmp_path.glob("*.obj"))
    params = solid["params"]
    assert params.pop("center") == pytest.approx([1, 2, 3], abs=1e-5)
    if kind != "sphere":
        assert params.pop("axis") == pytest.approx([1, 0, 0], abs=1e-6)
    assert params == pytest.approx({k: 2 * x for k, x in expected.items()}, rel=1e-4)


def test_wedge_is_not_a_box(tmp_path):
    wedge = add("cylinder", "wedge", vertices=3)
    wedge["moris_kind"] = "box"
    with pytest.raises(ExportError, match="marked as a box"):
        export_scene(tmp_path)


def test_ellipsoid_and_plane(tmp_path):
    o = add("uv_sphere", "egg", radius=1)
    o.scale, o["moris_kind"] = (1, 2, 3), "ellipsoid"
    p = add("plane", "floor", location=(0, 0, -1))
    p["moris_kind"] = "plane"
    egg, floor = export_scene(tmp_path, ["egg", "floor"])["solids"]
    assert egg["params"]["size"] == pytest.approx([2, 4, 6], rel=1e-4)
    assert floor["params"] == {"center": [0, 0, -1], "axis": [0, 0, 1]}


def test_all_problems_are_listed_at_once(tmp_path):
    squashed = add("cylinder", "squashed")
    squashed.scale, squashed["moris_kind"] = (1, 2, 1), "cylinder"
    add("cube", "odd")["moris_kind"] = "blob"
    add("cube", "a.b")
    add("cube", "a b")
    with pytest.raises(ExportError) as error:
        export_scene(tmp_path / "out", ["squashed", "odd", "a.b", "a b"])
    text = str(error.value)
    assert "marked as a cylinder" in text and "'blob'" in text and "same id 'a_b'" in text
    assert not (tmp_path / "out").exists()


def test_units_cannot_change_under_an_existing_design(tmp_path):
    add("cube", "body")
    export_scene(tmp_path, units="mm")
    with pytest.raises(ExportError, match="existing design uses mm"):
        export_scene(tmp_path, units="m")
    assert export_scene(tmp_path)["units"] == "mm"


def test_agent_tools(tmp_path):
    add_drilled_cube()
    blend = tmp_path / "part one.blend"
    bpy.ops.wm.save_as_mainfile(filepath=str(blend))
    done = export_blend_file(str(blend), str(tmp_path / "a"), ["body"], "mm")
    assert done["status"] == "ok", done
    assert done["solids"][0]["mesh"]["volume"] == pytest.approx(0.92e9, rel=1e-5)
    assert check_obj_file(str(tmp_path / "a" / "body.obj"))["ok"]
    assert "no object named" in export_blend_file(str(blend), str(tmp_path / "a"), ["x"])["error"]
    assert export_blend_file("missing.blend", str(tmp_path / "a"))["status"] == "failed"

    scope = {}
    exec(export_code_for_blender(str(tmp_path / "b"), ["body"])["code"], scope)
    assert scope["result"]["status"] == "ok"


def test_design_is_valid_for_core(tmp_path):
    core = pytest.importorskip("moris_cad.core")
    add_drilled_cube()
    ball = add("uv_sphere", "ball", location=(5, 0, 0))
    ball["moris_kind"] = "sphere"
    export_scene(tmp_path, ["body", "ball"])
    assert len(core.load_design(tmp_path / "design.json", check_files=True).solids) == 2
