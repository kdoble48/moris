"""Boolean modifier stacks from a real (windowless) Blender scene."""

import json

import numpy as np
import pytest

bpy = pytest.importorskip("bpy")
pytest.importorskip("manifold3d")

from moris_cad.csg import Design, compile_design  # noqa: E402
from moris_cad.csg.modifiers_bpy import csg_from_object, update_design  # noqa: E402
from moris_cad.csg.validate import validate_design  # noqa: E402


def _add(kind, name, location=(0, 0, 0), scale=(1, 1, 1), rotation=(0, 0, 0), **kw):
    getattr(bpy.ops.mesh, f"primitive_{kind}_add")(location=location, rotation=rotation, **kw)
    obj = bpy.context.active_object
    obj.name, obj.scale = name, scale
    return obj


def _boolean(obj, operand, operation):
    m = obj.modifiers.new(f"{operation}_{operand.name}", "BOOLEAN")
    m.object, m.operation, m.solver = operand, operation, "EXACT"
    return m


def _evaluated_volume(obj):
    import bmesh

    ev = obj.evaluated_get(bpy.context.evaluated_depsgraph_get())
    bm = bmesh.new()
    bm.from_mesh(ev.to_mesh())
    bm.transform(ev.matrix_world)
    bmesh.ops.triangulate(bm, faces=bm.faces)
    vol = bm.calc_volume(signed=False)
    bm.free()
    return vol


@pytest.fixture()
def scene():
    bpy.ops.wm.read_factory_settings(use_empty=True)
    body = _add("cube", "Body", scale=(1.0, 0.75, 0.5), rotation=(0, 0, 0.3))
    hole = _add("cylinder", "Hole", location=(0.3, 0, 0), radius=0.3, depth=3, vertices=48)
    boss = _add("uv_sphere", "Boss.001", location=(-0.9, 0, 0.3), radius=0.5, segments=32, ring_count=16)
    slot = _add("cube", "Slot", location=(-0.9, 0, 0.6), scale=(0.15, 1.0, 0.3))
    boss["moris_material"] = "alu"
    body.data.materials.append(bpy.data.materials.new("steel"))
    _boolean(boss, slot, "DIFFERENCE")  # nested: the boss is itself cut
    _boolean(body, hole, "DIFFERENCE")
    _boolean(body, boss, "UNION")
    _boolean(body, hole, "DIFFERENCE")  # the same operand used a second time
    bpy.context.view_layer.update()
    return body


def test_stack_becomes_tree(scene, tmp_path):
    res = csg_from_object("Body", str(tmp_path))
    assert res["csg"] == {"op": "difference", "args": [
        {"op": "union", "args": [{"op": "difference", "args": ["Body", "Hole"]},
                                  {"op": "difference", "args": ["Boss_001", "Slot"]}]}, "Hole"]}
    solids = {s["id"]: s for s in res["solids"]}
    assert list(solids) == ["Body", "Hole", "Boss_001", "Slot"]
    assert solids["Body"]["material"] == "steel" and solids["Boss_001"]["material"] == "alu"
    assert all(len(m.modifiers) and m.modifiers[0].show_viewport for m in [scene])  # modifiers restored
    first = (tmp_path / "Body.obj").read_text().splitlines()
    assert sum(l.startswith("v ") for l in first) == 8 and sum(l.startswith("f ") for l in first) == 12


def test_tree_matches_blender_result(scene, tmp_path):
    out = update_design(str(tmp_path / "design.json"), "Body")
    assert out["warnings"] == []
    d = Design.load(tmp_path / "design.json")
    res = validate_design(d, samples=8000)
    assert res["mismatches"] == {"field_tree": 0, "phase_table": 0}
    total = sum(v["manifold3d"] for v in res["volumes"].values())
    assert total == pytest.approx(_evaluated_volume(scene), rel=1e-4)  # Blender's own Boolean result
    c = compile_design(d)
    assert c.strategy == "phase_table" and c.phase_names == ["steel", "alu", "void"]
    assert json.loads((tmp_path / "design.json").read_text())["schema"] == "moris-cad/1"


def test_trailing_modifier_and_cycle(scene):
    scene.modifiers.new("Bevel", "BEVEL")
    assert any("Bevel" in w for w in csg_from_object("Body")["warnings"])
    _boolean(bpy.data.objects["Slot"], scene, "UNION")
    with pytest.raises(ValueError, match="cycle"):
        csg_from_object("Body")
