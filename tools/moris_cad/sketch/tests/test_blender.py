import shutil

import pytest

from moris_cad.sketch.tools import TOOLS

from .helpers import EXAMPLE

bpy = pytest.importorskip("bpy")


def test_solid_appears_and_updates_in_blender(tmp_path):
    from moris_cad.sketch.sketch_bpy import show_design

    shutil.copy(EXAMPLE, tmp_path / "bracket.sketch.json")
    design = str(tmp_path / "design.json")
    TOOLS["sketch_extrude"](
        design, "body", str(tmp_path / "bracket.sketch.json"), 0.02, material="steel"
    )
    shown = show_design(design)["objects"]
    body = bpy.data.objects[shown[0]["object"]]
    assert body.dimensions.x == pytest.approx(0.08)
    assert body["moris_id"] == "body" and body["moris_material"] == "steel"
    body.modifiers.new("soft", "BEVEL")
    count = len(bpy.data.meshes)

    TOOLS["sketch_rebuild"](design, {"width": 0.1})
    show_design(design)
    bpy.context.view_layer.update()
    assert max(v.co.x for v in body.data.vertices) == pytest.approx(0.1)
    assert "soft" in body.modifiers
    assert len(bpy.data.meshes) == count
    base = list(body["moris_faces"]).index("base")
    numbers = [item.value for item in body.data.attributes["moris_face"].data]
    below = [f for f, n in zip(body.data.polygons, numbers) if n == base]
    assert below and all(f.normal.y == pytest.approx(-1) for f in below)
