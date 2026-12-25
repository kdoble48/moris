"""Drawing in Blender. Skipped when bpy is not installed."""

import json

import pytest

from moris_cad.measure import tools

bpy = pytest.importorskip("bpy")


def test_script_draws_and_replaces(tmp_path):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    annotations = [
        {"type": "dimension", "from": [0, 0, 0], "to": [2, 0, 0], "label": "2 m"},
        {"type": "dimension", "from": [0, 0, 0], "to": [0, 0, 0.001], "label": "it's \"thin\"\n"},
        {"type": "note", "at": [0, 1, 0], "label": "90°"},
    ]
    (tmp_path / "result.json").write_text(json.dumps({"annotations": annotations}))
    tools.annotation_script(str(tmp_path / "result.json"), str(tmp_path / "draw.py"), scale=0.5)
    for _ in range(2):  # drawing again must not pile up
        space = {}
        exec((tmp_path / "draw.py").read_text(), space)
        json.dumps(space["result"])
        assert space["result"]["drawn"] == 3
        assert len(bpy.data.collections["MORIS_DIMENSIONS"].objects) == space["result"]["objects"]
    texts = [o.data.body for o in bpy.data.objects if o.type == "FONT"]
    assert sorted(texts) == sorted(a["label"] for a in annotations)
    line = bpy.data.objects["dim_000"].data.splines[0]
    assert tuple(line.points[1].co)[:3] == (1, 0, 0)
