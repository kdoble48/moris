import json
import subprocess
import sys
from pathlib import Path

from moris_cad.regions import tools
from moris_cad.regions.obj import write_obj
from moris_cad.regions.tests import shapes

TOOLS_DIR = str(Path(__file__).resolve().parents[3])


def _write(tmp_path):
    v, f = shapes.box([0, 0, 0], [2, 1, 1], 4)
    write_obj(tmp_path / "body.obj", v, f)
    design = {
        "schema": "moris-cad/1", "name": "bar", "units": "m", "dimension": 3, "keep_me": True,
        "solids": [{"id": "body", "kind": "mesh", "file": "body.obj"}],
        "regions": [
            {"id": "clamp", "kind": "fixed", "solid": "body",
             "selector": {"type": "plane", "point": [-1, 0, 0], "normal": [-1, 0, 0], "tol": 1e-6}},
            {"id": "push", "kind": "traction", "solid": "body", "value": [0, 0, -1000.0], "note": "kept",
             "selector": {"type": "plane", "point": [1, 0, 0], "normal": [1, 0, 0], "tol": 1e-6}},
        ],
        "domain": {"origin": [-1.5, -1.5, -1.5], "size": [3, 3, 3], "elements": [30, 30, 30]},
    }
    path = tmp_path / "design.json"
    path.write_text(json.dumps(design))
    return path, design


def test_tools_are_plain_json_functions(tmp_path):
    path, design = _write(tmp_path)
    for name, fn in tools.TOOLS.items():
        assert callable(fn) and fn.__doc__ and fn.__annotations__, name
    assert tools.check_regions(str(path)) == {
        "ok": True, "errors": [],
        "regions": {"clamp": {"kind": "fixed", "solid": "body", "faces": 32},
                    "push": {"kind": "traction", "solid": "body", "faces": 32}}}
    result = tools.plan_region_helpers(str(path), str(tmp_path / "helpers"))
    json.dumps(result)
    assert result["accuracy"] == 1.0 and result["phase_table"] == "0,0,0,0,2,2,3,1"
    assert result["side_sets"] == {"clamp": ["iside_b0_0_b1_2"], "push": ["iside_b0_0_b1_3"]}
    updated = json.loads(path.read_text())
    assert updated["keep_me"] is True and updated["regions"] == design["regions"]
    assert updated["solids"] == design["solids"]
    helper = updated["region_helpers"][0]
    assert helper["helper_for"] == "clamp" and (tmp_path / helper["file"]).exists()
    assert updated["regions_plan"] == "helpers/regions_plan.json"
    names = tools.side_sets_for_regions(result["plan"])
    assert names["push"]["bc"] == "neumann" and names["push"]["value"] == [0, 0, -1000.0]
    # planning twice does not stack helpers
    tools.plan_region_helpers(str(path), str(tmp_path / "helpers"))
    again = json.loads(path.read_text())
    assert len(again["solids"]) == 1 and len(again["region_helpers"]) == 2
    assert "paint_bpy.export_regions(bpy.data.objects['Cube']" in tools.blender_export_code("Cube", str(path))


def test_check_reports_bad_region(tmp_path):
    path, design = _write(tmp_path)
    design["regions"][0]["selector"]["point"] = [9, 9, 9]
    path.write_text(json.dumps(design))
    result = tools.check_regions(str(path))
    assert not result["ok"] and "clamp" in result["errors"][0] and "push" in result["regions"]


def test_command_line(tmp_path):
    path, _ = _write(tmp_path)
    run = lambda *a: subprocess.run([sys.executable, "-m", "moris_cad.regions", *a], capture_output=True, text=True,
                                    env={"PYTHONPATH": TOOLS_DIR, "PATH": ""})
    done = run("plan", str(path))
    assert done.returncode == 0, done.stderr
    assert json.loads(done.stdout)["side_sets"]["clamp"] == ["iside_b0_0_b1_2"]
    names = run("names", str(tmp_path / "regions_plan.json"))
    assert json.loads(names.stdout)["clamp"]["bc"] == "dirichlet"
    bad = run("check", str(tmp_path / "missing.json"))
    assert bad.returncode == 1 and "error:" in bad.stderr
