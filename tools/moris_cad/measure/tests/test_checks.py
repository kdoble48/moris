"""Design rules, the command line and the tool functions."""

import json
import subprocess
import sys
from pathlib import Path

import pytest

from moris_cad.measure import tools
from moris_cad.measure.__main__ import main

RULES = [
    {"id": "walls", "type": "min_thickness", "value": 0.1},
    {"id": "fit", "type": "min_clearance", "value": 0.02,
     "solids": ["pin", {"op": "difference", "args": ["body", "bore"]}]},
    {"id": "light", "type": "max_mass", "value": 10000},
    {"id": "print", "type": "fits_in_box", "size": [2, 1, 1.5]},
]


def write(folder, checks=RULES, **parameters):
    """A box with a bore close to one side, and a pin in the bore."""
    values = {"offset": 0.65, "pin_r": 0.25, **parameters}
    data = {
        "schema": "moris-cad/1",
        "name": "housing",
        "units": "m",
        "parameters": {name: {"value": value} for name, value in values.items()},
        "materials": {"steel": {"density": 7850}},
        "solids": [
            {"id": "body", "kind": "box", "material": "steel", "params": {"size": [2, 1, 1]}},
            {"id": "bore", "kind": "cylinder",
             "params": {"radius": 0.3, "height": 3, "center": [{"$param": "offset"}, 0, 0]}},
            {"id": "pin", "kind": "cylinder", "material": "steel",
             "params": {"radius": {"$param": "pin_r"}, "height": 0.8, "center": [{"$param": "offset"}, 0, 0]}},
        ],
        "csg": {"op": "union", "args": [{"op": "difference", "args": ["body", "bore"]}, "pin"]},
        "checks": checks,
    }
    path = Path(folder) / "design.json"
    path.write_text(json.dumps(data))
    return path


def by_id(report):
    return {check["id"]: check for check in report["checks"]}


def test_thin_wall_is_found_and_located(tmp_path):
    report = tools.check_design(str(write(tmp_path)))
    json.dumps(report)
    assert report["status"] == "fail"
    checks = by_id(report)
    assert {name: check["status"] for name, check in checks.items()} == {
        "walls": "fail", "fit": "pass", "light": "fail", "print": "pass",
    }
    walls = checks["walls"]
    assert walls["measured"] == pytest.approx(0.05, abs=1e-6)
    assert walls["location"][:2] == pytest.approx([0.975, 0], abs=0.02)
    assert checks["fit"]["measured"] == pytest.approx(0.05, abs=checks["fit"]["tolerance"])


def test_parameters_can_be_tried_without_changing_the_file(tmp_path):
    path = write(tmp_path)
    before = path.read_text()
    checks = by_id(tools.check_design(str(path), parameters={"offset": 0.6, "pin_r": 0.29}))
    assert checks["walls"]["status"] == "pass"  # exactly the limit
    assert checks["walls"]["measured"] == pytest.approx(0.1)
    assert checks["fit"]["status"] == "fail"
    assert path.read_text() == before


def test_overlapping_parts_have_no_clearance(tmp_path):
    fit = by_id(tools.check_design(str(write(tmp_path, pin_r=0.32))))["fit"]
    assert fit["status"] == "fail" and fit["measured"] == 0
    assert "overlap" in fit["message"]


def check(folder, rule, **parameters):
    return tools.check_design(str(write(folder, [rule], **parameters)))["checks"][0]


def test_clearance_between_pieces(tmp_path):
    rule = {"type": "min_clearance", "value": 0.06}
    result = check(tmp_path, rule)
    assert result["status"] == "fail" and result["measured"] == pytest.approx(0.05, abs=1e-3)
    merged = check(tmp_path, rule, pin_r=0.35)
    assert merged["status"] == "error" and "one piece" in merged["message"]


def test_box_with_a_place_or_any_order(tmp_path):
    rule = {"type": "fits_in_box", "size": [1, 2, 1]}
    result = check(tmp_path, rule)
    assert result["status"] == "fail" and "by 1 m in X" in result["message"]
    assert check(tmp_path, rule | {"any_order": True})["status"] == "pass"
    placed = check(tmp_path, {"type": "fits_in_box", "size": [3, 3, 3], "origin": [-0.9, -1, -1]})
    assert placed["status"] == "fail" and placed["location"][0] == pytest.approx(-1)


@pytest.mark.parametrize(
    ("rule", "message"),
    [
        ({"type": "min_beauty"}, "unknown rule type"),
        ({"type": "min_thickness"}, "positive 'value'"),
        ({"type": "min_thickness", "value": 1, "solid": "ghost"}, "unknown solid"),
        ({"type": "fits_in_box", "size": [1, 2]}, "three positive"),
        ({"type": "max_mass", "value": 1, "solid": "bore"}, "no density"),
        ({"type": "min_clearance", "value": 1, "solids": ["pin"]}, "exactly two"),
    ],
)
def test_a_rule_that_cannot_run_never_passes(tmp_path, rule, message):
    path = write(tmp_path, [rule, RULES[3]])
    report = tools.check_design(str(path))
    assert report["status"] == "error"
    assert message in report["checks"][0]["message"]
    assert report["checks"][1]["status"] == "pass"


def test_command_line(tmp_path, capsys):
    path = str(write(tmp_path))
    saved = tmp_path / "report.json"
    assert main(["check", path, "--output", str(saved)]) == 1
    assert json.loads(saved.read_text())["status"] == "fail"
    assert main(["draw", str(saved), str(tmp_path / "draw.py")]) == 0
    compile((tmp_path / "draw.py").read_text(), "draw.py", "exec")
    capsys.readouterr()
    assert main(["distance", path, "pin", "[0, 0, 5]"]) == 0
    assert json.loads(capsys.readouterr().out)["distance"] > 4
    assert main(["properties", path, "--set", "offset=0.5"]) == 0
    assert main(["properties", str(tmp_path / "none.json")]) == 2


def test_module_runs_without_blender(tmp_path):
    code = "import sys; import moris_cad.measure.tools; sys.exit('bpy' in sys.modules)"
    root = Path(__file__).parents[3]
    assert subprocess.run([sys.executable, "-c", code], cwd=root, env={"PYTHONPATH": str(root)}).returncode == 0
    assert all(function.__doc__ for function in tools.TOOLS.values())
