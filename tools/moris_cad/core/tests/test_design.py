import copy
import json
from pathlib import Path

import pytest

from moris_cad.core import Design, DesignError, find_problems, load_design, save_design

EXAMPLE = Path(__file__).parents[1] / "examples" / "bracket.json"


@pytest.fixture
def data():
    return json.loads(EXAMPLE.read_text())


def test_example_round_trips(tmp_path, data):
    saved = save_design(load_design(EXAMPLE), tmp_path / "design.json")
    assert json.loads(saved.read_text()) == data
    assert [p.name for p in tmp_path.iterdir()] == ["design.json"]


def test_unknown_keys_survive_at_every_level(tmp_path, data):
    data["x_top"] = {"a": [1, None]}
    data["solids"][0]["x_solid"] = "é"
    data["parameters"]["hole_r"]["expr"] = "w / 2"
    data["regions"][0]["selector"]["x_sel"] = True
    data["csg"]["x_csg"] = 1
    data["domain"]["x_dom"] = {}
    path = save_design(data, tmp_path / "design.json")
    design = load_design(path)
    design.set_parameter("hole_r", 0.25)
    design.save()
    data["parameters"]["hole_r"]["value"] = 0.25
    assert json.loads(path.read_text()) == data


def test_typed_views_resolve_parameters():
    design = load_design(EXAMPLE)
    assert design.solid("hole").params["radius"] == 0.2
    assert design.parameters["hole_r"].design_variable
    assert design.regions[1].value == [0, 0, -1000.0]
    assert design.domain.elements == [30, 30, 30]
    assert design.domain.interface_refinement == 1
    assert design.mesh_path("body") == EXAMPLE.parent / "body.obj"
    assert design.data["solids"][1]["params"]["radius"] == {"$param": "hole_r"}
    with pytest.raises(ValueError, match="no mesh file"):
        design.mesh_path("hole")


def test_views_cannot_change_the_design():
    design = load_design(EXAMPLE)
    design.csg["args"].clear()
    design.solids[1].params["center"][0] = 9
    assert design.data == json.loads(EXAMPLE.read_text())


def test_csg_defaults_to_union(data):
    del data["csg"]
    assert Design(data).csg == {"op": "union", "args": ["body", "hole"]}
    data["solids"].pop()
    assert Design(data).csg == "body"


def test_rejected_parameter_change_leaves_design_alone():
    design = load_design(EXAMPLE)
    with pytest.raises(DesignError, match="outside 0.1 to 0.3"):
        design.set_parameter("hole_r", 5)
    assert design.parameters["hole_r"].value == 0.2
    with pytest.raises(KeyError):
        design.set_parameter("nope", 1)


def put(*path_and_value):
    *path, last, value = path_and_value

    def change(data):
        node = data
        for key in path:
            node = node[key]
        node[last] = value

    return change


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        (put("schema", "moris-cad/2"), "schema: 'moris-cad/1' was expected"),
        (lambda d: d.pop("units"), "'units' is a required property"),
        (put("dimension", 2), "solids[1] ('hole'): 'center' needs 2 numbers"),
        (put("solids", 0, "id", "hole"), "solids: id 'hole' is used more than once"),
        (lambda d: d["solids"][0].pop("file"), "solids[0]: 'file' is a required property"),
        (put("solids", 1, "kind", "blob"), "solids[1].kind: 'blob' is not one of"),
        (lambda d: d["solids"][1]["params"].pop("height"), "a cylinder needs 'height'"),
        (put("solids", 1, "params", "height", -1), "solids[1].params.height: -1 is less than"),
        (put("solids", 1, "params", "axis", [0, 0, 0]), "'axis' must not be zero"),
        (put("solids", 1, "params", "radius", {"$param": "r"}), "parameter 'r' is not defined"),
        (put("parameters", "hole_r", "min", 0.25), "value 0.2 is outside 0.25 to 0.3"),
        (lambda d: d["parameters"]["hole_r"].pop("max"), "needs both min and max"),
        (put("csg", "args", 1, {"op": "union", "args": ["ghost"]}), "csg: solid 'ghost'"),
        (put("csg", "op", "xor"), "csg.op: 'xor' is not one of"),
        (put("regions", 0, "solid", "ghost"), "regions[0] ('clamp'): solid 'ghost'"),
        (put("regions", 1, "selector", {"type": "face_ids"}), "'ids' is a required property"),
        (put("domain", "elements", [30, 30]), "domain.elements: needs 3 numbers"),
        (put("domain", "size", 0, float("nan")), "domain.size[0]: numbers must be finite"),
    ],
)
def test_faults_are_named(data, change, expected):
    change(data)
    assert expected in "\n".join(find_problems(data))


def test_parameter_must_give_positive_length(data):
    data["parameters"]["hole_r"] = {"value": -0.1}
    assert "'radius' must be positive" in "\n".join(find_problems(data))


def test_all_problems_are_reported_together(data):
    broken = copy.deepcopy(data)
    broken["regions"][0]["solid"] = "ghost"
    broken["domain"]["elements"] = [30, 30]
    with pytest.raises(DesignError) as caught:
        Design(broken).validate()
    assert len(caught.value.problems) == 2


def test_mesh_files_are_checked_on_request(tmp_path, data):
    path = save_design(data, tmp_path / "design.json")
    with pytest.raises(DesignError, match="'body.obj' does not exist"):
        load_design(path, check_files=True)
    (tmp_path / "body.obj").touch()
    load_design(path, check_files=True)


def test_file_that_is_not_json(tmp_path):
    path = tmp_path / "design.json"
    path.write_text("{")
    with pytest.raises(DesignError, match="not JSON"):
        load_design(path)


@pytest.mark.parametrize("value", [None, [], "x", 3])
def test_other_json_is_rejected_without_crashing(value):
    assert find_problems(value)
