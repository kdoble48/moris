import json
import shutil

import pytest

from moris_cad.sketch import ConflictError, Sketch
from moris_cad.sketch.__main__ import main
from moris_cad.sketch.design import rebuild
from moris_cad.sketch.tools import TOOLS

from .helpers import EXAMPLE, read_like_moris, rectangle, write


@pytest.fixture
def folder(tmp_path):
    shutil.copy(EXAMPLE, tmp_path / "bracket.sketch.json")
    return tmp_path


def extrude(folder, **options):
    return TOOLS["sketch_extrude"](
        str(folder / "design.json"), "body", str(folder / "bracket.sketch.json"),
        **{"height": 0.02, **options},
    )  # fmt: skip


def test_extrude_creates_a_design(folder):
    result = extrude(folder, material="steel")
    assert result["ok"], result
    assert json.loads(json.dumps(result)) == result
    design = json.loads((folder / "design.json").read_text())
    assert design["schema"] == "moris-cad/1"
    assert design["dimension"] == 3
    assert design["csg"] == "body"
    assert design["parameters"]["width"]["design_variable"] is True
    solid = design["solids"][0]
    assert (solid["kind"], solid["file"], solid["material"]) == ("mesh", "body.obj", "steel")
    faces = json.loads((folder / solid["sketch"]["faces"]).read_text())
    _, _, triangles = read_like_moris(folder / "body.obj")
    assert max(max(ids) for ids in faces.values()) == len(triangles) - 1


def test_an_existing_design_is_kept_and_its_dimensions_win(folder):
    design = {
        "schema": "moris-cad/1", "name": "mine", "units": "m", "dimension": 3,
        "parameters": {"width": {"value": 0.1, "max": 0.2}},
        "solids": [{"id": "other", "kind": "sphere", "params": {}}],
        "csg": "other", "custom": [1, 2],
    }  # fmt: skip
    write(folder / "design.json", design)
    assert extrude(folder)["ok"]
    after = json.loads((folder / "design.json").read_text())
    assert after["custom"] == [1, 2]
    assert after["csg"] == {"op": "union", "args": ["other", "body"]}
    assert after["parameters"]["width"] == {"value": 0.1, "max": 0.2}
    assert [solid["id"] for solid in after["solids"]] == ["other", "body"]
    _, points, _ = read_like_moris(folder / "body.obj")
    assert max(x for x, _, _ in points) == pytest.approx(0.1)


def add_to(folder, csg):
    """Add a sketch to a design with a box and a pin; return the result and the new csg."""
    design = {
        "schema": "moris-cad/1", "name": "mine", "units": "m", "dimension": 3,
        "solids": [{"id": "box", "kind": "box"}, {"id": "pin", "kind": "cylinder"}],
    }  # fmt: skip
    if csg is not None:
        design["csg"] = csg
    write(folder / "design.json", design)
    result = extrude(folder)
    assert result["ok"], result
    return result, json.loads((folder / "design.json").read_text())["csg"]


@pytest.mark.parametrize(
    "csg", [None, {"op": "union", "args": ["box", {"op": "union", "args": ["pin"]}]}]
)
def test_a_sketch_joins_a_part_made_of_all_solids(folder, csg):
    result, after = add_to(folder, csg)
    assert after == {"op": "union", "args": ["box", "pin", "body"]}
    assert result["in_csg"] and "warning" not in result


@pytest.mark.parametrize("csg", ["box", {"op": "difference", "args": ["box", "pin"]}])
def test_a_chosen_csg_is_kept_and_the_unused_sketch_is_reported(folder, csg):
    result, after = add_to(folder, csg)
    assert after == csg
    assert not result["in_csg"] and "'body'" in result["warning"]
    again = extrude(folder)
    assert not again["in_csg"] and "warning" in again


def test_two_sketches_in_a_new_design_are_both_in_the_part(folder):
    sketch, design = str(folder / "bracket.sketch.json"), folder / "design.json"
    for solid_id in ("one", "two", "two"):
        assert TOOLS["sketch_extrude"](str(design), solid_id, sketch, 0.02)["in_csg"]
    assert json.loads(design.read_text())["csg"] == {"op": "union", "args": ["one", "two"]}


def test_rebuild_after_a_dimension_changes(folder):
    before = extrude(folder, height={"$param": "thickness"})
    result = TOOLS["sketch_rebuild"](str(folder / "design.json"), {"width": 0.1})
    assert result["ok"], result
    assert result["solids"][0]["volume"] - before["volume"] == pytest.approx(0.02 * 0.01 * 0.01)
    design = json.loads((folder / "design.json").read_text())
    assert design["parameters"]["width"]["value"] == 0.1
    assert design["parameters"]["width"]["design_variable"] is True
    assert not list(folder.glob("*.new.*"))


def test_failed_rebuild_changes_nothing(folder):
    extrude(folder)
    sketch = Sketch.load(folder / "bracket.sketch.json")
    sketch.constrain("distance", "a", "b", value=0.08, name="fixed_width")
    sketch.save(folder / "bracket.sketch.json")
    files = {path: path.read_bytes() for path in folder.iterdir()}
    with pytest.raises(ConflictError, match="Solid 'body'.*'fixed_width'") as caught:
        rebuild(folder / "design.json", {"width": 0.1})
    assert set(caught.value.constraints) == {"base_width", "fixed_width"}
    assert files == {path: path.read_bytes() for path in folder.iterdir()}


def test_refusals(folder):
    assert "not on" not in extrude(folder)["report"]["status"]
    wrong = TOOLS["sketch_outline"](
        str(folder / "design.json"), "flat", str(folder / "bracket.sketch.json")
    )
    assert not wrong["ok"] and "3D" in wrong["error"]
    assert "names a file" in TOOLS["sketch_extrude"](
        str(folder / "design.json"), "../x", str(folder / "bracket.sketch.json"), 1
    )["error"]
    missing = TOOLS["sketch_check"](str(folder / "none.json"))
    assert not missing["ok"]


def test_command_line(folder, capsys):
    sketch, design = str(folder / "bracket.sketch.json"), str(folder / "flat.json")
    picture = folder / "bracket.svg"
    assert main(["check", sketch, "--set", "width=0.1", "--picture", str(picture)]) == 0
    assert json.loads(capsys.readouterr().out)["report"]["status"] == "fully constrained"
    assert picture.read_text().startswith("<svg")
    assert main(["outline", design, "flat", sketch]) == 0
    assert read_like_moris(folder / "flat.obj")[0] == 2
    assert main(["check", sketch, "--set", "width=-1"]) == 1

    ring = rectangle(1, 2, x=3)
    ring.point("p", 0, 0)
    ring.point("q", 0, 5)
    ring.line("spin", "p", "q", construction=True)
    ring.save(folder / "ring.json")
    capsys.readouterr()
    solid = str(folder / "solid.json")
    assert main(["revolve", solid, "ring", str(folder / "ring.json"), "--axis", "spin"]) == 0
    result = json.loads(capsys.readouterr().out)
    assert result["volume"] == pytest.approx(3.141592653589793 * (16 - 9) * 2)
