import pytest

from moris_cad.mcp_server.design import validate_design


@pytest.fixture
def check(workspace, design):
    value, save = design

    def run(change=None):
        if change:
            change(value)
        save(value)
        return validate_design(workspace.root / "bracket" / "design.json", workspace)

    return run


def paths(result):
    return [entry["path"] for entry in result["errors"]]


def test_example_is_valid(check):
    result = check()
    assert result["valid"], result["errors"]
    assert result["warnings"] == []
    assert result["summary"]["design_variables"] == ["hole_r"]
    assert result["summary"]["meshes"]["body"] == {"faces": 12, "min": [-1, -1, -1], "max": [1, 1, 1]}


@pytest.mark.parametrize(
    ("change", "path"),
    [
        (lambda d: d.update(schema="other/1"), "schema"),
        (lambda d: d.update(dimension=True), "dimension"),
        (lambda d: d["parameters"]["hole_r"].update(value=0.9), "parameters.hole_r"),
        (lambda d: d["parameters"]["hole_r"].update(value=10**400), "parameters.hole_r"),
        (lambda d: d["solids"][0].update(file="missing.obj"), "solids[0].file"),
        (lambda d: d["solids"][0].update(file="../../secret.txt"), "solids[0].file"),
        (lambda d: d["solids"][0].update(kind=["mesh"]), "solids[0].kind"),
        (lambda d: d["solids"][1].update(id="body"), "solids[1].id"),
        (lambda d: d["solids"][1]["params"].update(radius={"$param": "nope"}), "solids[1].params.radius"),
        (lambda d: d["solids"][1]["params"].update(axis=[0, 0, 0]), "solids[1].params.axis"),
        (lambda d: d["solids"][1]["params"].pop("height"), "solids[1].params"),
        (lambda d: d["csg"]["args"].append("nope"), "csg.args[2]"),
        (lambda d: d["csg"].update(op=[]), "csg"),
        (lambda d: d["regions"][0].update(solid="nope"), "regions[0].solid"),
        (lambda d: d["regions"][1]["selector"].update(ids=[12]), "regions[1].selector.ids"),
        (lambda d: d["regions"][1].pop("value"), "regions[1].value"),
        (lambda d: d["domain"].update(elements=[30, 0, 30]), "domain.elements"),
        (lambda d: d.update(solids="body"), "solids"),
    ],
)
def test_error_is_located(check, change, path):
    result = check(change)
    assert not result["valid"]
    assert path in paths(result)


@pytest.mark.parametrize(
    ("find", "replace", "message"),
    [
        ("f 1 3 2", "f 1/1/1 3/3/3 2/2/2", "plain positive indices"),
        ("f 1 3 2", "f 1 4 3 2", "expected 3 values"),
        ("f 1 3 2", "f 1 3 99", "only 8"),
        ("v -1 -1 -1", "v nan -1 -1", "not finite"),
    ],
)
def test_unreadable_mesh_is_an_error(workspace, check, find, replace, message):
    mesh = workspace.root / "bracket" / "body.obj"
    mesh.write_text(mesh.read_text().replace(find, replace, 1))
    result = check()
    assert not result["valid"]
    assert message in result["errors"][0]["message"]


@pytest.mark.parametrize("replacement", ["", "f 1 2 3\n"])
def test_open_or_flipped_mesh_is_a_warning(workspace, check, replacement):
    mesh = workspace.root / "bracket" / "body.obj"
    mesh.write_text(mesh.read_text().replace("f 1 3 2\n", replacement))
    assert "not closed" in check()["warnings"][0]["message"]


def test_position_and_direction_are_optional(check):
    result = check(lambda d: d["solids"][1].update(params={"radius": 0.2, "height": 2}))
    assert result["valid"], result["errors"]


def test_mesh_outside_the_grid_is_a_warning(check):
    result = check(lambda d: d["domain"].update(size=[2, 3, 3]))
    assert result["valid"]
    assert result["warnings"][0]["path"] == "domain"


def test_file_that_is_not_json(workspace):
    path = workspace.root / "broken.json"
    path.write_text("[" * 100_000)
    assert not validate_design(path, workspace)["valid"]
