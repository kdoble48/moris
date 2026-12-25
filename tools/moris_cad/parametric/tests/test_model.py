import json
import math
import shutil
from pathlib import Path

import numpy as np
import pytest

from moris_cad.parametric import FeatureError, Model, ParameterError, ParametricError
from moris_cad.parametric import tools
from moris_cad.parametric.kernel import Kernel

EXAMPLE = Path(__file__).parents[1] / "examples" / "plate.json"


def circle(radius, segments=64):
    """Area of the regular polygon that stands in for a circle."""
    return segments / 2 * math.sin(2 * math.pi / segments) * radius**2


def plate_volume(width=100, thickness=10, radius=4, bolts=6):
    return (width**2 - bolts * circle(radius)) * thickness


def model(units="mm"):
    return Model({"schema": "moris-cad/1", "name": "test", "units": units, "dimension": 3})


def box(m, id="body", size=(2, 4, 6), **params):
    return m.add("primitive", id, kind="box", params={"size": list(size), **params})


@pytest.fixture
def plate(tmp_path):
    return Path(shutil.copy(EXAMPLE, tmp_path / "plate.json"))


# -- the brief's two acceptance checks -------------------------------------------------

def test_changing_one_dimension_rebuilds_the_plate():
    m = Model.load(EXAMPLE)
    assert m.rebuild().volume == pytest.approx(plate_volume(), rel=1e-9)
    m.set("hole_r", "5 mm")
    assert m.rebuild().volume == pytest.approx(plate_volume(radius=5), rel=1e-9)
    m.set("bolts", 8)
    assert m.rebuild().volume == pytest.approx(plate_volume(radius=5, bolts=8), rel=1e-9)
    m.set("plate_w", "120 mm")
    build = m.rebuild()
    assert build.volume == pytest.approx(plate_volume(120, 10, 5, 8), rel=1e-9)
    assert m.design["parameters"]["bolt_r"]["value"] == pytest.approx(42)
    assert build.solids[1]["params"]["center"][0] == {"$param": "bolt_r"}
    assert build.solids[3]["params"]["center"] == pytest.approx([0, 42, 0])


def test_three_row_table_gives_three_valid_designs(plate, tmp_path):
    table = tmp_path / "sizes.csv"
    table.write_text("name,plate_w,hole_r,bolts\nsmall,80 mm,3 mm,4\nmedium,,,\nlarge,20 cm,6,12\n")
    result = tools.parametric_design_table(str(plate), str(table), str(tmp_path / "out"))
    assert result["status"] == "ok"
    volumes = [row["volume"] for row in result["variants"]]
    assert volumes == pytest.approx(
        [plate_volume(80, 10, 3, 4), plate_volume(), plate_volume(200, 10, 6, 12)], rel=1e-9)
    for row in result["variants"]:
        assert Model.load(row["path"]).rebuild().volume == pytest.approx(row["volume"])


def test_finer_circles_approach_the_exact_volume():
    m = Model.load(EXAMPLE)
    m.design["history"]["segments"] = 1024
    assert m.rebuild().volume == pytest.approx((100**2 - 6 * math.pi * 16) * 10, rel=1e-6)


# -- features ----------------------------------------------------------------------------

@pytest.mark.parametrize("kind, params, exact", [
    ("sphere", {"radius": 2}, 4 / 3 * math.pi * 8),
    ("cylinder", {"radius": 2, "height": 5}, math.pi * 20),
    ("cone", {"radius": 2, "height": 6}, math.pi * 8),
    ("capsule", {"radius": 1, "height": 5}, math.pi * 3 + 4 / 3 * math.pi),
    ("torus", {"major_radius": 5, "minor_radius": 1}, 2 * math.pi**2 * 5),
    ("ellipsoid", {"size": [2, 4, 6]}, 4 / 3 * math.pi * 6),
    ("box", {"size": [2, 4, 6]}, 48),
])
def test_primitives_are_closed_and_face_outward(kind, params, exact):
    m = model()
    m.design["history"]["segments"] = 512
    m.add("primitive", "a", kind=kind, params={**params, "center": [1, 2, 3]})
    if kind in ("cylinder", "cone", "capsule", "torus"):
        m.features[0]["params"]["axis"] = [1, 1, 1]
    build = m.rebuild()
    assert build.volume == pytest.approx(exact, rel=2e-4)
    assert build.pieces == 1


def test_cone_points_from_base_to_tip():
    m = model()
    m.add("primitive", "a", kind="cone", params={"radius": 1, "height": 2, "axis": [1, 0, 0]})
    vertices, _ = Kernel(64).mesh(m.rebuild().tree)
    assert vertices[np.argmax(vertices[:, 0])] == pytest.approx([1, 0, 0], abs=1e-12)


def test_concave_extrusion_in_either_winding(tmp_path):
    outline = [[0, 0], [4, 0], [4, 1], [1, 1], [1, 3], [0, 3]]
    for profile in (outline, outline[::-1]):
        m = model()
        m.add("extrude", "bracket", profile=profile, height=2, axis=[0, 1, 0], x_axis=[1, 0, 0])
        build = m.rebuild()
        assert build.volume == pytest.approx(12)
        path = m.save(tmp_path / "design.json", build)
        entry = json.loads(path.read_text())["solids"][0]
        lines = (tmp_path / entry["file"]).read_text().splitlines()
        assert {line.split(" ")[0] for line in lines} == {"v", "f"}
        assert all(len(line.split(" ")) == 4 for line in lines)


@pytest.mark.parametrize("profile, message", [
    ([[0, 0], [1, 1], [1, 0], [0, 1]], "cross"),
    ([[0, 0], [1, 0], [2, 0]], "no area|cross"),
    ([[0, 0], [1, 0]], "at least three"),
])
def test_bad_profiles(profile, message):
    m = model()
    m.add("extrude", "a", profile=profile, height=1)
    with pytest.raises(FeatureError, match=message):
        m.rebuild()


def test_linear_grid_pattern():
    m = model()
    box(m, "peg", (1, 1, 1))
    m.add("pattern", "row", pattern="linear", target="peg", direction=[1, 0, 0], spacing=2, count=3)
    m.add("pattern", "grid", pattern="linear", target="row", direction=[0, 2, 0], spacing=3,
          count=2)
    build = m.rebuild()
    assert build.volume == pytest.approx(6)
    assert build.pieces == 6
    assert build.bounds == [pytest.approx([-.5, -.5, -.5]), pytest.approx([4.5, 3.5, .5])]
    assert [s["id"] for s in build.solids] == [
        "peg", "row.1", "row.2", "grid.1.peg", "grid.1.row.1", "grid.1.row.2"]


def test_partial_circular_pattern_reaches_both_ends():
    m = model()
    m.add("primitive", "ball", kind="sphere", params={"radius": 0.1, "center": [1, 0, 0]})
    m.add("pattern", "arc", pattern="circular", target="ball", angle="90 deg", count=3)
    centers = [s["params"]["center"] for s in m.rebuild().solids]
    half = math.sqrt(0.5)
    assert np.array(centers) == pytest.approx(np.array([[1, 0, 0], [half, half, 0], [0, 1, 0]]))


def test_mirror_keeps_volume_and_flips_position():
    m = model()
    m.add("extrude", "wedge", profile=[[1, 0], [3, 0], [1, 1]], height=2)
    m.add("mirror", "both", target="wedge", normal=[1, 0, 0])
    build = m.rebuild()
    assert build.volume == pytest.approx(4)
    assert build.bounds[0][0] == pytest.approx(-3)
    m.features[1]["keep_original"] = False
    build = m.rebuild()
    assert build.volume == pytest.approx(2)
    assert build.bounds[1][0] == pytest.approx(-1)


def test_transform_scales_and_turns_primitives():
    m = model()
    box(m)
    m.add("transform", "turned", target="body", axis=[0, 0, 1], angle="90 deg", scale=2,
          translate=[10, 0, 0])
    build = m.rebuild()
    assert build.volume == pytest.approx(48 * 8)
    assert build.solids[0]["params"] == {"center": [10, 0, 0], "size": pytest.approx([8, 4, 12])}
    m.features[1]["angle"] = "30 deg"
    build = m.rebuild()
    assert build.solids[0]["kind"] == "mesh"        # the contract has no tilted box
    assert build.volume == pytest.approx(48 * 8)


def test_body_can_be_used_twice():
    m = model()
    box(m, "a", (2, 2, 2))
    box(m, "b", (2, 2, 2), center=[1, 0, 0])
    m.add("boolean", "left", op="difference", target="a", tools=["b"])
    m.add("boolean", "both", op="intersection", target="a", tools=["b"])
    m.add("boolean", "sum", op="union", target="left", tools=["both"])
    build = m.rebuild()
    assert build.volume == pytest.approx(8)
    assert len(build.solids) == 2


def test_suppressed_features_are_skipped():
    m = Model.load(EXAMPLE)
    m.features[1]["suppressed"] = True
    with pytest.raises(FeatureError, match="body 'bolt_hole' is suppressed"):
        m.rebuild()
    m.features[2]["suppressed"] = True
    assert m.rebuild().volume == pytest.approx(1e5)
    m.features[3]["suppressed"] = True
    assert m.rebuild().volume == pytest.approx(1e5)


# -- failures ------------------------------------------------------------------------------

def test_failure_names_the_feature_and_changes_nothing(plate):
    before = plate.read_text()
    result = tools.parametric_set_dimensions(str(plate), {"bolts": 0})
    assert result["status"] == "failed"
    assert result["feature"] == "bolt_holes"
    assert [f["state"] for f in result["features"]] == ["ok", "ok", "failed", "skipped"]
    assert "Feature 3 'bolt_holes' failed: 'count' must be between 1" in result["error"]
    assert plate.read_text() == before


@pytest.mark.parametrize("change, message", [
    ({"tools": ["nothing"]}, "body 'nothing' does not exist"),
    ({"tools": ["late"]}, "'late' comes later"),
    ({"tools": ["part"]}, "refers to itself"),
    ({"tools": []}, "at least one body"),
    ({"tools": "bolt_holes"}, "at least one body"),
    ({"tools": ["plate"]}, "used twice"),
    ({"op": "xor"}, "unknown operation"),
    ({"id": "plate"}, "already has this id"),
    ({"id": "../x"}, "the id needs"),
    ({"type": "fillet"}, "unknown type"),
])
def test_bad_features(change, message):
    m = Model.load(EXAMPLE)
    m.features[3].update(change)
    m.design["history"].pop("result")
    box(m, "late")
    with pytest.raises(FeatureError, match=message) as error:
        m.rebuild()
    assert error.value.index == 3


def test_misspelled_and_impossible_sizes():
    for params, message in [({"radius": 1, "hieght": 2}, "has no 'hieght'"),
                            ({"radius": 1}, "'height' is missing"),
                            ({"radius": -1, "height": 2}, "larger than zero"),
                            ({"radius": "1 deg", "height": 2}, "expected a length, got an angle"),
                            ({"radius": "gone", "height": 2}, "no dimension named 'gone'")]:
        m = model()
        m.add("primitive", "a", kind="cylinder", params=params)
        with pytest.raises(FeatureError, match=message):
            m.rebuild()


def test_boolean_that_removes_everything_fails_and_a_miss_warns():
    m = model()
    box(m)
    box(m, "tool", (9, 9, 9))
    m.add("boolean", "part", op="difference", target="body", tools=["tool"])
    with pytest.raises(FeatureError, match="leaves nothing"):
        m.rebuild()
    m.features[1]["params"]["center"] = [50, 0, 0]
    assert any("does not change 'body'" in w for w in m.rebuild().warnings)


# -- the design file --------------------------------------------------------------------------

def test_unknown_keys_and_regions_survive(plate):
    design = json.loads(plate.read_text())
    design |= {"domain": {"elements": [3, 3, 3]}, "note": "keep me",
               "regions": [{"id": "clamp", "solid": "plate"}, {"id": "push", "solid": "gone"}]}
    design["parameters"]["hole_r"]["comment"] = "drill size"
    plate.write_text(json.dumps(design))
    result = tools.parametric_rebuild(str(plate))
    saved = json.loads(plate.read_text())
    assert saved["note"] == "keep me" and saved["domain"] == design["domain"]
    assert saved["regions"] == design["regions"]
    assert saved["parameters"]["hole_r"]["comment"] == "drill size"
    assert "region 'push' refers to missing solid 'gone'" in result["warnings"]


def test_solids_from_elsewhere_are_not_dropped():
    m = Model.load(EXAMPLE)
    m.design["solids"] = [{"id": "imported", "kind": "mesh", "file": "x.obj"}]
    with pytest.raises(ParametricError, match="'imported' was not made by the history"):
        m.rebuild()


def test_export_as_one_mesh(plate):
    result = tools.parametric_rebuild(str(plate), as_mesh=True)
    saved = json.loads(plate.read_text())
    assert saved["csg"] == "part_mesh"
    assert (plate.parent / saved["solids"][0]["file"]).exists()
    assert any("sensitivities are incomplete" in w for w in result["warnings"])


def test_design_file_passes_the_shared_schema(plate):
    core = pytest.importorskip("moris_cad.core", reason="needs feature 1 (moris_cad.core)")
    m = Model.load(plate)
    m.add("transform", "tilted", target="part", axis=[1, 0, 0], angle="20 deg")
    m.design["history"]["result"] = "tilted"
    m.save(plate, m.rebuild())
    design = core.load_design(plate, check_files=True)
    assert design.solid("tilted.bolt_hole").params["radius"] == 4


# -- design variables ---------------------------------------------------------------------------

def test_linked_design_variable_is_complete_and_computed_use_is_flagged():
    m = Model.load(EXAMPLE)
    assert m.rebuild().warnings == []
    m.set("bolt_r", "30 mm + hole_r")
    assert any("hole_r" in w and "incomplete" in w for w in m.rebuild().warnings)
    m = Model.load(EXAMPLE)
    m.set("spare", 1, min=0, max=2, design_variable=True)
    assert m.rebuild().warnings == ["design variable 'spare' does not change the part"]


def test_optimized_values_from_json(plate, tmp_path):
    values = tmp_path / "values.json"
    values.write_text('{"hole_r": 5.5}')
    result = tools.parametric_apply_optimized(str(plate), str(values))
    assert result["applied"] == {"hole_r": 5.5}
    assert result["volume"] == pytest.approx(plate_volume(radius=5.5), rel=1e-9)
    for bad, message in [({"hole_r": 9}, "outside its bounds"),
                         ({"plate_w": 9}, "not a design variable"),
                         ({"hole_r": None}, "not a finite number")]:
        values.write_text(json.dumps(bad))
        result = tools.parametric_apply_optimized(str(plate), str(values))
        assert result["status"] == "failed" and message in result["error"]


def test_optimized_values_from_a_moris_adv_file(plate, tmp_path):
    """The files imitate those of Algorithm::write_advs_to_file."""
    h5py = pytest.importorskip("h5py")
    tools.parametric_rebuild(str(plate))
    path = tmp_path / "ADV_Alg_0_Iter_7.hdf5"

    def write(advs, upper=7.0):
        with h5py.File(path, "w") as file:
            file["ADVs"] = np.array(advs)
            file["LowerBounds"] = np.full(len(advs), 2.0)
            file["UpperBounds"] = np.full(len(advs), upper)

    write([5.0] * 6)
    result = tools.parametric_apply_optimized(str(plate), str(path))
    assert result["volume"] == pytest.approx(plate_volume(radius=5), rel=1e-9)
    write([5.5])                                # one variable shared by all six holes
    result = tools.parametric_apply_optimized(str(plate), str(path))
    assert result["applied"] == {"hole_r": 5.5}
    write([5.0] * 2)
    error = tools.parametric_apply_optimized(str(plate), str(path))["error"]
    assert "1 linked design variables with 6 uses" in error
    error = tools.parametric_apply_optimized(str(plate), str(path), names=["hole_r"])["error"]
    assert "1 names were given" in error
    write([5.0] * 5 + [6.0])
    assert "apart" in tools.parametric_apply_optimized(str(plate), str(path))["error"]
    write([5.0] * 6, upper=9.0)
    assert "other bounds" in tools.parametric_apply_optimized(str(plate), str(path))["error"]


def test_out_of_bounds_edit_is_refused():
    m = Model.load(EXAMPLE)
    m.set("hole_r", "9 mm")
    with pytest.raises(ParameterError, match="above its maximum 7"):
        m.rebuild()


def test_failing_table_row_does_not_stop_the_rest(plate, tmp_path):
    table = tmp_path / "t.json"
    table.write_text('[{"name": "a", "bolts": 0}, {"name": "b"}, {"name": "c", "nope": 1}]')
    result = tools.parametric_design_table(str(plate), str(table), str(tmp_path / "out"))
    assert [row["status"] for row in result["variants"]] == ["failed", "ok", "failed"]
    assert result["variants"][0]["feature"] == "bolt_holes"
    table.write_text('[{"name": "../up"}]')
    result = tools.parametric_design_table(str(plate), str(table), str(tmp_path / "out"))
    assert "cannot be used as a folder name" in result["error"]
