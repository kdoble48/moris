"""Both outputs through a real Moris binary. Skipped unless MORIS_BIN and MORIS_INPUT_FLAGS are set.

See moris_run.py for the two variables. Each case compiles an input file and runs ``moris --meshgen``.
"""

import json
import os

import numpy as np
import pytest

pytest.importorskip("netCDF4")
if not (os.environ.get("MORIS_BIN") and os.environ.get("MORIS_INPUT_FLAGS")):
    pytest.skip("MORIS_BIN and MORIS_INPUT_FLAGS are not set", allow_module_level=True)

from moris_cad.csg.moris_run import run  # noqa: E402

from .test_random_vs_manifold import KINDS, random_solid, random_tree  # noqa: E402


def _check(res):
    assert res["status"] == "ok", res
    assert res["elements_tested"] > 500 and res["mismatches"] == 0, {k: v for k, v in res.items() if k != "blocks"}


@pytest.mark.parametrize("strategy", ["phase_table", "field_tree"])
def test_bracket_with_object_file_and_two_materials(strategy, tmp_path):
    design = {"schema": "moris-cad/1", "dimension": 3, "solids": [
        {"id": "body", "kind": "box", "params": {"center": [0, 0, 0], "size": [2, 2, 2]}, "material": "steel"},
        {"id": "hole", "kind": "cylinder", "params": {"center": [0, 0, 0], "axis": [0, 0, 1], "radius": 0.4, "height": 3}},
        {"id": "ball", "kind": "sphere", "params": {"center": [1, 0, 0], "radius": 0.6}, "material": "alu"}],
        "csg": {"op": "union", "args": [{"op": "difference", "args": ["body", "hole"]}, "ball"]}}
    (tmp_path / "design.json").write_text(json.dumps(design))
    res = run(str(tmp_path / "design.json"), str(tmp_path / "run"), strategy, "cpp", elements=18)
    _check(res)
    assert res["phase_volumes"]["steel"] == pytest.approx(8 - np.pi * 0.4**2 * 2, rel=0.02)


def test_meshgen_xml_route(tmp_path):
    design = {"schema": "moris-cad/1", "dimension": 3, "solids": [
        {"id": "a", "kind": "sphere", "params": {"center": [0, 0, 0], "radius": 1.0}, "material": "steel"},
        {"id": "b", "kind": "sphere", "params": {"center": [1, 0, 0], "radius": 1.0}, "material": "alu"},
        {"id": "cut", "kind": "plane", "params": {"point": [0, 0, 0.2], "normal": [0, 0, 1]}}],
        "csg": {"op": "intersection", "args": [{"op": "union", "args": ["a", "b"]}, "cut"]}}
    (tmp_path / "design.json").write_text(json.dumps(design))
    res = run(str(tmp_path / "design.json"), str(tmp_path / "run"), "phase_table", "xml")
    assert res["route"] == "xml"
    _check(res)


@pytest.mark.parametrize("seed", range(8))
@pytest.mark.parametrize("strategy", ["phase_table", "field_tree"])
def test_random_tree_in_moris(seed, strategy, tmp_path):
    rng = np.random.default_rng(1000 + seed)
    n = int(rng.integers(1, 7))
    # no torus: builds without PR 108 mesh a torus OBJ wrongly, see test_torus_object_file_in_moris
    solids = [random_solid(rng, i, tmp_path, [k for k in KINDS if k != "torus"]) for i in range(n)]
    tree = random_tree(rng, [s["id"] for s in solids])
    if strategy == "field_tree":  # one material only, see the next test for several
        solids = [{**s, "material": "steel"} for s in solids]
    (tmp_path / "design.json").write_text(json.dumps({"schema": "moris-cad/1", "dimension": 3, "solids": solids, "csg": tree}))
    try:
        res = run(str(tmp_path / "design.json"), str(tmp_path / "run"), strategy, "cpp", elements=14)
    except ValueError as e:  # trees that are empty by construction
        assert "empty" in str(e)
        return
    _check(res)


@pytest.mark.parametrize("seed", [1, 7, 15])
def test_three_materials_with_shared_surfaces(seed, tmp_path):
    """Trees that stopped Moris before: a segmentation fault, or no template for a cut triangle. Shapes that are about one
    element thick get some elements of the wrong material with 14 elements per axis, and none with 20."""
    rng = np.random.default_rng(1000 + seed)
    n = int(rng.integers(3, 7))
    solids = [random_solid(rng, i, tmp_path, [k for k in KINDS if k != "torus"]) for i in range(n)]
    solids = [{**s, "material": ["steel", "alu", "copper"][i % 3]} for i, s in enumerate(solids)]
    tree = random_tree(rng, [s["id"] for s in solids])
    (tmp_path / "design.json").write_text(json.dumps({"schema": "moris-cad/1", "dimension": 3, "solids": solids, "csg": tree}))
    _check(run(str(tmp_path / "design.json"), str(tmp_path / "run"), "field_tree", "cpp", elements=20))


def test_field_tree_with_two_materials(tmp_path):
    """Two geometries on the steel/alu surface."""
    design = {"schema": "moris-cad/1", "dimension": 3, "solids": [
        {"id": "body", "kind": "box", "params": {"center": [0, 0, 0], "size": [2, 2, 2]}, "material": "steel"},
        {"id": "hole", "kind": "ellipsoid", "params": {"center": [0, 0, 0.9], "size": [1.0, 1.4, 1.2]}},
        {"id": "ball", "kind": "sphere", "params": {"center": [1, 0, 0], "radius": 0.6}, "material": "alu"}],
        "csg": {"op": "union", "args": [{"op": "difference", "args": ["body", "hole"]}, "ball"]}}
    (tmp_path / "design.json").write_text(json.dumps(design))
    _check(run(str(tmp_path / "design.json"), str(tmp_path / "run"), "field_tree", "cpp", elements=18))


def _spheres(n, materials):
    rng = np.random.default_rng(3)
    solids = [{"id": f"s{i}", "kind": "sphere", "params": {"center": rng.uniform(-1, 1, 3).tolist(), "radius": 0.45},
               "material": materials[i % len(materials)]} for i in range(n)]
    tree = "s0"
    for i in range(1, n):
        tree = {"op": "difference" if i % 6 == 0 else "union", "args": [tree, f"s{i}"]}
    return {"schema": "moris-cad/1", "dimension": 3, "solids": solids, "csg": tree}


def test_24_solids_one_material_field_tree(tmp_path):
    (tmp_path / "design.json").write_text(json.dumps(_spheres(24, ["steel"])))
    res = run(str(tmp_path / "design.json"), str(tmp_path / "run"), "auto", "cpp", elements=16)
    assert res["strategy"] == "field_tree" and res["geometry_order"] == ["mat_steel"]
    _check(res)


def test_six_overlapping_solids_two_materials_need_a_fine_grid(tmp_path):
    """One geometry per solid. With 16 elements per axis XTK crashes on this design; with 32 it is correct."""
    (tmp_path / "design.json").write_text(json.dumps(_spheres(6, ["alu", "steel"])))
    res = run(str(tmp_path / "design.json"), str(tmp_path / "run"), "phase_table", "cpp", elements=32)
    assert len(res["geometry_order"]) == 6
    _check(res)


@pytest.mark.parametrize("axis", [[1, 0, 0], [0, 0, 1]])
def test_torus_object_file_in_moris(axis, tmp_path):
    """A torus as an OBJ file, with its axis along x and along z. Before PR 108 fixed the object
    reader, Moris lost about a quarter of the volume for axis z without an error. Set
    MORIS_WITHOUT_PR108=1 to run against such an old build; it then checks that the loss is still there."""
    solid = {"id": "t", "kind": "torus", "material": "steel",
             "params": {"center": [0, 0, 0], "axis": axis, "major_radius": 0.8, "minor_radius": 0.3}}
    (tmp_path / "design.json").write_text(json.dumps({"schema": "moris-cad/1", "dimension": 3, "solids": [solid], "csg": "t"}))
    res = run(str(tmp_path / "design.json"), str(tmp_path / "run"), "phase_table", "cpp", elements=20)
    assert res["status"] == "ok"
    exact = 2 * np.pi**2 * 0.8 * 0.3**2
    if axis[0] == 1 or not os.environ.get("MORIS_WITHOUT_PR108"):
        assert res["mismatches"] == 0 and res["phase_volumes"]["steel"] == pytest.approx(exact, rel=0.08)
    else:
        assert res["mismatches"] > 100 and res["phase_volumes"]["steel"] < 0.8 * exact
