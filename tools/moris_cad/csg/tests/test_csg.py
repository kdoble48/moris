import json

import numpy as np
import pytest

from moris_cad.csg import (CsgError, Design, choose_strategy, compile_design, design_factory_order, evaluate,
                           evaluate_material, normalize, simulate_moris)
from moris_cad.csg.compiler import AUTO_PHASE_TABLE_MAX, reference_phases, table_index_signs
from moris_cad.csg.emit import to_cpp, to_json, to_meshgen_xml, write_outputs
from moris_cad.csg.tools import TOOLS

SPHERES = [{"id": s, "kind": "sphere", "params": {"center": c, "radius": 1.0}, "material": m}
           for s, c, m in [("a", [0, 0, 0], "steel"), ("b", [1, 0, 0], "alu"), ("c", [0, 1, 0], "steel")]]


def design(csg, solids=SPHERES):
    return Design({"schema": "moris-cad/1", "dimension": 3, "solids": solids, "csg": csg})


def contract_example():
    return {
        "schema": "moris-cad/1", "name": "bracket", "units": "m", "dimension": 3,
        "parameters": {"hole_r": {"value": 0.2, "min": 0.1, "max": 0.3, "design_variable": True}},
        "solids": [
            {"id": "body", "kind": "box", "params": {"center": [0, 0, 0], "size": [2, 2, 2]}, "material": "steel"},
            {"id": "hole", "kind": "cylinder",
             "params": {"center": [0, 0, 0], "axis": [0, 0, 1], "radius": {"$param": "hole_r"}, "height": 3.0}}],
        "csg": {"op": "difference", "args": ["body", "hole"]},
    }


def test_normalize_flattens_and_rejects():
    n = normalize({"op": "union", "args": ["a", {"op": "union", "args": ["b", "a"]}]})
    assert n == {"op": "union", "args": ["a", "b"]}
    n = normalize({"op": "difference", "args": [{"op": "difference", "args": ["a", "b"]}, {"op": "union", "args": ["c", "b"]}]})
    assert n == {"op": "difference", "args": ["a", "b", "c"]}
    with pytest.raises(CsgError, match="not in 'solids'"):
        normalize("zz", ["a"])
    with pytest.raises(CsgError, match="unknown csg op"):
        normalize({"op": "xor", "args": ["a"]})


def test_material_rule():
    t, f = np.array([True]), np.array([False])
    idx = {"a": 0, "b": 1, "c": 0}
    tree = {"op": "union", "args": [{"op": "difference", "args": ["a", "b"]}, "b"]}
    assert evaluate_material(tree, {"a": t, "b": t}, idx)[0] == 1  # a is cut away there, b fills it
    assert evaluate_material(tree, {"a": t, "b": f}, idx)[0] == 0
    assert evaluate_material({"op": "intersection", "args": ["b", "a"]}, {"a": t, "b": t}, idx)[0] == 1
    assert evaluate_material(tree, {"a": f, "b": f}, idx)[0] == -1


def test_phase_table_bit_order_matches_moris():
    """Entry = sum_i 2^(n-1-i) * (geometry i positive); geometry 0 is the most significant bit."""
    c = compile_design(design({"op": "difference", "args": ["a", "b"]}), "phase_table")
    assert c.geometry_order == ["a", "b"]
    # entries: 0 = in a, in b | 1 = in a, out b | 2 = out a, in b | 3 = out both
    assert c.phase_names == ["steel", "void"]
    assert c.phase_table == [1, 0, 1, 1]
    signs = table_index_signs(3)
    assert signs[4].tolist() == [True, False, False] and signs[1].tolist() == [False, False, True]


def test_single_solid_matches_moris_default_table():
    c = compile_design(design("a"), "phase_table")
    assert c.phase_table == [0, 1]  # the default table for one geometry: inside = phase 0
    assert compile_design(design("a"), "field_tree").phase_table == [0, 1]
    assert compile_design(design("a"), void_phase="first").phase_table == [1, 0]


def test_lists_are_in_an_order_moris_can_build():
    """Moris stops at a geometry whose dependencies are not built yet, so helpers come first."""
    solids = [{"id": "body", "kind": "box", "params": {"center": [0, 0, 0], "size": [2, 2, 2]}, "material": "steel"},
              {"id": "ball", "kind": "sphere", "params": {"center": [1, 0, 0], "radius": 0.5}, "material": "alu"}]
    d = design({"op": "union", "args": ["body", "ball"]}, solids)
    for strategy in ("phase_table", "field_tree"):
        c = compile_design(d, strategy)
        seen = set()
        for p in c.lists:
            assert all(dep in seen for dep in p["set"].get("dependencies", [])), p["name"]
            seen.add(p["name"])
        assert design_factory_order(c.lists) == c.geometry_order
        pts = np.random.default_rng(0).uniform(-2, 2, (5000, 3))
        assert np.array_equal(simulate_moris(c, d, pts), reference_phases(d, c, pts))
    c = compile_design(d, "phase_table")
    assert c.geometry_order == ["body", "ball"] and len(c.helpers) == 6 and len(c.phase_table) == 4
    with pytest.raises(CsgError, match="before its dependencies"):
        design_factory_order(list(reversed(c.lists)))


def test_object_file_fields_are_named_by_path_and_owned_by_a_geometry():
    solids = [SPHERES[0], {"id": "t", "kind": "torus", "params": {"major_radius": 1, "minor_radius": 0.3}}]
    c = compile_design(design({"op": "difference", "args": ["a", "t"]}, solids), "field_tree")
    assert c.geometry_order == ["t.obj", "mat_steel"]  # Moris names the field after the file
    assert [p for p in c.lists if p["name"] == "not_t.obj"][0]["set"]["dependencies"] == ["t.obj"]
    assert c.phase_function == ["if ( !aGeometrySigns.test( 1 ) ) return 0;    // mat_steel", "return 1;    // void"]
    assert c.phase_table == [0, 1, 0, 1]  # the sign of t.obj is ignored
    assert any("also listed as geometries" in w for w in c.warnings)


def test_shared_and_nested_operands_share_fields():
    tree = {"op": "union", "args": [{"op": "difference", "args": ["a", "b"]}, {"op": "difference", "args": ["c", "b"]}]}
    c = compile_design(design(tree), "field_tree")
    names = [p["name"] for p in c.geometries + c.helpers]
    assert names.count("not_b") == 1 and names.count("b") == 1 and len(names) == len(set(names))
    assert c.geometry_order == ["mat_steel"] and c.phase_names == ["steel", "void"]


def test_irrelevant_solid_and_unreachable_material():
    c = compile_design(design({"op": "union", "args": ["a", {"op": "intersection", "args": ["a", "b"]}]}), "phase_table")
    assert c.geometry_order == ["a"]
    assert any("'b' never changes" in w for w in c.warnings)
    assert any("material 'alu' never occurs" in w for w in c.warnings)
    assert c.phase_names == ["steel", "void"]


def test_disjoint_bounding_boxes_flag_empty_phase():
    solids = [SPHERES[0], {"id": "far", "kind": "sphere", "params": {"center": [9, 0, 0], "radius": 1.0}, "material": "alu"}]
    c = compile_design(design({"op": "intersection", "args": ["far", "a"]}, solids), "phase_table")
    assert c.report["infeasible_entries"] == 1
    assert any("phase is empty" in w for w in c.warnings)


def test_strategy_choice():
    assert choose_strategy(AUTO_PHASE_TABLE_MAX, 1)[0] == "phase_table"
    s, why = choose_strategy(AUTO_PHASE_TABLE_MAX + 1, 1)
    assert s == "field_tree" and "512" in why
    s, why = choose_strategy(AUTO_PHASE_TABLE_MAX + 1, 2)  # several materials: never two geometries on one surface
    assert s == "phase_table" and "phase function" in why
    many = [{"id": f"s{i}", "kind": "sphere", "params": {"center": [i * 0.5, 0, 0], "radius": 1.0}} for i in range(30)]
    d = design({"op": "union", "args": [s["id"] for s in many]}, many)
    c = compile_design(d)
    assert c.strategy == "field_tree" and len(c.phase_table) == 2 and len(c.geometries) == 1
    assert len(compile_design(d, "phase_table").phase_function) > 30


def test_outputs_for_contract_example(tmp_path):
    (tmp_path / "design.json").write_text(json.dumps(contract_example()))
    res = TOOLS["csg_compile"](str(tmp_path / "design.json"), str(tmp_path / "out"))
    json.dumps(res)
    assert res["strategy"] == "phase_table" and res["phase_names"] == ["steel", "void"]
    assert res["paths"]["meshgen_xml"] is None  # the box needs combined fields
    cpp = (tmp_path / "out" / "csg_gen_parameters.cpp").read_text()
    assert 'aParameterLists.set( "phase_function_name", "csg_phase_function" );' in cpp
    assert 'aParameterLists.set( "number_of_phases", 2 );' in cpp and 'set( "phase_table"' not in cpp
    assert "bool tR2 = tIn0 && !tIn1;" in cpp and "return tM2 < 0 ? 1 : tPhases[ tM2 ];" in cpp
    assert "aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );" in cpp
    assert "aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_field_parameter_list( gen::Field_Type::PLANE ) );" in cpp
    assert cpp.index('"body__zhi"') < cpp.index("Field_Type::COMBINED_FIELDS")  # helpers first
    full = (tmp_path / "out" / "csg_input.cpp").read_text()
    assert "void HMRParameterList( Module_Parameter_Lists& ) {}" in full
    assert 'aParameterLists.set( "dependencies", "body__xlo", "body__xhi"' in cpp
    obj = (tmp_path / "out" / "hole.obj").read_text().splitlines()
    assert all(len(l.split()) == 4 and l[0] in "vf" and "/" not in l for l in obj)
    data = json.loads((tmp_path / "out" / "csg_moris.json").read_text())
    assert data["gen"]["general"] == {"phase_function_name": "csg_phase_function", "number_of_phases": 2}
    # the hole radius comes from the parameter
    d = Design.load(tmp_path / "design.json")
    assert d.solids["hole"]["params"]["radius"] == 0.2


def test_meshgen_xml_for_spheres_and_plane():
    solids = SPHERES[:2] + [{"id": "cut", "kind": "plane", "params": {"point": [0, 0, 0.2], "normal": [0, 0, 1]}}]
    d = design({"op": "intersection", "args": [{"op": "union", "args": ["a", "b"]}, "cut"]}, solids)
    c = compile_design(d, "phase_table")
    xml = to_meshgen_xml(c)
    assert xml.count("<Geometry ") == 3 and 'geom="plane"' in xml
    # 8 entries, steel = 0, alu = 1, void = 2; below the plane and inside a
    assert "<PhaseMap>0,0;1,2;2,0;3,2;4,1;5,2;6,2;7,2</PhaseMap>" in xml
    with pytest.raises(CsgError):
        to_meshgen_xml(compile_design(d, "field_tree"))
    assert "gen::Field_Type::COMBINED_FIELDS" in to_cpp(compile_design(d, "field_tree"))


def test_parameter_names_exist_in_moris():
    """Every emitted parameter name is defined in projects/PRM/src/fn_PRM_GEN_Parameters.hpp."""
    from pathlib import Path

    prm = Path(__file__).resolve().parents[4] / "projects" / "PRM" / "src" / "fn_PRM_GEN_Parameters.hpp"
    text = prm.read_text()
    solids = SPHERES + [{"id": "e", "kind": "ellipsoid", "params": {"center": [0, 0, 0], "size": [1, 2, 3]}},
                        {"id": "t", "kind": "torus", "params": {"major_radius": 1, "minor_radius": 0.2}},
                        {"id": "bx", "kind": "box", "params": {"size": [1, 1, 1]}}]
    c = compile_design(design({"op": "difference", "args": [{"op": "union", "args": ["a", "b", "e", "bx"]}, "t", "c"]}, solids), "field_tree")
    for p in c.lists:
        assert f"gen::Field_Type::{p['field_type']}" in text
        for k in ["name"] + list(p["set"]):
            assert f'"{k}"' in text, k
    for k in list(to_json(c)["gen"]["general"]) + ["phase_table", "print_phase_table"]:
        assert f'"{k}"' in text


def test_larger_trees_agree_with_direct_evaluation():
    """12 and 40 solids, two materials: emitted parameters reproduce the tree at every sampled point."""
    rng = np.random.default_rng(5)
    for n, strategies in ((12, ("phase_table", "field_tree")), (40, ("field_tree",))):
        solids = [{"id": f"s{i}", "kind": "sphere", "params": {"center": rng.uniform(-2, 2, 3).tolist(), "radius": 1.0},
                   "material": "steel" if i % 2 else "alu"} for i in range(n)]
        tree = "s0"
        for i in range(1, n):
            op = ["union", "difference", "intersection"][int(rng.integers(0, 3)) if i % 5 == 0 else 0]
            tree = {"op": op, "args": [tree, f"s{i}"]} if i % 4 else {"op": "union", "args": [f"s{i}", tree]}
        d = design(tree, solids)
        pts = rng.uniform(-3.2, 3.2, (20000, 3))
        for strategy in strategies:
            c = compile_design(d, strategy)
            ref = reference_phases(d, c, pts)
            assert len(set(ref.tolist())) == 3
            assert np.array_equal(simulate_moris(c, d, pts), ref)


def test_ids_that_become_the_same_moris_name_are_refused():
    solids = [{**SPHERES[0], "id": "p-1"}, {**SPHERES[1], "id": "p_1"}]
    with pytest.raises(CsgError, match="both become the Moris name 'p_1'"):
        compile_design(design({"op": "union", "args": ["p-1", "p_1"]}, solids))
