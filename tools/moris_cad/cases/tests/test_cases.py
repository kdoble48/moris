"""Tests that need no Moris build. Names are checked against the checkout this file is in."""

import copy
import json
import math
import re
import xml.etree.ElementTree as ElementTree
from itertools import product
from pathlib import Path

import pytest

from moris_cad.cases import CaseError, build_case, compile_case, create_case, templates
from moris_cad.cases.__main__ import main
from moris_cad.cases.cpp_writer import cpp_value, write_cpp
from moris_cad.cases.design import Variable, load_design
from moris_cad.cases.geometry import build_geometry, identifier, phase_table, used_variables
from moris_cad.cases.materials import get_material
from moris_cad.cases.model import Enum, Pair, Vec, check_references
from moris_cad.cases.regions import triangle_area, triangle_distance
from moris_cad.cases.schema import check_names, find_moris_root, load_schema
from moris_cad.cases.tools import TOOLS
from moris_cad.cases.xml_writer import _LISTS, write_xml, xml_value

EXAMPLES = Path(__file__).parents[1] / "examples"
CASES = [("linear_elasticity", "cantilever"), ("heat_conduction", "heated_bar"),
         ("compliance_minimization", "short_cantilever"), ("compliance_minimization", "plate_with_hole"),
         ("dimension_optimization", "beam_with_hole")]
ROOT = find_moris_root()


@pytest.fixture(scope="module")
def schema():
    if ROOT is None:
        pytest.skip("no Moris checkout")
    return load_schema(ROOT)


def example(name):
    return json.loads((EXAMPLES / f"{name}.json").read_text())


def parameters(case, module, submodule=None):
    return [block.parameters for block in case.find(module, submodule)]


@pytest.mark.parametrize("template, name", CASES)
def test_every_parameter_name_exists_in_moris(schema, template, name):
    case = create_case(template, EXAMPLES / f"{name}.json", schema=schema)
    assert check_names(case, schema) == []
    assert check_references(case) == []
    # The same check by plain text search, so that a parser mistake cannot hide a wrong name.
    text = "\n".join(path.read_text() for path in (ROOT / "projects/PRM/src").glob("fn_PRM_*"))
    assert [key for block in case.blocks for key in block.parameters if f'"{key}"' not in text] == []


def test_wrong_names_types_and_enum_values_are_found(schema):
    case = create_case("linear_elasticity", EXAMPLES / "cantilever.json")
    case.find("XTK")[0].parameters["ghost_stabilisation"] = True
    case.find("FEM", "IWG")[0].parameters["IWG_type"] = Enum("fem::IWG_Type", "STRUC_LINEAR_BULKY")
    case.find("SOL", "LINEAR_ALGORITHMS")[0].parameters["AZ_solver"] = 1
    problems = check_names(case, schema)
    assert len(problems) == 3
    assert "ghost_stabilisation" in problems[0] and "BULKY" in problems[1] and "AZ_solver" in problems[2]


def test_schema_reads_type_specific_parameters(schema):
    level_set = "create_level_set_geometry_parameter_list"
    assert "radius" in schema.names(level_set, "SPHERE")
    assert "radius" not in schema.names(level_set, "PLANE")
    assert "isocontour_threshold" in schema.names(level_set, "PLANE")
    assert "number_of_fields_x" in schema.names("create_field_array_parameter_list", "SPHERE")
    assert schema.has_case("create_optimization_algorithm_parameter_list", "GCMMA")


def test_undefined_references_are_found():
    case = create_case("linear_elasticity", EXAMPLES / "cantilever.json")
    case.find("FEM", "IWG")[0].parameters["leader_constitutive_models"] = "CMMissing,ElastLinIso"
    case.find("SOL", "TIME_SOLVERS")[0].parameters["TSA_Output_Criteria"] = "Missing_Function"
    assert len(check_references(case)) == 2


def test_phase_table_has_geometry_zero_as_highest_bit():
    design = example("cantilever")
    geometry = build_geometry(load_design(design))
    # The clamped end is the domain boundary, so five faces are left.
    assert [level_set.name for level_set in geometry.level_sets] == ["beam_x+", "beam_y-", "beam_y+", "beam_z-", "beam_z+"]
    assert phase_table(geometry, "beam") == [1] + [0] * 31


def test_csg_agrees_with_the_shape_itself():
    design = example("cantilever")
    design["solids"] += [
        {"id": "shelf", "kind": "box", "material": "steel", "params": {"center": [0.5, 0.0, 0.06], "size": [0.4, 0.1, 0.02]}},
        {"id": "hole", "kind": "cylinder", "params": {"center": [0.5, 0, 0], "axis": [0, 0, 2], "radius": 0.03, "height": 1}}]
    design["csg"] = {"op": "difference", "args": [{"op": "union", "args": ["beam", "shelf"]}, "hole"]}
    loaded = load_design(design)
    geometry = build_geometry(loaded)
    names = [level_set.name for level_set in geometry.level_sets]
    # The shelf stands on the beam: its bottom is the beam's top from the other side, and its y faces are shared.
    assert "shelf_z-" not in names and "shelf_y+" not in names

    def inside(x, y, z):
        beam = 0 < x < 1 and abs(y) < 0.05 and abs(z) < 0.05
        shelf = 0.3 < x < 0.7 and abs(y) < 0.05 and 0.05 < z < 0.07
        return (beam or shelf) and math.hypot(x - 0.5, y) > 0.03

    table = phase_table(geometry, loaded.csg)
    for point in product([0.013 + 0.049 * i for i in range(22)], [-0.0761 + 0.021 * i for i in range(8)],
                         [-0.0763 + 0.0171 * i for i in range(9)]):
        index = 0
        for level_set in geometry.level_sets:
            index = 2 * index + (level_set.value(point) > 0)
        assert (table[index] == 1) == inside(*point), point


@pytest.mark.parametrize("solid, inside, outside", [
    ({"kind": "cylinder", "params": {"center": [0, 0, 0], "axis": [1, 0, 0], "radius": 1, "height": 4}}, (1.9, 0.9, 0), (2.1, 0, 0)),
    ({"kind": "capsule", "params": {"center": [0, 0, 0], "radius": 1, "height": 4}}, (0, 0, 1.9), (0.9, 0, 1.9)),
    ({"kind": "cone", "params": {"center": [0, 0, 0], "radius": 1, "height": 2}}, (0.9, 0, -0.95), (0.6, 0, 0)),
    ({"kind": "torus", "params": {"center": [0, 0, 0], "major_radius": 2, "minor_radius": 0.5}}, (0, 2.4, 0), (0, 0, 0)),
    ({"kind": "ellipsoid", "params": {"center": [0, 0, 0], "size": [4, 2, 2]}}, (1.9, 0, 0), (0, 1.1, 0)),
    ({"kind": "sphere", "params": {"center": [1, 0, 0], "radius": 1}}, (1.9, 0, 0), (-0.1, 0, 0)),
])
def test_solids(solid, inside, outside):
    design = {"schema": "moris-cad/1", "name": "s", "units": "m", "dimension": 3, "solids": [{"id": "s", **solid}],
              "domain": {"origin": [-3, -3, -3], "size": [6, 6, 6], "elements": [6, 6, 6]}}
    loaded = load_design(design)
    geometry = build_geometry(loaded)
    assert geometry.solid_at("s", inside) and not geometry.solid_at("s", outside)


def test_regions_use_grid_sides_or_masks():
    case = create_case("linear_elasticity", EXAMPLES / "cantilever.json")
    clamp, tip = case.regions
    assert clamp["mesh_set_names"] == ["SideSet_4_n_p1", "SideSet_4_c_p1"] and not clamp["position_mask"]
    assert tip["mesh_set_names"] == ["iside_b0_1_b1_0"] and tip["position_mask"]
    assert tip["area_criterion"] == "IQIArea_tip" and case.criteria[-1] == "IQIArea_tip"


def test_plane_that_misses_the_material_is_refused():
    design = example("cantilever")
    design["regions"][1]["selector"]["point"] = [1.05, 0, 0]
    with pytest.raises(CaseError, match="no surface"):
        create_case("linear_elasticity", design)


def test_mesh_with_painted_faces(tmp_path):
    corners = list(product((-0.2, 1.0), (-0.05, 0.05), (-0.05, 0.05)))
    faces = [(5, 7, 8), (5, 8, 6), (1, 2, 4), (1, 4, 3)]
    (tmp_path / "beam.obj").write_text("".join("v %g %g %g\n" % c for c in corners) + "".join("f %d %d %d\n" % f for f in faces))
    design = example("cantilever")
    design["solids"] = [{"id": "beam", "kind": "mesh", "file": "beam.obj", "material": "steel"}]
    design["regions"][1]["selector"] = {"type": "face_ids", "ids": [0, 1], "tol": 1e-4}
    (tmp_path / "design.json").write_text(json.dumps(design))
    manifest = build_case("linear_elasticity", tmp_path / "design.json", tmp_path / "out")
    assert manifest["files"] == ["beam.obj"] and (tmp_path / "out/beam.obj").is_file()
    assert manifest["regions"][1]["expected_area"] == pytest.approx(0.01)
    assert "not closed" in manifest["warnings"][0] and "expected_area" in manifest["warnings"][1]
    design["regions"][1]["selector"]["ids"] = [4]
    with pytest.raises(CaseError, match="between 0 and 3"):
        create_case("linear_elasticity", load_design(design, tmp_path))


def _brick(folder, edge=()):
    """A closed box mesh, 1.2 x 0.1 x 0.1. ``edge`` moves the two corners x+ y+, which tilts the faces there."""
    corners = [list(c) for c in product((-0.2, 1.0), (-0.05, 0.05), (-0.05, 0.05))]
    for corner in corners[6:]:
        corner[:2] = edge or corner[:2]
    faces = [(5, 7, 8), (5, 8, 6), (1, 2, 4), (1, 4, 3), (1, 5, 6), (1, 6, 2), (3, 4, 8), (3, 8, 7), (1, 3, 7), (1, 7, 5),
             (2, 6, 8), (2, 8, 4)]
    (folder / "beam.obj").write_text("".join("v %g %g %g\n" % tuple(c) for c in corners)
                                     + "".join("f %d %d %d\n" % f for f in faces))
    design = example("cantilever")
    design["solids"] = [{"id": "beam", "kind": "mesh", "file": "beam.obj", "material": "steel"}]
    design["regions"][1]["selector"] = {"type": "face_ids", "ids": [0, 1]}
    return design


def _tolerance_of(case):
    return float(re.search(r"Distance_To_Triangle\( x, tTriangle \) <= ([\d.e-]+)", "\n".join(case.functions))[1])


@pytest.fixture
def without_named_faces(monkeypatch):
    """A checkout from before named_faces, where a position mask selects the faces."""
    has = templates._has_parameter
    monkeypatch.setattr(templates, "_has_parameter", lambda schema, factory, name: name != "named_faces"
                        and has(schema, factory, name))


def test_closed_mesh_keeps_its_sharp_edges(tmp_path, schema, without_named_faces):
    design = _brick(tmp_path)
    cell = min(load_design(design, tmp_path).domain.cell)
    case = create_case("linear_elasticity", load_design(design, tmp_path), schema=schema)
    assert not check_names(case, schema)
    # Moris stops at any other parameter here, also at a name.
    assert parameters(case, "GEN", "GEOMETRIES") == [{"file_path": "./beam.obj", "crisp_edges": True}]
    assert "create_surface_mesh_geometry_parameter_list()" in write_cpp(case)
    # The load covers a whole flat face with sharp edges, so the cut follows it and nothing else is within reach.
    assert _tolerance_of(case) == pytest.approx(0.01 * cell) and not case.warnings

    # Half of the face ends inside the flat face, where the mesh has no edge to follow.
    design["regions"][1]["selector"]["ids"] = [0]
    case = create_case("linear_elasticity", load_design(design, tmp_path), schema=schema)
    assert _tolerance_of(case) == pytest.approx(0.01 * cell) and "approximates" in case.warnings[0]

    rounded = create_case("linear_elasticity", load_design(design, tmp_path), {"crisp_edges": False}, schema=schema)
    assert rounded.find("GEN", "GEOMETRIES")[0].type.value == "SIGNED_DISTANCE_OBJECT"
    assert _tolerance_of(rounded) == pytest.approx(0.5 * cell)


def test_faces_that_meet_in_a_shallow_bend_keep_the_wide_tolerance(tmp_path, without_named_faces):
    design = _brick(tmp_path, edge=(1.02, 0.15))
    design["regions"][1]["selector"]["ids"] = [6, 7]
    loaded = load_design(design, tmp_path)
    # The upper face now rises by 0.1 on a length of 1.22. Its neighbours are at right angles, so it is still followed.
    assert _tolerance_of(create_case("linear_elasticity", loaded)) == pytest.approx(0.01 * min(loaded.domain.cell))
    # Bent along its diagonal by a few degrees, it is not.
    path = tmp_path / "beam.obj"
    lines = path.read_text().splitlines()
    lines[7] = "v 1.02 0.16 0.05"
    path.write_text("\n".join(lines))
    assert _tolerance_of(create_case("linear_elasticity", loaded)) == pytest.approx(0.5 * min(loaded.domain.cell))


def test_regions_on_a_mesh_get_side_sets_of_their_own(tmp_path, schema):
    design = _brick(tmp_path)
    design["regions"][0].update(solid="beam", selector={"type": "face_ids", "ids": [2, 3]})
    design["regions"][1].update(id="load end", solid="beam", kind="force", value=[0, 0, -1000.0])
    design["regions"].append({**design["regions"][1], "id": "again"})
    case = create_case("linear_elasticity", load_design(design, tmp_path), schema=schema)
    assert not check_names(case, schema)
    assert parameters(case, "GEN", "GEOMETRIES") == [
        {"file_path": "./beam_named_faces.obj", "crisp_edges": True, "named_faces": True}]
    first, load, again = case.regions
    key = identifier("load end")
    assert load["mesh_set_names"] == [f"iside_b0_1_b1_0_{key}"] and not load["position_mask"]
    assert first["mesh_set_names"] == [f"iside_b0_1_b1_0_{identifier(first['id'])}"]
    # A triangle has one name, so the second load on the same face still needs the position.
    assert again["mesh_set_names"] == ["iside_b0_1_b1_0"] and again["position_mask"]
    # The written mesh has the groups, and is otherwise the same.
    assert not case.files
    lines = case.contents["beam_named_faces.obj"].splitlines()
    assert [line for line in lines if not line.startswith("g")] == (tmp_path / "beam.obj").read_text().splitlines()
    assert lines[8:15] == [f"g {key}", "f 5 7 8", "f 5 8 6", f"g {identifier(first['id'])}", "f 1 2 4", "f 1 4 3", "g"]


@pytest.mark.parametrize("gap, sides", [(0.02, []), (0.0, ["SideSet_2_n_p1", "SideSet_2_c_p1"])])
def test_a_face_only_needs_a_position_where_it_touches_the_grid_border(tmp_path, schema, gap, sides):
    design = _brick(tmp_path)
    design["domain"] = {"origin": [-0.22, -0.07, -0.07], "size": [1.22 + gap, 0.14, 0.14], "elements": [122, 14, 14]}
    design["regions"] = [{"id": "end", "kind": "fixed", "solid": "beam", "selector": {"type": "face_ids", "ids": [0, 1]}}]
    region, = create_case("linear_elasticity", load_design(design, tmp_path), schema=schema).regions
    assert region["mesh_set_names"] == (["iside_b0_1_b1_0", *sides] if sides else ["iside_b0_1_b1_0_end"])
    assert bool(region["position_mask"]) == bool(sides)


def test_a_case_does_not_overwrite_the_meshes_of_the_design(tmp_path):
    design = _brick(tmp_path)
    design["regions"][0].update(solid="beam", selector={"type": "face_ids", "ids": [2, 3]})
    mesh = tmp_path / "beam.obj"
    mesh.write_text("g mine\n" + mesh.read_text())
    before = mesh.read_text()
    (tmp_path / "design.json").write_text(json.dumps(design))
    # In the folder of the design, the mesh with the names of the regions is another file.
    manifest = build_case("linear_elasticity", tmp_path / "design.json", tmp_path)
    assert mesh.read_text() == before and "beam_named_faces.obj" in manifest["files"]
    assert "./beam_named_faces.obj" in (tmp_path / manifest["source"]).read_text()
    # A solid whose copied mesh would replace the mesh of another solid
    design["solids"] = [{"id": "other", "kind": "mesh", "file": "beam.obj", "material": "steel"},
                        {"id": "beam", "kind": "mesh", "file": "other.obj", "material": "steel"}]
    design["csg"] = {"op": "union", "args": ["other", "beam"]}
    (tmp_path / "other.obj").write_text(before)
    (tmp_path / "design.json").write_text(json.dumps(design))
    with pytest.raises(CaseError, match="would overwrite the mesh file"):
        build_case("linear_elasticity", tmp_path / "design.json", tmp_path)
    assert mesh.read_text() == before and (tmp_path / "other.obj").read_text() == before


def test_the_energy_of_an_optimization_includes_the_weak_springs():
    case = create_case("compliance_minimization", EXAMPLES / "short_cantilever.json")
    energy = next(entry for entry in parameters(case, "FEM", "IQI") if entry["IQI_name"] == "IQIStrainEnergy")
    # They carry a load that has lost its supports. Without their energy, that design looks like the stiffest one.
    assert energy["leader_properties"] == "PropBedding,Bedding"


def test_a_checkout_without_crisp_edges_or_total_force_is_reported(tmp_path):
    class Old:
        def names(self, factory, kind=None):
            if factory == "create_surface_mesh_geometry_parameter_list":
                raise CaseError("no such function")
            return {"name"}

    design = _brick(tmp_path)
    case = create_case("linear_elasticity", load_design(design, tmp_path), schema=Old())
    assert case.find("GEN", "GEOMETRIES")[0].type.value == "SIGNED_DISTANCE_OBJECT" and "crisp_edges" in case.warnings[0]
    design["regions"][1].update(kind="force", value=[0, 0, -1000.0])
    with pytest.raises(CaseError, match="total force"):
        create_case("linear_elasticity", load_design(design, tmp_path), schema=Old())


@pytest.mark.parametrize("template", ["linear_elasticity", "compliance_minimization"])
def test_total_force_is_spread_over_the_measured_area(template, schema):
    design = example("cantilever")
    design["regions"][1].update(kind="force", value=[0, 0, -1000.0])
    case = create_case(template, design, schema=schema)
    assert not check_names(case, schema) and not check_references(case)
    load = next(entry for entry in parameters(case, "FEM", "IWG") if entry["IWG_name"] == "IWGLoad_tip")
    area = next(entry for entry in parameters(case, "FEM", "IQI") if entry["IQI_name"] == "IQIArea_tip")
    assert load["load_area_IQI"] == "IQIArea_tip" and load["mesh_set_names"] == area["mesh_set_names"]
    force = next(entry for entry in parameters(case, "FEM", "PROPERTIES") if entry["property_name"] == "PropTraction_tip")
    assert force["function_parameters"] == "0.0;0.0;-1000.0"
    # Moris needs the area among the criteria for the gradients, and the objective reads the ones before it by position.
    assert case.criteria[-1] == "IQIArea_tip" and case.criteria[0] == "IQIStrainEnergy"
    assert case.regions[1]["load_type"] == "total force" and "load_type" not in case.regions[0]


def test_load_per_area_stays_per_area(schema):
    case = create_case("linear_elasticity", EXAMPLES / "cantilever.json", schema=schema)
    assert not any("load_area_IQI" in entry for entry in parameters(case, "FEM", "IWG"))
    assert case.regions[1]["load_type"] == "force per area"


def test_triangle_distance_and_area():
    triangle = ((0, 0, 0), (1, 0, 0), (0, 1, 0))
    assert triangle_distance((0.2, 0.2, 0.5), triangle) == pytest.approx(0.5)
    assert triangle_distance((-3, 0, 4), triangle) == pytest.approx(5)
    assert triangle_distance((1, 1, 0), triangle) == pytest.approx(math.sqrt(0.5))
    assert triangle_area(triangle) == pytest.approx(0.5)


def test_supports_can_leave_directions_free():
    design = example("cantilever")
    design["regions"][0]["value"] = [0, None, 0.5]
    case = create_case("linear_elasticity", design)
    fixed = next(p for p in parameters(case, "FEM", "PROPERTIES") if p["property_name"] == "PropFixed_clamp")
    assert fixed["function_parameters"] == "0.0;0.0;0.5"
    select = next(code for code in case.functions if "Func_Select_clamp" in code)
    assert "( 0, 0 ) = 1.0" in select and "( 2, 2 ) = 1.0" in select and "( 1, 1 )" not in select


def test_pressure_pushes():
    design = example("cantilever")
    design["regions"][1].update(kind="pressure", value=3.0)
    case = create_case("linear_elasticity", design)
    pressure = next(p for p in parameters(case, "FEM", "PROPERTIES") if p["property_name"] == "PropPressure_tip")
    assert pressure["function_parameters"] == "-3.0"


def test_optimizer_follows_the_checkout(schema):
    class WithMMA:
        def enum_values(self, name):
            return {"GCMMA", "MMA"}

        def names(self, factory, kind=None):
            return set()

    design = EXAMPLES / "short_cantilever.json"
    assert create_case("compliance_minimization", design, schema=WithMMA()).find("OPT", "ALGORITHMS")[0].type.value == "MMA"
    old = create_case("compliance_minimization", design)
    assert old.find("OPT", "ALGORITHMS")[0].type.value == "GCMMA" and "GCMMA" in old.warnings[0]


def test_optimization_keeps_pads_and_removes_the_rest():
    case = create_case("compliance_minimization", EXAMPLES / "short_cantilever.json")
    # Bits: pads, then material field; 1 is outside the pads or solid.
    assert case.find("GEN")[0].parameters["phase_table"] == "1;1;2;1"
    assert [entry["name"] for entry in parameters(case, "GEN", "GEOMETRIES")] == ["pads", "material"]
    assert case.criteria == ["IQIStrainEnergy", "IQIVolume", "IQIVolumeRemoved", "IQIPerimeter"]


def _design_field(design, schema=None, **options):
    case = create_case("compliance_minimization", design, options, schema=schema)
    return case, parameters(case, "GEN", "GEOMETRIES")[-1]


def test_optimized_boundary_is_smoothed_by_default():
    case, field = _design_field(EXAMPLES / "short_cantilever.json")
    assert field["adv_filter_radius"] == pytest.approx(4 * 0.025) and field["use_cell_order_intersection"] is True
    assert [mesh["orders"].values for mesh in parameters(case, "HMR", "BSPLINE_MESHES")] == [(2,), (1,)]
    assert "adv_filter_radius" not in _design_field(EXAMPLES / "short_cantilever.json", filter_radius=0)[1]

    coarse = example("short_cantilever")
    coarse["domain"]["elements"] = [40, 20]
    assert _design_field(coarse)[1]["adv_filter_radius"] == pytest.approx(2 * 0.05)
    with pytest.raises(CaseError):
        _design_field(coarse, filter_radius=-1)


def test_filter_leaves_the_cad_shape_alone():
    case, _ = _design_field(EXAMPLES / "plate_with_hole.json")
    shape = parameters(case, "GEN", "GEOMETRIES")[:-1]
    assert len(shape) > 2
    assert not any({"adv_filter_radius", "discretization_mesh_index"} & set(entry) for entry in shape)


def test_3d_optimization_has_its_own_settings():
    design = example("short_cantilever")
    design.update(dimension=3, domain={"origin": [0, 0, 0], "size": [2, 1, 0.5], "elements": [24, 12, 6]})
    design["solids"][0]["params"] = {"center": [1, 0.5, 0.25], "size": [2, 1, 0.5]}
    design["regions"][0]["selector"] = {"type": "plane", "point": [0, 0, 0], "normal": [-1, 0, 0]}
    design["regions"][1].update(value=[0, -1, 0], selector={"type": "box", "min": [2, 0.4, 0], "max": [2, 0.6, 0.5]})
    case, field = _design_field(design)
    assert field["adv_filter_radius"] == pytest.approx(2 / 12) and "use_cell_order_intersection" not in field
    optimizer = case.find("OPT", "ALGORITHMS")[0].parameters
    assert optimizer["step_size"] == 0.03 and optimizer["max_its"] == 50
    assert "tPerimeterPenalty = 0.05" in "".join(case.functions)


def _block(folder):
    """A block of 2 x 1 x 0.5 as a mesh, held at one end, loaded at the other, with a region to keep at its bottom."""
    corners = list(product((0.0, 2.0), (0.0, 1.0), (0.0, 0.5)))
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    faces = [face for a, b, c, d in quads for face in ((a, b, c), (a, c, d))]
    (folder / "block.obj").write_text("".join(f"v {x} {y} {z}\n" for x, y, z in corners)
                                      + "".join(f"f {a + 1} {b + 1} {c + 1}\n" for a, b, c in faces))
    return {"schema": "moris-cad/1", "name": "block", "units": "m", "dimension": 3,
            "solids": [{"id": "block", "kind": "mesh", "file": "block.obj", "material": "steel"}],
            "csg": "block", "domain": {"origin": [-0.25, -0.25, -0.25], "size": [2.5, 1.5, 1], "elements": [20, 12, 8]},
            "regions": [{"id": name, "kind": kind, "value": value, "solid": "block", "selector": {"type": "face_ids", "ids": ids}}
                        for name, kind, value, ids in (("wall", "fixed", None, [0, 1]), ("end", "force", [0, 0, -1], [2, 3]),
                                                       ("bolt", "keep", 0.1, [8, 9]))]}


def _create(folder, design, **options):
    (folder / "design.json").write_text(json.dumps(design))
    return create_case("compliance_minimization", folder / "design.json", options)


def test_a_mesh_starts_as_itself(tmp_path):
    case = _create(tmp_path, _block(tmp_path), algorithm="mma")
    code, optimizer = "\n".join(case.functions), case.find("OPT", "ALGORITHMS")[0].parameters
    assert "Depth_In_Surface( aCoordinates, Surface_block, 12 )" in code and "tVolumeKept       = 0.99;" in code
    assert "tStressWeight     = 1.0;" in code and "tPerimeterPenalty = 1.0;" in code and case.criteria[4] == "IQIStress"
    field = parameters(case, "GEN", "GEOMETRIES")[-1]
    assert field["adv_filter_radius"] == pytest.approx(5 * 0.125) and optimizer["max_its"] == 200
    assert optimizer["settled_window"] == 10 and optimizer["settled_objective_change"] == 1e-3
    # The start value inside the pads is the upper bound, and the objective holds the variables that have it.
    assert field["discretization_upper_bound"] == pytest.approx(0.75 * 0.125) == -0.5 * field["discretization_lower_bound"]
    assert "tHeldValue        = 0.09375;" in code and "return 0.09375;" in code

    holes = _create(tmp_path, _block(tmp_path), start="holes")
    code = "\n".join(holes.functions)
    assert "Depth_In_Surface" not in code and "tVolumeKept       = 0.0;" in code and "tHeldValue        = 0.0;" in code
    assert "IQIStress" not in holes.criteria and holes.find("OPT", "ALGORITHMS")[0].parameters["max_its"] == 50


def test_the_start_shape_needs_a_mesh():
    with pytest.raises(CaseError, match="made of meshes"):
        create_case("compliance_minimization", EXAMPLES / "short_cantilever.json", {"start": "shape"})
    with pytest.raises(CaseError, match="start must be"):
        create_case("compliance_minimization", EXAMPLES / "short_cantilever.json", {"start": "balls"})


def test_material_stays_at_a_region_to_keep(tmp_path):
    design = _block(tmp_path)
    case = _create(tmp_path, design)
    code = "\n".join(case.functions)
    assert "Distance_bolt( aCoordinates ) - 0.1" in code and "Distance_end( aCoordinates ) - 0.25" in code
    # It is no load and no support, so it has no set.
    assert [region["id"] for region in case.regions] == ["wall", "end"] and "Inside_bolt" not in code

    design["regions"][2]["value"] = None
    with pytest.raises(CaseError, match="'bolt': a keep needs a value"):
        _create(tmp_path, design)
    # A support that is not to be kept has no pad.
    design["regions"][2] = {**design["regions"][0], "id": "mirror", "keep": False, "selector": {"type": "face_ids", "ids": [6, 7]}}
    assert "Distance_mirror( aCoordinates ) -" not in "\n".join(_create(tmp_path, design).functions)


def test_a_checkout_without_the_filter_is_reported():
    class Old:
        def enum_values(self, name):
            return {"MMA"}

        def names(self, factory, kind=None):
            return {"name"}

    case, field = _design_field(EXAMPLES / "short_cantilever.json", Old())
    assert "adv_filter_radius" not in field and "adv_filter_radius" in case.warnings[0]


def test_materials_are_converted_from_si():
    assert get_material("steel", "mm").youngs_modulus == pytest.approx(210e3)
    assert get_material("steel", "mm").conductivity == pytest.approx(0.05)
    assert get_material("steel", "mm", {"steel": {"youngs_modulus": 200e9}}).youngs_modulus == pytest.approx(200e3)
    assert get_material("goo", "m", {"goo": {"density": 5, "color": "red"}}).density == 5
    for name, custom in (("unobtainium", None), ("goo", {"goo": {"poisson_ratio": 0.5}}), ("goo", {"goo": {"density": 0}})):
        with pytest.raises(CaseError):
            get_material(name, "m", custom)


@pytest.mark.parametrize("change, message", [
    (lambda d: d.pop("domain"), "domain"),
    (lambda d: d["regions"].pop(0), "fixed"),
    (lambda d: d["regions"][1].update(value=[1]), "3 numbers"),
    (lambda d: d["solids"][0].pop("material"), "no material"),
    (lambda d: d["solids"][0]["params"].update(size=[{"$param": "nope"}, 1, 1]), "unknown parameter"),
    (lambda d: d.update(csg="nope"), "unknown solid"),
    (lambda d: d["regions"].append(copy.deepcopy(d["regions"][0])), "unique"),
])
def test_clear_errors(change, message):
    design = example("cantilever")
    change(design)
    with pytest.raises(CaseError, match=message):
        create_case("linear_elasticity", design)


def test_unknown_options_are_refused():
    for options in ({"ordre": 2}, {"order": 9}, {"volume_fraction": 1.5}, {"algorithm": "magic"}):
        with pytest.raises(CaseError):
            create_case("linear_elasticity", EXAMPLES / "cantilever.json", options)


def test_region_without_effect_is_reported():
    design = example("cantilever")
    design["regions"].append({**design["regions"][1], "id": "warm", "kind": "temperature", "value": 5})
    assert "warm" in create_case("linear_elasticity", design).warnings[0]


def test_cpp_values_and_names():
    assert cpp_value(True) == "true"
    assert cpp_value('a"b\\') == '"a\\"b\\\\"'
    assert cpp_value(Vec("uint", (1, 2))) == "Vector< uint >{ 1, 2 }"
    assert cpp_value(Pair("a", "b")) == 'std::pair< std::string, std::string >( "a", "b" )'
    assert identifier("tip") == "tip" and identifier("a b") != identifier("a-b")
    source = write_cpp(create_case("linear_elasticity", EXAMPLES / "cantilever.json"))
    assert source.count("{") == source.count("}")


def test_command_line_and_tools(tmp_path, capsys):
    design = str(EXAMPLES / "cantilever.json")
    assert main([design, "--template", "linear_elasticity", "--out", str(tmp_path / "a"), "--option", "order=1"]) == 0
    assert json.loads(capsys.readouterr().out)["run"] == ["moris", "./cantilever.so"]
    assert '"order", 1' in (tmp_path / "a/cantilever.cpp").read_text()
    assert main([design, "--template", "heat_conduction", "--out", str(tmp_path / "b")]) == 1
    assert "temperature" in capsys.readouterr().err
    assert json.dumps(TOOLS["list_case_templates"]())
    result = TOOLS["build_analysis_case"]("linear_elasticity", design, str(tmp_path / "c"), '{"order": 1}')
    assert json.dumps(result) and (tmp_path / "c/case.json").is_file()


def dimension_design(kind="box", **params):
    """A solid with the design variables ``a`` and ``b`` in the middle of a unit cube."""
    limits = {"min": 0.1, "max": 0.4, "design_variable": True}
    return {"schema": "moris-cad/1", "name": "part", "units": "m", "dimension": 3,
            "parameters": {"a": {"value": 0.3, **limits}, "b": {"value": 0.2, **limits}},
            "solids": [{"id": "part", "kind": kind, "material": "steel", "params": {"center": [0.5, 0.5, 0.5], **params}}],
            "regions": [], "domain": {"origin": [0, 0, 0], "size": [1, 1, 1], "elements": [4, 4, 4]}}


def test_named_dimensions_reach_moris():
    case = create_case("dimension_optimization", EXAMPLES / "beam_with_hole.json")
    bar, hole = parameters(case, "GEN", "GEOMETRIES")
    assert cpp_value(bar["size_y"]) == 'Design_Variable( 0.3, 0.62, 0.9, "height" )'
    assert cpp_value(hole["center_x"]) == 'Design_Variable( 0.6, 1.27, 2.0, "hole_x" )'
    # The ends of the bar are on the sides of the grid. They are moved away, so that they do not cut anything.
    assert bar["center_x"] - bar["size_x"] / 2 <= -4 and bar["center_x"] + bar["size_x"] / 2 >= 8
    assert [entry["name"] for entry in case.design_variables] == ["height", "width", "hole_x", "hole_r"]
    # Every other template takes the numbers as they are.
    other = create_case("linear_elasticity", EXAMPLES / "beam_with_hole.json")
    assert "Design_Variable" not in write_cpp(other) and other.design_variables == []


@pytest.mark.parametrize("kind, params, volume", [
    ("box", {"size": [{"$param": "a"}, {"$param": "b"}, 0.5]}, 0.3 * 0.2 * 0.5),
    ("sphere", {"radius": {"$param": "a"}}, 4 / 3 * math.pi * 0.3**3),
    ("cylinder", {"radius": {"$param": "a"}, "height": 0.6, "axis": [0, 1, 0]}, math.pi * 0.3**2 * 0.6),
    ("cone", {"radius": {"$param": "a"}, "height": 0.6, "axis": [2, 0, 0]}, math.pi * 0.3**2 * 0.6 / 3),
    ("capsule", {"radius": {"$param": "b"}, "height": 0.8}, math.pi * 0.2**2 * 0.4 + 4 / 3 * math.pi * 0.2**3),
    ("torus", {"major_radius": {"$param": "a"}, "minor_radius": 0.1}, 2 * math.pi**2 * 0.3 * 0.1**2),
])
def test_solids_with_design_variables_have_the_same_shape(kind, params, volume):
    design = load_design(dimension_design(kind, **params), variables=True)
    geometry = build_geometry(design, crisp_edges=True)
    assert len(geometry.level_sets) == 1
    assert {variable.name for variable in used_variables(geometry)} <= {"a", "b"}
    n = 60
    points = [(i + 0.5) / n for i in range(n)]
    inside = sum(geometry.solid_at("part", point) for point in product(points, repeat=3)) / n**3
    assert inside == pytest.approx(volume, rel=0.03)


def test_one_name_is_one_variable():
    size = {"$param": "a"}
    geometry = build_geometry(load_design(dimension_design(size=[size, size, {"$param": "b"}]), variables=True))
    assert [variable.name for variable in used_variables(geometry)] == ["a", "b"]


@pytest.mark.parametrize("change, message", [
    (lambda d: d["parameters"]["a"].pop("max"), "needs a min and a max"),
    (lambda d: d["parameters"]["a"].update(value=0.7), "needs a min and a max"),
    (lambda d: d["parameters"]["a"].update(min=0.3, max=0.3), "are equal"),
    (lambda d: d["parameters"]["a"].update(min=-0.1), "must stay positive"),
    (lambda d: d["parameters"].update(c={"value": 0.6, "expr": "2 * a"}), "computed from design variable 'a'"),
    (lambda d: d["parameters"].update(c={"value": 1, "min": 0, "max": 2, "design_variable": True}), "does not change any solid"),
    (lambda d: [entry.pop("design_variable") for entry in d["parameters"].values()], "mark at least one parameter"),
    (lambda d: d["solids"][0].update(kind="ellipsoid"), "cannot change the dimensions of solids of kind ellipsoid"),
])
def test_design_variables_that_cannot_work_are_refused(change, message):
    design = dimension_design(size=[{"$param": "a"}, {"$param": "b"}, 1])
    design["regions"] = [{"id": "wall", "kind": "fixed", "selector": {"type": "plane", "point": [0, 0, 0], "normal": [0, 0, -1]}}]
    change(design)
    with pytest.raises(CaseError, match=message):
        create_case("dimension_optimization", design)


def test_xml_values():
    assert [xml_value(value) for value in (True, 2, 0.5, "a,b", Enum("fem::IWG_Type", "STRUC"), Pair("UX,UY", "Displacement"),
                                           Vec("real", (1.0, 2.0)), Variable("r", 0.2, 0.1, 0.4))] == [
        "true", "2", "0.5", "a,b", "STRUC", "UX,UY | Displacement", "1.0, 2.0", "0.1, 0.2, 0.4, r"]


@pytest.mark.skipif(ROOT is None, reason="no Moris checkout")
def test_the_elements_are_those_of_the_user_guide():
    rows = {row[1]: row[2] for row in re.findall(r"^(\|) `(\w+)`.*?\| (.*) \|$",
                                                 (ROOT / "doc/user-guide/xml-input.md").read_text(), re.M)}
    for (module, _), (group, entry, _) in _LISTS.items():
        if module in rows:  # modules without lists of their own share a row
            assert f"`{group}`" in rows[module] and (entry is None or f"`{entry}`" in rows[module])


def test_optimization_of_dimensions_as_xml(schema, tmp_path):
    manifest = build_case("dimension_optimization", EXAMPLES / "beam_with_hole.json", tmp_path, xml=True)
    assert manifest["run"] == ["moris", manifest["source"]] and "library" not in manifest
    root = ElementTree.parse(tmp_path / manifest["source"]).getroot()
    problem = root.find("OPT/OPTIMIZATION_PROBLEMS/OptimizationProblem")
    assert problem.findtext("objective") == "IQIStrainEnergy / initial( IQIStrainEnergy )"
    assert problem.findtext("constraints") == "IQIVolume / initial( IQIVolume ) <= 1.0" and problem.find("library") is None
    assert root.findtext("OPT/ALGORITHMS/Algorithms/algorithm") == "mma"
    names = [element.text.split(", ")[-1] for element in root.iterfind("GEN/GEOMETRIES/Geometry/*") if element.text.count(",") == 3]
    assert set(names) == {variable["name"] for variable in manifest["design_variables"]}
    with pytest.raises(CaseError, match="needs no compiler"):
        compile_case(tmp_path, ["c++"])


def test_volume_limit_in_the_xml_formula(schema):
    case = create_case("dimension_optimization", EXAMPLES / "beam_with_hole.json", {"volume_limit": 1.5}, schema=schema)
    assert "<constraints>IQIVolume / 1.5 &lt;= 1.0</constraints>" in write_xml(case)


def test_xml_support_in_one_direction_uses_a_built_in_function(schema):
    design = example("cantilever")
    side = next(region for region in design["regions"] if region["kind"] == "fixed")
    side["value"] = [None, 0, 0]
    design["regions"] = [side]
    text = write_xml(create_case("linear_elasticity", design, schema=schema))
    assert "<value_function>Func_Diagonal</value_function>" in text
    assert "<function_parameters>0.0;1.0;1.0</function_parameters>" in text


def test_xml_is_refused_when_the_case_has_functions(tmp_path, capsys):
    with pytest.raises(CaseError, match="Field_Pads, Field_Material.*compute_objectives.*C\\+\\+"):
        build_case("compliance_minimization", EXAMPLES / "short_cantilever.json", tmp_path / "run", xml=True)
    assert not (tmp_path / "run").exists()
    assert main([str(EXAMPLES / "short_cantilever.json"), "--template", "compliance_minimization", "--out",
                 str(tmp_path / "run"), "--xml"]) == 1
    assert "cannot hold" in capsys.readouterr().err
