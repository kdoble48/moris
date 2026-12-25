import inspect
import itertools
import json
import math
import re
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pytest
from moris_cad.domain import Design, DesignError, Grid, GridTooLarge, check, count_cells, propose, solids, tools
from moris_cad.domain.__main__ import main
from moris_cad.domain.design import load_obj, save_obj
from moris_cad.domain.estimate import DEFAULT_MODEL, RUNS, calibrate, memory
from moris_cad.domain.features import measure
from moris_cad.domain.grid import Refined, node_signs
from moris_cad.domain.meshgen_xml import phases, validate_xml, write_xml
from moris_cad.domain.propose import clearance, flat_faces

REPO = Path(__file__).resolve().parents[4]
TILT = [1.0, 2.0, 3.0]


@pytest.fixture
def bracket(tmp_path):
    """The example from the design contract, with a 2 x 2 x 1 block as the body."""
    save_obj(tmp_path / "body.obj", solids.box((0, 0, 0), (2, 2, 1)))
    data = {
        "schema": "moris-cad/1",
        "name": "bracket",
        "units": "m",
        "dimension": 3,
        "parameters": {"hole_r": {"value": 0.2, "min": 0.1, "max": 0.3, "design_variable": True}},
        "solids": [
            {"id": "body", "kind": "mesh", "file": "body.obj", "material": "steel"},
            {"id": "hole", "kind": "cylinder", "params": {
                "center": [0, 0, 0], "axis": [0, 0, 1], "radius": {"$param": "hole_r"}, "height": 2.0}},
        ],
        "csg": {"op": "difference", "args": ["body", "hole"]},
        "regions": [{"id": "clamp", "kind": "fixed", "solid": "body"}],
        "domain": {"origin": [-1.5, -1.5, -1.5], "size": [3, 3, 3], "elements": [30, 30, 30],
                   "initial_refinement": 0, "interface_refinement": 1},
    }  # fmt: skip
    path = tmp_path / "design.json"
    path.write_text(json.dumps(data))
    return path


def one(kind, **params):
    return Design({"solids": [{"id": "s", "kind": kind, "params": params}]})


# -- an independent, slow way to count ----------------------------------------------------------------


def winding_inside(mesh, point):
    """Inside by solid angle, which shares no code or idea with the ray parity under test."""
    a, b, c = (mesh.triangles[:, k] - point for k in range(3))
    la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))
    top = np.einsum("ij,ij->i", a, np.cross(b, c))
    bottom = la * lb * lc + (a * b).sum(1) * lc + (b * c).sum(1) * la + (c * a).sum(1) * lb
    return abs(np.arctan2(top, bottom).sum() / (2.0 * np.pi)) > 0.5


def brute_force(grid, insides, refining):
    """Leaf cells and cut leaf cells, one cell at a time, with refinement as a set of cell keys."""
    memo = {}

    def cut(level, cell, name):
        found = set()
        for step in itertools.product(range(grid.order + 1), repeat=3):
            scale = 2.0**-level
            place = tuple(
                o + (c + s / grid.order) * h * scale
                for o, c, s, h in zip(grid.origin, cell, step, grid.base_cell)
            )
            key = (name, tuple(round(x, 9) for x in place))
            if key not in memo:
                memo[key] = bool(insides[name](np.array(place)))
            found.add(memo[key])
        return len(found) == 2

    level = grid.initial_refinement
    leaves = {(level, cell) for cell in itertools.product(*(range(n) for n in grid.shape(level)))}

    def around(level, cell, ring):
        for step in itertools.product(range(-ring, ring + 1), repeat=3):
            near = tuple(c + s for c, s in zip(cell, step))
            if all(0 <= c < n for c, n in zip(near, grid.shape(level))):
                yield near

    def refine(level, cell):
        """Split a cell, after splitting every coarser cell within ``order`` cells of it."""
        for near in around(level, cell, grid.order) if level > grid.initial_refinement else ():
            parent = tuple(c // 2 for c in near)
            if (level - 1, parent) in leaves:
                refine(level - 1, parent)
        if (level, cell) in leaves:
            leaves.remove((level, cell))
            for step in itertools.product((0, 1), repeat=3):
                leaves.add((level + 1, tuple(2 * c + s for c, s in zip(cell, step))))

    for fine in range(level, level + grid.interface_refinement):
        flagged = [c for lv, c in sorted(leaves) if lv == fine and any(cut(lv, c, n) for n in refining)]
        for cell in flagged:
            for near in around(fine, cell, max(grid.order - 1, 1)):
                refine(fine, near)
    return len(leaves), sum(any(cut(lv, c, name) for name in insides) for lv, c in leaves)


@pytest.mark.parametrize("order", [1, 2])
def test_cut_cells_match_brute_force_on_the_example(bracket, order):
    design = Design.load(bracket)
    grid = Grid((-1.23, -1.21, -0.77), (2.5, 2.5, 1.5), (10, 10, 6), order=order)
    counts = count_cells(grid, design.solids)
    insides = {n: (lambda p, s=s: winding_inside(s, p)) for n, s in design.solids.items()}
    assert (counts.cells, counts.cut_cells) == brute_force(grid, insides, ())
    assert counts.cut_cells < sum(counts.cut_cells_by_solid.values())  # some cells are cut by both


@pytest.mark.parametrize("order,levels,initial", [(1, 2, 0), (1, 1, 1), (2, 2, 0), (3, 1, 0)])
def test_refinement_matches_brute_force(order, levels, initial):
    sphere = solids.Sphere((0.1, 0.05, -0.02), 0.6)
    grid = Grid((-1.0, -1.1, -1.2), (2.4, 2.4, 2.4), (6, 6, 6), initial, levels, order)
    counts = count_cells(grid, {"s": sphere}, ["s"])
    inside = {"s": lambda p: np.linalg.norm(p - sphere.center) < sphere.radius}
    assert (counts.cells, counts.cut_cells) == brute_force(grid, inside, ["s"])
    # leaves fill the box exactly
    volume = sum(np.count_nonzero(m) * 8.0**-lv for lv, m in Refined(grid, {"s": sphere}, ["s"]).leaves.items())
    assert volume == 6**3


@pytest.mark.parametrize(
    "solid,volume",
    [
        (solids.box((0.1, 0.2, 0.3), (1.0, 0.8, 0.6)), 0.48),
        (solids.cylinder((0, 0, 0), TILT, 0.5, 1.2), math.pi * 0.25 * 1.2),
        (solids.cone((0, 0, 0), TILT, 0.6, 1.2), math.pi * 0.36 * 1.2 / 3),
        (solids.capsule((0, 0, 0), TILT, 0.4, 1.4), math.pi * 0.16 * 0.6 + 4 / 3 * math.pi * 0.064),
        (solids.capsule((0, 0, 0), TILT, 0.6, 1.2), 4 / 3 * math.pi * 0.216),
        (solids.torus((0, 0, 0), TILT, 0.6, 0.25), 2 * math.pi**2 * 0.6 * 0.0625),
        (solids.ellipsoid((0, 0, 0), (1.6, 1.2, 0.8)), 4 / 3 * math.pi * 0.8 * 0.6 * 0.4),
        (solids.Sphere((0, 0, 0), 0.7), 4 / 3 * math.pi * 0.343),
    ],
)
def test_solids_are_closed_and_have_the_right_volume(solid, volume):
    assert solid.open_edges() == 0
    nodes = [np.linspace(-1.013, 1.021, 91)] * 3
    step = nodes[0][1] - nodes[0][0]
    assert node_signs(solid, nodes).sum() * step**3 == pytest.approx(volume, rel=0.04)
    if isinstance(solid, solids.Mesh):
        exact = abs(np.einsum("ij,ij->i", solid.triangles[:, 0], np.cross(*solid.triangles[:, 1:].swapaxes(0, 1))).sum()) / 6
        assert exact == pytest.approx(volume, rel=0.005)


def test_rays_through_edges_and_vertices_are_counted_once():
    block = solids.box((0, 0, 0), (2, 2, 2))
    inner = node_signs(block, [np.linspace(-1.5, 1.5, 13) + 1e-3, *[np.linspace(-0.75, 0.75, 7)] * 2])
    assert np.array_equal(inner.sum(axis=0), np.full((7, 7), 8))  # face diagonals lie on these rays
    ball = solids.ellipsoid((0, 0, 0), (2, 2, 2))
    signs = node_signs(ball, [np.linspace(-1.5, 1.5, 31)] * 3)  # rays through poles and ring vertices
    points = np.stack(np.meshgrid(*[np.linspace(-1.5, 1.5, 31)] * 3, indexing="ij"), axis=-1)
    distance = np.linalg.norm(points, axis=-1)
    assert signs[distance < 0.99].all() and not signs[distance > 1.001].any()


def test_plane_is_inside_behind_its_normal():
    nodes = [np.linspace(-1, 1, 4)] * 3
    for axis in np.concatenate([np.eye(3), -np.eye(3), [TILT]]):
        points = np.stack(np.meshgrid(*nodes, indexing="ij"), axis=-1)
        assert np.array_equal(node_signs(solids.Plane((0, 0, 0), axis), nodes), points @ axis < 0)


# -- features --------------------------------------------------------------------------------------------


def test_features_of_the_example(bracket):
    found = measure(Design.load(bracket))
    assert found.min_wall == pytest.approx(0.8, rel=0.01)  # from the hole to the side
    assert found.min_gap == pytest.approx(0.4, rel=0.01)  # the hole diameter
    assert found.min_radius == pytest.approx(0.2, rel=1e-6)
    assert found.min_radius_solid == "hole"


def test_thin_wall_in_a_boolean_is_found():
    design = Design({
        "solids": [
            {"id": "outer", "kind": "box", "params": {"size": [2, 2, 2]}},
            {"id": "inner", "kind": "box", "params": {"center": [0, 0, 0.05], "size": [1.8, 1.8, 2.0]}},
        ],
        "csg": {"op": "difference", "args": ["outer", "inner"]},
    })  # fmt: skip
    found = measure(design)
    assert found.min_wall == pytest.approx(0.05)  # the floor
    assert found.min_wall_at[2] in (pytest.approx(-1.0), pytest.approx(-0.95))
    result = propose(design, memory_gb=1000)
    assert result["domain"]["bspline_order"] == 2
    assert result["cell_at_surface"] <= 0.025
    assert not result["warnings"]


def test_empty_and_unbounded_parts_are_refused():
    far = [{"id": k, "kind": "box", "params": {"center": [x, 0, 0], "size": [1, 1, 1]}} for k, x in (("a", 0), ("b", 5))]
    with pytest.raises(DesignError, match="empty"):
        measure(Design({"solids": far, "csg": {"op": "intersection", "args": ["a", "b"]}}))
    with pytest.raises(DesignError, match="not bounded"):
        measure(one("plane"))


# -- proposals and checks ----------------------------------------------------------------------------------


def test_proposal_for_the_example(bracket):
    design = Design.load(bracket)
    result = propose(design)
    assert result["warnings"] == []
    grid = Grid.from_domain(result["domain"])
    assert np.allclose(grid.base_cell, grid.base_cell[0])
    assert np.all(np.array(grid.origin) < [-1, -1, -0.5])
    assert np.all(np.add(grid.origin, grid.size) > [1, 1, 0.5])
    assert grid.interface_refinement == 0 and any("ignores it" in r for r in result["reasons"])
    for axis, faces in enumerate(flat_faces(design, design.bounds())):
        assert clearance(faces, grid.origin[axis], grid.cell()[axis]) > 0.1
    json.dumps(result)


def test_shift_is_explained_when_a_centred_grid_would_touch_a_face():
    # 13 cells of 0.1, centred, put planes exactly on the faces of the inner step
    solids_ = [{"id": k, "kind": "box", "params": {"size": [a, a, b]}} for k, a, b in (("a", 1, 1), ("b", 0.7, 1.2))]
    result = propose(Design({"solids": solids_}), cell=0.1)
    grid = Grid.from_domain(result["domain"])
    assert clearance([-0.35, 0.35], -0.65, 0.1) == pytest.approx(0, abs=1e-9)
    assert clearance([-0.5, -0.35, 0.35, 0.5], grid.origin[0], grid.cell()[0]) > 0.1
    assert any("Grid moved" in reason and "in x" in reason for reason in result["reasons"])


def test_refinement_is_used_only_when_every_solid_supports_it():
    ball = one("sphere", radius=1.0)
    fine, uniform = propose(ball, cell=0.03, memory_gb=100), propose(ball, cell=0.03, memory_gb=100, max_refinement=0)
    assert fine["domain"]["interface_refinement"] >= 1
    assert fine["estimate"]["memory_gb"] < uniform["estimate"]["memory_gb"]
    egg = one("ellipsoid", size=[2, 2, 2])
    assert propose(egg, cell=0.03, memory_gb=100)["domain"]["interface_refinement"] == 0
    assert propose(egg, cell=0.03, memory_gb=100, meshes_refine=True)["domain"]["interface_refinement"] >= 1


def test_oversized_request_is_refused_with_a_grid_that_fits(bracket):
    design = Design.load(bracket)
    with pytest.raises(GridTooLarge, match="over the limit of 4 GB.*would fit") as caught:
        propose(design, memory_gb=4, cell=0.005)
    suggestion = caught.value.suggestion
    assert suggestion["estimate"]["memory_gb"] <= 4
    assert "measured" in suggestion["estimate"]["quality"]
    assert propose(design, memory_gb=4, cell=suggestion["cell_at_surface"])["status"] == "ok"
    with pytest.raises(GridTooLarge) as caught:
        propose(design, memory_gb=0.01)
    assert caught.value.suggestion is None


def test_check_finds_the_problems_of_the_contract_example(bracket):
    result = check(Design.load(bracket))
    text = " ".join(result["warnings"])
    assert result["status"] == "warnings"
    assert "x = -1, 1 lie on grid planes" in text
    assert "no effect around body, hole" in text


def test_check_reports_lost_geometry_and_parts_outside_the_grid():
    plate = one("box", size=[1.0, 1.0, 0.02])
    grid = Grid((-0.73, -0.73, -0.45), (1.5, 1.5, 0.9), (15, 15, 9))
    result = check(plate, grid)
    assert result["counts"]["cut_cells"] == 0  # the plate slips between the nodes
    assert "cannot see" in " ".join(result["warnings"])
    assert "Only 0.2 cells" in " ".join(result["warnings"])
    assert "No cell is cut" in " ".join(result["warnings"])
    outside = check(plate, Grid((-0.4, -0.73, -0.45), (1.5, 1.5, 0.9), (15, 15, 9)))
    assert "leaves the grid" in " ".join(outside["warnings"])


def test_check_reports_what_moris_cannot_run():
    parts = [
        {"id": "s", "kind": "sphere", "params": {"radius": 0.6}},
        {"id": "c", "kind": "cylinder", "params": {"axis": TILT, "radius": 0.25, "height": 2.0}},
    ]
    design = Design({"solids": parts, "csg": {"op": "difference", "args": ["s", "c"]}})
    mixed = check(design, Grid((-1.21, -1.22, -1.23), (2.4,) * 3, (14,) * 3, 0, 1))
    assert "different refinement levels" in " ".join(mixed["warnings"])  # this run aborted
    slow = check(one("torus", major_radius=0.6, minor_radius=0.25), Grid((-1.03,) * 3, (2.1,) * 3, (70,) * 3))
    assert slow["estimate"]["distance_minutes"] == pytest.approx(6.3, abs=0.1)
    assert "every facet" in " ".join(slow["warnings"])


def test_check_refuses_a_huge_grid_without_counting_it(bracket):
    result = check(Design.load(bracket), Grid((-1.5,) * 3, (3,) * 3, (5000,) * 3))
    assert result["status"] == "refused" and result["counts"] is None
    assert result["suggestion"]["estimate"]["memory_gb"] <= 8


# -- memory ----------------------------------------------------------------------------------------------------


def test_estimate_matches_the_measured_runs_and_the_documented_dragon():
    for run in json.loads(RUNS.read_text()):
        estimate = memory(run["cells"], run["cut_cells"], run["order"])
        assert estimate["memory_gb_low"] <= run["peak_gb"] <= estimate["memory_gb_high"], run["name"]
    dragon = load_obj(REPO / "share/doc/mesh_generation/examples/Dragon.obj")
    counts = count_cells(Grid((70, 70, -3), (80, 80, 70), (80, 80, 70)), {"dragon": dragon})
    assert counts.cells == 448000
    assert memory(counts.cells, counts.cut_cells)["memory_gb"] == pytest.approx(10, rel=0.1)


def test_calibration_recovers_known_costs():
    runs = [
        {"cells": n, "cut_cells": c, "order": 2, "peak_gb": (DEFAULT_MODEL["fixed"] + 4e4 * n + 9e4 * c) / 1e9}
        for n, c in ((1000, 500), (50000, 4000), (90000, 20000))
    ]
    model = calibrate(runs)
    assert model["per_cell"] == pytest.approx([16e3, 4e4, 250e3])
    assert model["per_cut_cell"] == pytest.approx([90e3, 9e4, 400e3])
    assert memory(1, 1, model=model)["quality"] == "custom model"
    for bad in (runs[:1], [runs[0]] * 3):
        with pytest.raises(ValueError, match="different shares"):
            calibrate(bad)


@pytest.mark.parametrize(
    "order,levels,elements,cells,cut", [(1, 1, 12, 5585, 670), (1, 2, 12, 19935, 2684), (2, 2, 10, 15420, 1894), (3, 2, 9, 20735, 1532)]
)
def test_refined_counts_match_real_moris_meshes(order, levels, elements, cells, cut):
    """Reference counts were read from foreground_mesh.exo, written by Moris 1cc76be."""
    grid = Grid((-1.0, -1.1, -1.2), (2.4, 2.4, 2.4), (elements,) * 3, 0, levels, order)
    counts = count_cells(grid, {"s": solids.Sphere((0.1, 0.05, -0.02), 0.6)}, ["s"])
    assert (counts.cells, counts.cut_cells) == (cells, cut)


# -- XML -----------------------------------------------------------------------------------------------------------


def test_xml_has_every_tag_the_parser_requires(bracket, tmp_path):
    design = Design.load(bracket)
    grid = Grid.from_domain(propose(design)["domain"])
    files = write_xml(design, grid, tmp_path / "out/bracket.xml")
    assert len(files) == 3
    root = ElementTree.parse(files[0]).getroot()
    assert root.tag == "MeshGenerationParameterList"
    for path in (
        "Geometries/Geometry/FileName", "Geometries/Geometry/ObjectOrigin", "Geometries/Geometry/SdfShift",
        "Geometries/PhaseMap", "BackgroundMeshes/BaseGrid/Size", "BackgroundMeshes/BaseGrid/Dimensions",
        "BackgroundMeshes/BaseGrid/Origin", "BackgroundMeshes/MeshGrids/MeshGrid[@ind='0']/InitialRefinements",
        "BackgroundMeshes/MeshGrids/MeshGrid[@ind='0']/InterfaceRefinements",
        "BackgroundMeshes/BsplineMeshes/BsplineMesh[@ind='0']/MeshGridIndex",
        "BackgroundMeshes/BsplineMeshes/BsplineMesh[@ind='0']/PolynomialOrder",
        "ForegroundMesh/DecompositionGrid", "ForegroundMesh/FgPolynomialOrder",
    ):  # fmt: skip
        assert root.findtext(path), path
    # and nothing the parser does not know: every tag must occur in its source
    source = (REPO / "projects/MRS/IOS/src/cl_Library_IO_Meshgen.cpp").read_text()
    known = set(re.findall(r"\w+", " ".join(re.findall(r'"([\w.]+)"', source))))
    assert {element.tag for element in root.iter()} <= known


def test_xml_of_native_shapes_and_the_written_mesh(tmp_path):
    design = Design({
        "solids": [
            {"id": "ball", "kind": "sphere", "params": {"radius": 1.0}},
            {"id": "cut", "kind": "plane", "params": {"center": [0, 0, 0.3], "axis": [0, 0, 1]}},
            {"id": "a/b", "kind": "torus", "params": {"axis": TILT, "major_radius": 0.5, "minor_radius": 0.1}},
        ],
        "csg": {"op": "difference", "args": [{"op": "intersection", "args": ["ball", "cut"]}, "a/b"]},
    })  # fmt: skip
    grid = Grid((-1.1,) * 3, (2.2,) * 3, (9,) * 3)
    xml, mesh = write_xml(design, grid, tmp_path / "part.xml")
    shapes = ElementTree.parse(xml).getroot().findall("Geometries/Geometry")
    assert [s.get("geom") for s in shapes] == ["sphere", "plane", None]
    assert mesh.name == "part_2_a_b.obj"
    lines = mesh.read_text().splitlines()
    assert all(re.fullmatch(r"v( -?[\d.e+-]+){3}|f( \d+){3}", line) for line in lines)
    assert np.array_equal(load_obj(mesh).vertices, design.solids["a/b"].vertices)


def test_phase_map_uses_the_moris_bit_order(bracket):
    # body is geometry 0, the high bit; only inside body (0) and outside hole (1) is material: index 01
    assert phases(Design.load(bracket)) == ([1, 0, 1, 1], ["steel", "void"])


def test_phases_are_materials_in_order_of_first_use_with_void_last():
    ball = {"kind": "sphere", "params": {"radius": 1.0}}
    alone = Design({"solids": [ball | {"id": "a"}]})
    assert phases(alone) == ([0, 1], ["solid", "void"])  # the Moris default table
    solids_ = [ball | {"id": k, "material": m} for k, m in (("a", "steel"), ("b", "alu"), ("c", "wax"))]
    tree = {"op": "difference", "args": [{"op": "union", "args": ["b", "a"]}, "c"]}
    table, names = phases(Design({"solids": solids_, "csg": tree}))
    assert names == ["alu", "steel", "void"]  # wax is only cut away
    assert table == [2, 0, 2, 1, 2, 0, 2, 2]  # b wins where a and b overlap


def test_validator_accepts_the_shipped_3d_examples_and_names_faults(bracket, tmp_path):
    assert validate_xml(REPO / "share/doc/mesh_generation/examples/Dragon_Example.xml") == []
    assert validate_xml(REPO / "projects/EXA/mesh_generation/obj_sphere/OBJ_Sphere.xml") == []
    xml = write_xml(Design.load(bracket), Grid((-1.1,) * 3, (2.2,) * 3, (9,) * 3), tmp_path / "x.xml")[0]
    good = xml.read_text()
    for old, new, message in (
        ("<Size>9,9,9</Size>", "", "Size"),
        ('<MeshGrid ind="0">', "<MeshGrid>", "MeshGrids"),
        ("<PolynomialOrder>1", "<PolynomialOrder>4", "PolynomialOrder"),
        ("x_0_body.obj", "gone.obj", "gone.obj"),
        ("0,1;1,0", "9,1;1,0", "PhaseMap"),
        ("ForegroundMesh>", "Other>", "ForegroundMesh"),
    ):
        assert old in good
        xml.write_text(good.replace(old, new))
        assert message in " ".join(validate_xml(xml))


# -- design files, tools, command line ----------------------------------------------------------------------------------


def test_design_errors_say_what_is_wrong(tmp_path):
    for data, message in (
        ({}, "no solids"),
        ({"dimension": 2, "solids": [{}]}, "3D"),
        ({"solids": [{"id": "a", "kind": "blob"}]}, "blob"),
        ({"solids": [{"id": "a", "kind": "sphere"}]}, "needs radius"),
        ({"solids": [{"id": "a", "kind": "sphere", "params": {"radius": {"$param": "r"}}}]}, "'r' is not defined"),
        ({"solids": [{"id": "a", "kind": "capsule", "params": {"radius": 1, "height": 1}}]}, "twice"),
        ({"solids": [{"id": "a", "kind": "sphere", "params": {"radius": 1}}], "csg": "b"}, "unknown solid 'b'"),
    ):
        with pytest.raises(DesignError, match=message):
            Design(data)
    (tmp_path / "open.obj").write_text("v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1/1/1 2/2/2 3/3/3\nf 1 2 4\n")
    design = Design({"solids": [{"id": "a", "kind": "mesh", "file": "open.obj"}]}, tmp_path)
    assert "4 open edges" in design.warnings[0]


def test_tools_follow_the_plug_in_contract(bracket, tmp_path):
    for function in tools.TOOLS.values():
        signature = inspect.signature(function)
        assert function.__doc__ and signature.return_annotation == "dict"
        assert all(p.annotation is not p.empty for p in signature.parameters.values())
    before = json.loads(bracket.read_text())
    refused = tools.propose_grid(str(bracket), cell=0.001, save=True)
    assert refused["status"] == "refused" and refused["suggestion"]
    assert json.loads(bracket.read_text()) == before
    saved = tools.propose_grid(str(bracket), save=True)
    after = json.loads(bracket.read_text())
    assert after.pop("domain") == saved["domain"]
    before.pop("domain")
    assert after == before  # unknown keys survive
    assert tools.check_grid(str(bracket))["status"] == "ok"
    result = tools.write_meshgen_xml(str(bracket), str(tmp_path / "run/b.xml"))
    assert all(Path(file).is_file() for file in result["files"])
    json.dumps(result)


def test_oversized_xml_is_not_written(bracket, tmp_path, capsys):
    target = tmp_path / "big.xml"
    assert main(["xml", str(bracket), str(target), "--memory-gb", "0.5"]) == 1
    assert json.loads(capsys.readouterr().out)["status"] == "refused"
    assert not target.exists()
    assert main(["check", str(tmp_path / "missing.json")]) == 2
    assert "missing.json" in capsys.readouterr().err
