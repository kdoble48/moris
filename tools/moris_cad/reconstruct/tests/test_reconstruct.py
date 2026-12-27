"""Tests that need no Blender. The exact shapes are known, so results are compared with them."""

import json
import zipfile
from pathlib import Path

import numpy as np
import pytest
from moris_cad.reconstruct import inspect_part
from moris_cad.reconstruct.__main__ import main
from moris_cad.reconstruct.exodus import ReconstructError, read_exodus, read_field, write_exodus
from moris_cad.reconstruct.export import read_obj
from moris_cad.reconstruct.pipeline import Options, reconstruct
from moris_cad.reconstruct.surface import Surface, _close_tiny_loops, edge_report, extract, face_components
from moris_cad.reconstruct.tests import shapes_for_tests as shapes
from moris_cad.reconstruct.tools import TOOLS

REPOSITORY = Path(__file__).resolve().parents[4]


def solid_and_void(path, points, conn, mask):
    return write_exodus(path, points, [("solid", "HEX8", conn[mask]), ("void", "HEX8", conn[~mask])])


def boundary(path, blocks=None, keep=None):
    mesh = read_exodus(path)
    return extract(mesh, mesh.select_blocks(blocks), keep)


def cylinders(report):
    return [s for s in report["shapes"] if s["kind"] == "cylinder"]


# ---------------------------------------------------------------- the two target shapes


@pytest.fixture(scope="module")
def sphere(tmp_path_factory):
    folder = tmp_path_factory.mktemp("sphere")
    file = solid_and_void(folder / "sphere.e", *shapes.stepped_sphere())
    return reconstruct(file, folder / "out", options=Options(blocks=["solid"], units="m"))


@pytest.fixture(scope="module")
def bracket(tmp_path_factory):
    folder = tmp_path_factory.mktemp("bracket")
    file = solid_and_void(folder / "bracket.e", *shapes.stepped_bracket())
    return reconstruct(file, folder / "out", options=Options(blocks=["solid"], units="m"))


@pytest.mark.parametrize("name", ["sphere", "bracket"])
def test_noisy_stepped_shape_is_watertight_and_within_limits(name, request):
    report = request.getfixturevalue(name)
    assert report["ok"], report["checks"]
    assert abs(report["volume"]["change"]) <= report["volume"]["limit"] == 0.02
    assert 0 < report["deviation"]["max"] <= report["deviation"]["limit"]
    assert report["deviation"]["limit"] == pytest.approx(1.5 * report["element_size"])
    assert report["triangles"]["after"] < report["triangles"]["before"]
    # Read the file back instead of trusting the report.
    part = Surface(*read_obj(report["files"]["obj"]))
    assert edge_report(part.faces) == {"open_edges": 0, "non_manifold_edges": 0}
    assert part.volume() == pytest.approx(report["volume"]["after"], rel=1e-12)
    assert report["topology"]["self_intersecting_edges"] == 0


def test_sphere_gets_closer_to_the_true_sphere_and_no_false_shapes(sphere):
    part = Surface(*read_obj(sphere["files"]["obj"]))
    error = np.abs(np.linalg.norm(inspect_part.sample(part, 5000)[0], axis=1) - 1)
    assert np.sqrt(np.mean(error**2)) < 0.15 * sphere["element_size"]
    assert part.volume() == pytest.approx(4 / 3 * np.pi, rel=0.01)
    assert sphere["shapes"] == []


def test_bracket_comes_back_as_eight_planes_and_one_hole(bracket):
    size = bracket["element_size"]
    assert sum(s["kind"] == "plane" for s in bracket["shapes"]) == 8
    (hole,) = cylinders(bracket)
    assert hole["hollow"]
    assert hole["radius"] == pytest.approx(0.25, abs=0.2 * size)
    assert np.abs(hole["axis"]) == pytest.approx([0, 0, 1], abs=0.02)
    assert hole["point"][:2] == pytest.approx([1.3, 0.5], abs=0.2 * size)
    # Whole cubes and noise shift the volume, so this is looser than the change limit.
    assert bracket["volume"]["after"] == pytest.approx(shapes.BRACKET_VOLUME, rel=0.025)


# ---------------------------------------------------------------- Moris-like meshes


def test_cut_mesh_with_mismatched_faces_becomes_sharp_cad(tmp_path):
    points, whole, tets = shapes.cut_mesh(shapes.bracket_distance, (26, 16, 22), 0.1, (-0.27,) * 3)
    file = write_exodus(tmp_path / "cut.e", points, [("n_p1", "HEX8", whole), ("c_p1", "TET4", tets)])
    report = reconstruct(file, tmp_path, options=Options(blocks=["*_p1"], units="m"))
    assert report["ok"], report["checks"]
    assert report["triangles"]["after"] < 0.05 * report["triangles"]["before"]
    (hole,) = cylinders(report)
    assert hole["radius"] == pytest.approx(0.25, abs=0.002)
    part = Surface(*read_obj(report["files"]["obj"]))
    centre = part.corners.mean(axis=1)
    assert np.abs(shapes.bracket_distance(centre)).max() < 0.05 * report["element_size"]
    assert part.volume() == pytest.approx(shapes.BRACKET_VOLUME, rel=0.005)


def test_boundary_volume_equals_the_volume_of_the_elements(tmp_path):
    points, whole, tets = shapes.cut_mesh(shapes.sphere_distance, (13,) * 3, 0.2, (-1.3,) * 3)
    file = write_exodus(tmp_path / "cut.e", points, [("n", "HEX8", whole), ("c", "TET4", tets)])
    a, b, c, d = np.moveaxis(points[tets], 1, 0)
    elements = len(whole) * 0.2**3 + np.abs(np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a)).sum() / 6
    surface = boundary(file, ["*"])
    assert surface.volume() == pytest.approx(elements, rel=1e-10)
    assert len(np.unique(face_components(surface.faces))) == 1


@pytest.mark.parametrize("fine_layers", [2, 1])
def test_refinement_levels_are_joined(tmp_path, fine_layers):
    """A coarse cube beside finer ones; with one fine layer, half of its face stays exposed."""
    coarse, one, _ = shapes.grid((1, 1, 1), 1.0, (0, 0, 0))
    fine, eight, centres = shapes.grid((2, 2, 2), 0.5, (1, 0, 0))
    eight = eight[centres[:, 2] < 0.5 * fine_layers]
    points = np.concatenate([coarse, fine])
    file = write_exodus(tmp_path / "levels.e", points, [("a", "HEX8", one), ("b", "HEX8", eight + 8)])
    surface = boundary(file, ["*"])
    assert surface.volume() == pytest.approx(1 + 0.5 * fine_layers, rel=1e-12)
    assert edge_report(surface.faces) == {"open_edges": 0, "non_manifold_edges": 0}
    assert surface.areas().sum() == pytest.approx({2: 10.0, 1: 9.0}[fine_layers], rel=1e-9)


def test_cubes_touching_at_an_edge_come_apart(tmp_path):
    points, conn, _ = shapes.grid((2, 2, 1), 1.0, (0, 0, 0))
    file = solid_and_void(tmp_path / "touch.e", points, conn, np.array([True, False, False, True]))
    surface = boundary(file, ["solid"])
    assert edge_report(surface.faces) == {"open_edges": 0, "non_manifold_edges": 0}
    assert [p["volume"] for p in inspect_part.pieces(surface)] == pytest.approx([1, 1])


def test_mirrored_elements_still_give_positive_volume(tmp_path):
    points, conn, _ = shapes.grid((2, 1, 1), 1.0, (0, 0, 0))
    conn[0] = conn[0][[3, 2, 1, 0, 7, 6, 5, 4]]
    file = write_exodus(tmp_path / "mirror.e", points, [("solid", "HEX8", conn)])
    assert boundary(file).volume() == pytest.approx(2)


@pytest.mark.parametrize("outer", [False, True])
def test_elements_flattened_by_welding_leave_no_open_edges(tmp_path, outer):
    """Moris writes tetrahedra so thin that their corners are welded, inside the part or on its surface."""
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 1, 1e-13], [0, 0, 1], [0, 0, -1]], dtype=float)
    tets = [[0, 1, 3, 4], [0, 1, 2, 3], [0, 2, 1, 5]]
    file = write_exodus(tmp_path / "thin.e", points, [("solid", "TET4", np.array(tets[: 2 if outer else 3]))])
    surface = boundary(file)
    assert edge_report(surface.faces) == {"open_edges": 0, "non_manifold_edges": 0}
    assert surface.volume() == pytest.approx(1 / 6 if outer else 1 / 3)


# ---------------------------------------------------------------- held faces


@pytest.mark.parametrize("width, open_edges", [(0.01, 0), (0.2, 3)])
def test_only_tiny_holes_are_closed(width, open_edges):
    # A tetrahedron with a triangular hole in one side.
    outer = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    inner = outer[:3].mean(axis=0) + width * (outer[:3] - outer[:3].mean(axis=0))
    points = np.concatenate([outer, inner])
    faces = np.array([[0, 1, 3], [1, 2, 3], [2, 0, 3], [1, 0, 4], [1, 4, 5], [2, 1, 5], [2, 5, 6], [0, 2, 6], [0, 6, 4]])
    closed, origin = _close_tiny_loops(points, faces, np.arange(len(faces)), 0.05)
    assert edge_report(closed) == {"open_edges": open_edges, "non_manifold_edges": 0}
    assert np.array_equal(origin, np.arange(9) if open_edges else [0, 1, 2, 3, 5, 7])


def bracket_design(folder):
    (folder / "body.obj").write_text("v 0 0 1.6\nv 0.4 0 1.6\nv 0.4 1 1.6\nv 0 1 1.6\nf 1 2 3\nf 1 3 4\n")
    design = {
        "schema": "moris-cad/1",
        "name": "bracket",
        "units": "mm",
        "dimension": 3,
        "note": "kept",
        "parameters": {"x": {"value": 0.0}},
        "solids": [{"id": "body", "kind": "mesh", "file": "body.obj", "material": "steel"}],
        "csg": "body",
        "regions": [
            {
                "id": "clamp",
                "kind": "fixed",
                "solid": "body",
                "selector": {"type": "plane", "point": [{"$param": "x"}, 0, 0], "normal": [-1, 0, 0], "tol": 1e-4},
            },
            {
                "id": "push",
                "kind": "traction",
                "solid": "body",
                "value": [0, 0, -1000.0],
                "selector": {"type": "face_ids", "ids": [0, 1]},
            },
            {
                "id": "lost",
                "kind": "fixed",
                "solid": "body",
                "selector": {"type": "plane", "point": [9, 0, 0], "normal": [1, 0, 0]},
            },
        ],
    }
    path = folder / "design.json"
    path.write_text(json.dumps(design))
    return path


def test_marked_faces_stay_flat_in_place_and_marked(tmp_path):
    file = solid_and_void(tmp_path / "b.e", *shapes.stepped_bracket(size=0.1))
    report = reconstruct(file, tmp_path / "out", bracket_design(tmp_path), Options(blocks=["solid"]))
    assert report["checks"]["held_faces"] and report["checks"]["watertight"]
    assert any("'lost'" in w for w in report["warnings"])

    folder = tmp_path / "out"
    design = json.loads(Path(report["files"]["design"]).read_text())
    assert design["note"] == "kept" and design["units"] == "mm"
    part = Surface(*read_obj(folder / design["solids"][0]["file"]))
    clamp, push = design["regions"]
    for region, axis, level, area in ((clamp, 0, 0.0, 1.6), (push, 2, 1.6, 0.4)):
        corners = part.corners[region["selector"]["ids"]]
        assert np.abs(corners[..., axis] - level).max() < 1e-9
        assert part.areas()[region["selector"]["ids"]].sum() == pytest.approx(area, rel=0.15)
    assert push["value"] == [0, 0, -1000.0]


def test_load_patch_inside_a_flat_domain_face_keeps_its_size(tmp_path):
    """Material that ends at the optimization domain stays flat there, and the load does not spread over it."""
    points, whole, tets = shapes.cut_mesh(
        lambda p: 0.27 - np.linalg.norm(p[:, [0, 2]] - [1.02, 0.52], axis=1), (20, 10, 10), 0.1, (0, 0, 0)
    )
    file = write_exodus(tmp_path / "block.e", points, [("n", "HEX8", whole), ("c", "TET4", tets)])
    selector = {"type": "box", "min": [2.0, 0.3, 0.0], "max": [2.0, 0.7, 1.0]}
    design = {
        "units": "m",
        "regions": [{"id": "load", "kind": "traction", "solid": "block", "selector": selector}],
        "domain": {"origin": [0, 0, 0], "size": [2, 1, 1]},
    }
    path = tmp_path / "design.json"
    path.write_text(json.dumps(design))
    report = reconstruct(file, tmp_path / "out", path, Options(blocks=["*"]))
    held = {h["id"]: h for h in report["held"]}
    assert report["ok"] and report["topology"]["self_intersecting_edges"] == 0
    assert held["load"]["area"] == pytest.approx(0.4, rel=1e-9)
    assert held["domain_x_max"]["area"] == pytest.approx(0.6, rel=1e-9)
    assert len(held) == 7 and all(h["max_offset"] < 1e-9 for h in held.values())
    assert report["volume"]["after"] == pytest.approx(2 - np.pi * 0.27**2, rel=0.005)


def test_side_set_is_held(tmp_path):
    points, conn, _ = shapes.grid((4, 4, 4), 0.25, (0, 0, 0))
    top = np.column_stack([np.arange(48, 64), np.full(16, 5)])
    file = write_exodus(tmp_path / "cube.e", points, [("solid", "HEX8", conn)], {"load": top})
    options = Options(units="m", hold_side_sets=["load", "missing"], fit_shapes=False, max_volume_change=1)
    report = reconstruct(file, tmp_path, options=options)
    (held,) = report["held"]
    assert held["shape"]["kind"] == "plane" and held["max_offset"] < 1e-9
    assert any("'missing'" in w for w in report["warnings"])


# ---------------------------------------------------------------- checks


def box(low, high):
    points, conn, _ = shapes.grid((1, 1, 1), 1.0, (0, 0, 0))
    quads = conn[0][np.array(shapes.FACES)]
    faces = np.concatenate([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    return Surface(np.array(low) + points * (np.array(high) - np.array(low)), faces, 1.0)


def joined(*parts):
    offsets = np.cumsum([0, *(len(p.vertices) for p in parts)])
    return Surface(
        np.concatenate([p.vertices for p in parts]), np.concatenate([p.faces + o for p, o in zip(parts, offsets)]), 1.0
    )


def test_thin_wall_is_measured_and_located():
    part = joined(box([0, 0, 0], [5, 5, 5]), box([10, 0, 0], [10.2, 5, 5]))
    result = inspect_part.wall_thickness(part, 5000)
    assert result["min"] == pytest.approx(0.2, rel=1e-3)
    assert 10 <= result["at"][0] <= 10.2


def test_overhang_ignores_the_build_plate():
    table = joined(box([0, 0, 0], [1, 1, 1]), box([-1, 0, 1.5], [2, 1, 2]))
    result = inspect_part.overhangs(table, np.array([0, 0, 1]))
    assert result["area"] == pytest.approx(3) and result["plate_contact_area"] == pytest.approx(1)


def test_crossing_parts_are_noticed():
    apart = joined(box([0, 0, 0], [1, 1, 1]), box([2, 0, 0], [3, 1, 1]))
    crossed = joined(box([0, 0, 0], [1, 1, 1]), box([0.5, 0.3, 0.2], [1.5, 0.8, 0.7]))
    assert inspect_part.self_intersections(apart) == 0
    assert inspect_part.self_intersections(crossed) > 0


def test_deviation_of_a_shifted_box():
    result = inspect_part.deviation(box([0, 0, 0], [1, 1, 1]), box([0, 0, 0], [1, 1, 1.1]), 2000)
    assert result["max"] == pytest.approx(0.1, rel=1e-6)


def test_specks_are_removed_and_larger_pieces_reported(tmp_path):
    points, conn, centre = shapes.grid((12, 6, 6), 1.0, (0, 0, 0))
    x, y, z = centre.T
    mask = (x < 6) | ((x > 8) & (x < 11)) & (y < 4) & (z < 4) | (x > 11) & (y > 5) & (z > 5)
    file = solid_and_void(tmp_path / "p.e", points, conn, mask)
    options = Options(blocks=["solid"], units="mm", max_volume_change=1, fit_shapes=False)
    report = reconstruct(file, tmp_path, options=options)
    assert report["removed"]["specks"] == {"count": 1, "volume": pytest.approx(1)}
    assert len(report["pieces"]) == 2
    assert any("2 separate pieces" in w for w in report["warnings"])


# ---------------------------------------------------------------- files


def test_stl_and_3mf_are_in_millimetres(sphere):
    raw = Path(sphere["files"]["stl"]).read_bytes()
    count = int(np.frombuffer(raw, "<u4", 1, 80)[0])
    assert count == sphere["triangles"]["after"] and len(raw) == 84 + 50 * count
    record = np.frombuffer(raw, [("n", "<f4", 3), ("c", "<f4", (3, 3)), ("e", "<u2")], count, 84)
    assert np.ptp(record["c"][..., 0]) == pytest.approx(2000, rel=0.05)
    with zipfile.ZipFile(sphere["files"]["3mf"]) as archive:
        text = archive.read("3D/3dmodel.model").decode()
    assert 'unit="millimeter"' in text and text.count("<triangle ") == count


def test_obj_uses_only_what_the_moris_loader_reads(sphere):
    for line in Path(sphere["files"]["obj"]).read_text().splitlines():
        words = line.split(" ")
        assert len(words) == 4 and words[0] in "vf" and "/" not in line


# ---------------------------------------------------------------- input files


def test_repository_file_with_several_blocks():
    file = REPOSITORY / "projects/XTK/test/test_exodus_files/sandwich.e"
    with pytest.raises(ReconstructError, match="meat, bottom_bread, top_bread"):
        boundary(file)
    whole, meat = boundary(file, ["*"]), boundary(file, ["meat"])
    assert 0 < meat.volume() < whole.volume()
    assert set(whole.side_sets) >= {"pos_y_side", "pos_z_side"}


def test_field_threshold_selects_elements(tmp_path):
    points, conn, _ = shapes.grid((4, 1, 1), 1.0, (0, 0, 0))
    file = write_exodus(tmp_path / "f.e", points, [("all", "HEX8", conn)], None, {"density": [1, 0.8, 0.2, 0]})
    mesh = read_exodus(file)
    assert boundary(file, None, read_field(file, mesh, "density") >= 0.5).volume() == pytest.approx(2)
    with pytest.raises(ReconstructError, match="fields: density"):
        read_field(file, mesh, "stress")


@pytest.mark.parametrize(
    "name, message",
    [
        ("projects/EXA/structure/thermo_elastic/MOPAR/mat1.e", "no hexahedra"),
        ("missing.e", "file not found"),
        ("README.md", "not a readable Exodus file"),
    ],
)
def test_unusable_files_are_refused(name, message):
    with pytest.raises(ReconstructError, match=message):
        boundary(REPOSITORY / name)


def test_command_line_and_tools(tmp_path, capsys):
    points, conn, _ = shapes.grid((6, 6, 6), 1.0, (0, 0, 0))
    file = str(write_exodus(tmp_path / "cube.e", points, [("solid", "HEX8", conn)]))
    assert main([file, str(tmp_path / "out"), "--units", "mm"]) == 0
    assert json.loads(capsys.readouterr().out)["ok"]
    assert main([file, str(tmp_path / "out"), "--blocks", "steel"]) == 2
    assert "no block matches 'steel'" in capsys.readouterr().err
    assert TOOLS["list_result_blocks"](file)["blocks"] == [{"name": "solid", "type": "HEX8", "elements": 216}]
    json.dumps(TOOLS["reconstruct_part"](file, str(tmp_path / "out"), units="mm"))


def test_real_moris_mesh_of_a_box():
    """Written by ``moris --meshgen`` (main, 1cc76be) for a box turned by 17 degrees."""
    file = Path(__file__).parent / "data" / "moris_box.exo"
    mesh = read_exodus(file)
    blocks = mesh.select_blocks(["HMR_dummy_*_p0"])
    assert [b.name for b in blocks] == ["HMR_dummy_c_p0", "HMR_dummy_n_p0"]
    surface = extract(mesh, blocks)
    volume = 0.0
    for block in blocks:
        p = mesh.points[block.corners]
        if block.shape == "tet":
            volume += np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6
        else:
            volume += np.prod(np.ptp(p, axis=1), axis=1).sum()
    assert surface.volume() == pytest.approx(volume, rel=1e-9)
    assert edge_report(surface.faces) == {"open_edges": 0, "non_manifold_edges": 0}
    assert "iside_b0_0_b1_1" in surface.side_sets


def test_restored_sharp_edges_are_explained(tmp_path):
    points, whole, tets = shapes.cut_mesh(shapes.bracket_distance, (26, 16, 22), 0.1, (-0.27,) * 3)
    file = write_exodus(tmp_path / "cut.e", points, [("n", "HEX8", whole), ("c", "TET4", tets)])
    report = reconstruct(file, tmp_path, options=Options(blocks=["*"], units="m", max_volume_change=0.001))
    assert not report["checks"]["volume_change"]
    assert any("cuts sharp edges off" in w for w in report["warnings"])


# ---------------------------------------------------------------- 2D results


def test_real_optimized_2d_shape_becomes_a_plate(tmp_path):
    """The last step of a cantilever that Moris (develop, 2564292) optimized for stiffness."""
    data = Path(__file__).parent / "data"
    file = data / "moris_cantilever_2d.exo"
    with pytest.raises(ReconstructError, match="give a thickness"):
        reconstruct(file, tmp_path)
    options = Options(blocks=["HMR_dummy_*_p1"], thickness=0.2)
    report = reconstruct(file, tmp_path, data / "moris_cantilever_2d.design.json", options)
    assert report["ok"], report["checks"]
    assert report["volume"]["after"] == pytest.approx(0.9997 * 0.2, rel=0.01)
    assert report["topology"]["self_intersecting_edges"] == 0 and len(report["pieces"]) == 1
    part = Surface(*read_obj(report["files"]["obj"]))
    assert set(np.unique(part.vertices[:, 2])) == {0.0, 0.2}
    design = json.loads(Path(report["files"]["design"]).read_text())
    assert design["dimension"] == 3 and "domain" not in design
    wall, load = (part.corners[r["selector"]["ids"]].reshape(-1, 3) for r in design["regions"])
    assert np.ptp(wall, axis=0) == pytest.approx([0, 1, 0.2])
    assert load.min(axis=0) == pytest.approx([2, 0.4, 0]) and load.max(axis=0) == pytest.approx([2, 0.6, 0.2])


def test_refined_2d_mesh_with_a_hole_and_hanging_nodes(tmp_path):
    data = REPOSITORY / "projects/HMR/test/data/hmr_Field_IO_Test.exo"
    mesh = read_exodus(data)
    centre = np.concatenate([mesh.points[b.corners].mean(axis=1) for b in mesh.blocks])
    corners = mesh.points[mesh.blocks[0].corners]
    area = np.prod(np.ptp(corners, axis=1), axis=1)
    options = Options(units="mm", thickness=1.0, max_volume_change=1)
    report = reconstruct(data, tmp_path, options=options)
    assert len(centre) == 91 and report["checks"]["watertight"]
    assert report["volume"]["before"] == pytest.approx(area.sum(), rel=1e-6)
