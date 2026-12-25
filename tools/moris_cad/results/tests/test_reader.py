"""Reading, series and surface extraction. These tests do not need Blender."""

import re
from pathlib import Path

import netCDF4
import numpy as np
import pytest

from moris_cad.results import colormap, exodus, package, surface, tools

from . import exodus_files

EXAMPLES = Path(__file__).resolve().parents[4] / "projects"
DATA = Path(__file__).parent / "data"
MAT1 = EXAMPLES / "EXA/structure/thermo_elastic/MOPAR/mat1.e"
BEAM = EXAMPLES / "EXA/structure/linear/Beam_Temperature_Field/beam_temperature_quadratic.e"
SANDWICH = EXAMPLES / "XTK/test/test_exodus_files/sandwich.e"


def area_and_volume(coords, result):
    """Surface area, and volume by the divergence theorem, which is positive only if faces point outward."""
    points, area, volume, start = coords[result.nodes], 0.0, 0.0, 0
    for size in result.sizes:
        polygon = points[result.loops[start:start + size]]
        start += size
        for a, b in zip(polygon[1:-1], polygon[2:]):
            normal = np.cross(a - polygon[0], b - polygon[0]) / 2
            area += np.linalg.norm(normal)
            volume += polygon[0] @ normal / 3
    return area, volume


def single(shape, coords, conn):
    return exodus.Mesh(3, np.asarray(coords, float), np.arange(len(coords)) + 1, [exodus.Block("b", shape, np.asarray(conn))], [])


def with_midsides(corners, shape, extra=()):
    corners = np.asarray(corners, float)
    return np.vstack([corners, [(corners[a] + corners[b]) / 2 for a, b in surface._EDGES[shape]], *extra])


HEX = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
TET = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
WEDGE = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)]
# Body center, then the centers of the faces -z, +z, -x, +x, -y, +y, as in the Exodus manual.
HEX27_CENTERS = [[(.5, .5, .5), (.5, .5, 0), (.5, .5, 1), (0, .5, .5), (1, .5, .5), (.5, 0, .5), (.5, 1, .5)]]


@pytest.mark.parametrize("name, coords, volume, area", [
    ("HEX8", HEX, 1, 6), ("HEX20", with_midsides(HEX, "hex"), 1, 6),
    ("HEX27", with_midsides(HEX, "hex", HEX27_CENTERS), 1, 6),
    ("TET4", TET, 1 / 6, 1.5 + 3**.5 / 2), ("tetra10", with_midsides(TET, "tet"), 1 / 6, 1.5 + 3**.5 / 2),
    ("PRISM6", WEDGE, 1 / 2, 3 + 2**.5), ("WEDGE15", with_midsides(WEDGE, "wedge"), 1 / 2, 3 + 2**.5),
    ("PYRAMID5", HEX[:4] + [(.5, .5, 1)], 1 / 3, 1 + 5**.5),
])
def test_element_faces_point_outward_and_close(name, coords, volume, area):
    mesh = single(name, coords, [range(len(coords))])
    result = surface.block_surface(mesh, 0)
    assert area_and_volume(mesh.coords, result) == pytest.approx((area, volume))
    if name != "HEX27":
        assert len(result.nodes) == len(coords)
    else:
        assert 20 not in result.nodes and len(result.nodes) == 26  # all but the body center


def test_faces_match_the_moris_hex27_table():
    source = (EXAMPLES / "MTK/src/geometry/cell/cl_MTK_Cell_Info_Hex27.cpp").read_text()
    body = source.split("Cell_Info_Hex27::get_node_to_face_map() const")[1].split(";")[0]
    table = [tuple(map(int, row.split(","))) for row in re.findall(r"\{([\d, ]+)\}", body)]
    ours = [surface._side_nodes("hex", 27, side) for side in range(6)]
    assert [set(row) for row in table] == [set(row) for row in ours]
    assert [row[-1] for row in table] == [row[-1] for row in ours]


def test_only_the_boundary_is_kept():
    coords, conn = exodus_files.hex_grid(4, 3, 2)
    result = surface.block_surface(single("HEX8", coords, conn), 0)
    assert len(result.sizes) == 2 * (4 * 3 + 3 * 2 + 4 * 2)
    assert area_and_volume(coords, result) == pytest.approx((6, 1))


def test_collapsed_element_has_no_repeated_vertices():
    mesh = single("HEX8", WEDGE, [[0, 1, 2, 2, 3, 4, 5, 5]])
    result = surface.block_surface(mesh, 0)
    assert sorted(result.sizes) == [3, 3, 4, 4, 4]
    assert area_and_volume(mesh.coords, result) == pytest.approx((3 + 2**.5, 0.5))


def test_mat1_has_the_range_in_the_file():
    header, arrays = package.build(MAT1)
    with netCDF4.Dataset(MAT1) as ds:
        values = np.asarray(ds.variables["vals_nod_var1"][0])
    assert header["default_field"] == "T[K]"
    assert header["fields"]["T[K]"]["range"] == [values.min(), values.max()]
    assert len(arrays["s0/o0/sizes"]) == 11148


def test_quad9_beam_and_its_side_sets():
    header, arrays = package.build(BEAM)
    objects = {item["name"]: item["key"] for item in header["steps"][0]["objects"]}
    assert len(arrays[objects["block_main"] + "/sizes"]) == 4 * 924
    assert len(objects) == 1 + 8
    # The names say where each side set is, so this checks the side numbering.
    for name, axis, value in (("bottom", 1, -0.5), ("top", 1, 0.5), ("left", 0, -10), ("right", 0, 10)):
        coords = arrays[objects[f"sideset_{name}"] + "/coords"][:, axis]
        assert np.allclose(coords, coords[0])
        assert abs(coords[0]) == pytest.approx(abs(value))


def test_sandwich_blocks_and_side_sets():
    header, arrays = package.build(SANDWICH)
    objects = {item["name"]: item["key"] for item in header["steps"][0]["objects"]}
    assert set(objects) == {"meat", "bottom_bread", "top_bread", "pos_y_side", "pos_z_side", "meat_top_side"}
    assert np.allclose(arrays[objects["pos_y_side"] + "/coords"][:, 1], 5.0)
    assert np.allclose(arrays[objects["pos_z_side"] + "/coords"][:, 2], 4.5)
    assert header["default_field"] is None


def test_missing_values_do_not_change_the_range(tmp_path):
    coords, conn = exodus_files.hex_grid(2, 1, 1)
    values = np.arange(12.0)
    values[[0, 11]] = np.nan
    exodus_files.write(tmp_path / "a.exo", coords, [("one", "HEX8", conn[:1]), ("two", "HEX8", conn[1:])], times=[0],
                       nodal={"T": [values]}, elemental={"E": [[[5.0]], None]})
    header, arrays = package.build(tmp_path / "a.exo")
    assert header["fields"]["T"]["range"] == [1.0, 10.0]
    assert header["fields"]["E"]["range"] == [5.0, 5.0]
    assert np.isnan(arrays["s0/o1/element0"]).all()


def test_nodal_and_elemental_fields_may_share_a_name(tmp_path):
    coords, conn = exodus_files.hex_grid(1, 1, 1)
    exodus_files.write(tmp_path / "a.exo", coords, [("b", "HEX8", conn)], times=[0],
                       nodal={"V": [np.arange(8.0)]}, elemental={"V": [[[9.0]]]})
    fields = package.build(tmp_path / "a.exo")[0]["fields"]
    assert fields["V"]["range"] == [0, 7] and fields["V (element)"]["range"] == [9, 9]


def write_iterations(folder, numbers=(0, 1, 2, 10)):
    """An optimization in which the mesh is different in each iteration."""
    for n in numbers:
        coords, conn = exodus_files.hex_grid(n + 1, 1, 1)
        exodus_files.write(folder / f"run.exo.e-s.{n:04d}", coords, [("b", "HEX8", conn)], times=[100.0 * n],
                           nodal={"T": [coords[:, 0] * (n + 1)]})


def test_iterations_are_found_and_sorted(tmp_path):
    write_iterations(tmp_path)
    header, _ = package.build(tmp_path / "run.exo")
    assert header["name"] == "run"
    assert [step["iteration"] for step in header["steps"]] == [0, 1, 2, 10]
    assert [step["elements"] for step in header["steps"]] == [1, 2, 3, 11]
    assert header["fields"]["T"]["range"] == [0, 11]
    assert len(package.build(tmp_path / "run.exo.e-s.0002")[0]["steps"]) == 1


def test_parallel_files_are_joined(tmp_path):
    coords, conn = exodus_files.hex_grid(4, 2, 2)
    fields = {"T": coords[:, 0] + 10 * coords[:, 1]}
    exodus_files.write(tmp_path / "serial.exo", coords, [("a", "HEX8", conn)], times=[0], nodal={"T": [fields["T"]]},
                       side_sets=[("right", np.arange(3, 16, 4), [1] * 4)], elemental={"E": [[np.arange(16.0)]]})
    left = coords[conn].mean(axis=1)[:, 0] < 0.5
    for rank, mask in enumerate((left, ~left)):
        nodes, local = np.unique(conn[mask], return_inverse=True)
        elems = np.flatnonzero(mask)
        on_right = np.flatnonzero(elems % 4 == 3)
        exodus_files.write(tmp_path / f"parallel.exo.2.{rank}", coords[nodes], [("a", "HEX8", local.reshape(-1, 8))], times=[0],
                           node_ids=nodes + 1, nodal={"T": [fields["T"][nodes]]}, elemental={"E": [[elems.astype(float)]]},
                           side_sets=[("right", on_right, [1] * len(on_right))] if len(on_right) else ())
    serial, parallel = package.build(tmp_path / "serial.exo"), package.build(tmp_path / "parallel.exo")
    assert parallel[0]["fields"] == serial[0]["fields"]
    for o in range(2):
        assert len(parallel[1][f"s0/o{o}/sizes"]) == len(serial[1][f"s0/o{o}/sizes"])
        assert sorted(parallel[1][f"s0/o{o}/element0"]) == sorted(serial[1][f"s0/o{o}/element0"])
    (tmp_path / "parallel.exo.2.0").unlink()
    with pytest.raises(ValueError, match=r"processors \[0\]"):
        package.build(tmp_path / "parallel.exo")


def test_real_moris_iterations():
    header, arrays = package.build(DATA / "serial.exo")
    assert [(step["iteration"], step["time"]) for step in header["steps"]] == [(1, 11.0), (5, 51.0)]
    assert header["displacement"] == ["UX", "UY"] and header["default_field"] == "UX"
    assert "displacement scale" in header["warnings"][0]
    for step in header["steps"]:
        objects = {item["name"]: arrays[item["key"] + "/coords"] for item in step["objects"]}
        assert np.allclose(objects["SideSet_4_n_p1"][:, 0], 0.0)  # Moris side 4 is x = 0 and side 2 is x = 6
        assert np.allclose(objects["SideSet_2_n_p1"][:, 0], 6.0)


def test_real_parallel_run_equals_the_serial_run():
    """Moris numbers nodes per processor in node_num_map, so the join has to use the Node_Id field."""
    (serial, serial_arrays), (parallel, parallel_arrays) = (package.build(DATA / f"{name}.exo") for name in ("serial", "parallel"))
    for one, two in zip(serial["steps"], parallel["steps"], strict=True):
        assert one["elements"] == two["elements"]
        assert [item["name"] for item in one["objects"]] == [item["name"] for item in two["objects"]]
        for a, b in zip(one["objects"], two["objects"], strict=True):
            assert len(serial_arrays[a["key"] + "/coords"]) == len(parallel_arrays[b["key"] + "/coords"])
    for field in ("UX", "UY", "TEMP", "ENERGY"):
        assert parallel["fields"][field]["range"] == pytest.approx(serial["fields"][field]["range"], rel=1e-6)


def test_displacement_names():
    assert package.find_displacement(["TEMP", "UX", "UY"], 2) == ["UX", "UY"]
    assert package.find_displacement(["UX", "UY"], 3) is None
    assert package.find_displacement(["disp_x", "disp_y", "disp_z"], 3) == ["disp_x", "disp_y", "disp_z"]


def test_bad_input_is_explained(tmp_path):
    with pytest.raises(FileNotFoundError, match="no Exodus file"):
        package.build(tmp_path / "missing.exo")
    (tmp_path / "text.exo").write_text("hello")
    with pytest.raises(ValueError, match="could not be opened"):
        package.build(tmp_path / "text.exo")


def test_package_round_trip(tmp_path):
    header, arrays = package.build(SANDWICH)
    package.save(tmp_path / "p.npz", header, arrays)
    loaded_header, loaded = package.load(tmp_path / "p.npz")
    assert loaded_header == header
    assert loaded.keys() == arrays.keys() and all(np.array_equal(loaded[key], arrays[key]) for key in arrays)


def test_tick_labels_stay_apart():
    assert colormap.tick_labels([0.0, 0.25, 0.5]) == ["0", "0.25", "0.5"]
    assert colormap.tick_labels([-8e-17, 0.5, 1.0]) == ["0", "0.5", "1"]
    assert colormap.tick_labels([-0.5, -0.0]) == ["-0.5", "0"]
    assert len(set(colormap.tick_labels([2698.8999, 2698.89995, 2698.9]))) == 3


def test_tools_return_plain_data():
    summary = tools.results_summary(str(MAT1))
    assert summary["blocks"] == ["zone00000"] and summary["fields"]["matNum"]["range"] == [1.0, 2.0]
