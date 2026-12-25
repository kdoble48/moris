import importlib.util
import itertools
import json
import sys
import xml.etree.ElementTree as ElementTree

import netCDF4
import numpy as np
import pytest

from moris_cad.core import load_design
from moris_cad.demo.exodus import FACES, read_phase_surface
from moris_cad.demo.pipeline import SIZE, bracket_volume, grid_axis, run_demo

needs_bpy = pytest.mark.skipif(importlib.util.find_spec("bpy") is None, reason="bpy is not installed")

CUBE = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
TETS = [(0, 1, 2, 6), (0, 2, 3, 6), (0, 3, 7, 6), (0, 7, 4, 6), (0, 4, 5, 6), (0, 5, 1, 6)]


def write_exodus(path, points, blocks):
    with netCDF4.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as data:
        data.createDimension("num_dim", 3)
        data.createDimension("num_nodes", len(points))
        data.createDimension("num_el_blk", len(blocks))
        data.createDimension("len_name", 33)
        for axis, values in zip("xyz", np.transpose(points)):
            data.createVariable(f"coord{axis}", "f8", ("num_nodes",))[:] = values
        names = data.createVariable("eb_names", "S1", ("num_el_blk", "len_name"))
        for i, (name, kind, cells) in enumerate(blocks, start=1):
            names[i - 1] = netCDF4.stringtochar(np.array([name], "S33"))[0]
            if len(cells):  # like Exodus, leave out the connectivity of an empty block
                data.createDimension(f"num_el_in_blk{i}", len(cells))
                data.createDimension(f"num_nod_per_el{i}", len(cells[0]))
                dims = (f"num_el_in_blk{i}", f"num_nod_per_el{i}")
                connect = data.createVariable(f"connect{i}", "i4", dims)
                connect.elem_type = kind
                connect[:] = np.array(cells) + 1


def cube_grid(origin, h, count):
    """Nodes of a grid and, for each cell, its eight nodes in Exodus order."""
    shape = [n + 1 for n in count]
    points = [np.add(origin, np.multiply(h, ijk)) for ijk in np.ndindex(*shape)]
    cells = {
        ijk: [int(np.ravel_multi_index(np.add(ijk, corner), shape)) for corner in CUBE]
        for ijk in np.ndindex(*count)
    }
    return points, cells


def split_around_centers(points, cells):
    """Divide hexahedra into 24 tetrahedra each, with new nodes in the cells and their faces."""
    centers, tets = {}, []

    def center(nodes):
        key = tuple(sorted(nodes))
        if key not in centers:
            centers[key] = len(points)
            points.append(np.mean([points[n] for n in nodes], axis=0))
        return centers[key]

    for cell in cells:
        middle = center(cell)
        for local in FACES[8]:
            face = [cell[n] for n in local]
            apex = center(face)
            tets += [[face[i - 1], apex, face[i], middle] for i in range(4)]
    return tets


@pytest.mark.parametrize("centers", [False, True])
def test_surface_of_hexes_next_to_split_hexes(tmp_path, centers):
    points, cells = cube_grid((0, 0, 0), 1.0, (3, 2, 2))
    hexes = [c for ijk, c in cells.items() if ijk[0] == 0]
    tets = [[c[n] for n in t] for ijk, c in cells.items() if ijk[0] == 1 for t in TETS]
    if centers:
        tets = split_around_centers(points, [c for ijk, c in cells.items() if ijk[0] == 1])
    other = [c for ijk, c in cells.items() if ijk[0] == 2]
    write_exodus(
        tmp_path / "m.exo",
        points,
        [
            ("HMR_dummy_c_p0", "TET4", tets),
            ("HMR_dummy_n_p0", "HEX8", hexes),
            ("HMR_dummy_n_p1", "HEX8", other),
            ("HMR_dummy_c_p1", "TET4", []),
        ],
    )
    surface = read_phase_surface(tmp_path / "m.exo", 0)
    assert surface.blocks == ["HMR_dummy_c_p0", "HMR_dummy_n_p0"]
    assert surface.volume() == pytest.approx(8)
    # Closed: each edge is used once in each direction, and nothing is left at x = 1.
    edges = [(f[i - 1], f[i]) for f in surface.faces for i in range(len(f))]
    assert len(set(edges)) == len(edges)
    assert not any(all(surface.vertices[list(f)][:, 0] == 1) for f in surface.faces)
    with pytest.raises(ValueError, match="no elements in phase 7"):
        read_phase_surface(tmp_path / "m.exo", 7)


@pytest.mark.parametrize("h", [1.5, 3, 4, 5, 8])
@pytest.mark.parametrize("planes", [(0.0, 8.0, 80.0), (0.0, 40.0), (0.0, 8.0, 50.0)])
def test_grid_surrounds_the_part_and_avoids_its_faces(planes, h):
    origin, length, count = grid_axis(planes, h)
    assert length == pytest.approx(count * h)
    assert origin <= min(planes) - h
    assert origin + length >= max(planes) + h
    for plane, i in itertools.product(planes, range(count + 1)):
        assert abs(origin + i * h - plane) > 0.1 * h


@needs_bpy
def test_without_moris_the_input_is_still_complete(tmp_path):
    report = run_demo(tmp_path, command=["/nonexistent/moris"])
    assert report["moris"]["exit_code"] == 127
    assert report["shown"] is None
    design = load_design(tmp_path / "design.json", check_files=True)
    assert design.parameters["hole_radius"].value == 6

    lines = (tmp_path / "bracket.obj").read_text().splitlines()
    points = np.array([[float(x) for x in s.split()[1:]] for s in lines if s[0] == "v"])
    faces = np.array([[int(i) - 1 for i in s.split()[1:]] for s in lines if s[0] == "f"])
    a, b, c = (points[faces[:, i]] for i in range(3))
    assert np.einsum("ij,ij", a, np.cross(b, c)) / 6 == pytest.approx(bracket_volume(**SIZE), rel=1e-5)
    assert points.min(0) == pytest.approx([0, 0, 0], abs=1e-5)
    assert points.max(0) == pytest.approx([80, 40, 50])

    xml = ElementTree.parse(tmp_path / "meshgen.xml").getroot()
    assert xml.findtext("Geometries/Geometry/FileName") == "bracket.obj"
    assert len(xml.findtext("BackgroundMeshes/BaseGrid/Size").split(",")) == 3


@needs_bpy
def test_mesh_comes_back_to_blender(tmp_path):
    """A stand-in for Moris that writes a block-shaped mesh of the bracket."""
    points, cells = cube_grid((0, 0, 0), 4.0, (20, 10, 13))
    middles = {ijk: np.mean([points[n] for n in c], axis=0) for ijk, c in cells.items()}
    solid = [cells[i] for i, (x, _, z) in middles.items() if z < 50 and (x < 8 or z < 8)]
    write_exodus(tmp_path / "ready.exo", points, [("HMR_dummy_n_p0", "HEX8", solid)])
    copy = "import shutil; shutil.copyfile('ready.exo', 'foreground_mesh.exo')"
    report = run_demo(tmp_path, command=[sys.executable, "-c", copy], render=False)
    assert report["moris"]["status"] == "ok", json.dumps(report["moris"])
    assert report["shown"]["elements"] == len(solid)
    assert report["shown"]["volume"] == pytest.approx(64 * len(solid))

    import bpy

    assert {"bracket", "moris_mesh"} <= set(bpy.data.objects.keys())


@pytest.mark.parametrize("options", [{"hole_radius": 30}, {"hole_radius": 0}, {"element_size": 0}])
def test_impossible_sizes_are_refused(tmp_path, options):
    with pytest.raises(ValueError):
        run_demo(tmp_path, **options)
