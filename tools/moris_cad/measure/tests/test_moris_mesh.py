"""Comparison with Exodus meshes. The meshes are written here, they do not come from Moris."""

import itertools
from pathlib import Path

import netCDF4
import numpy as np
import pytest

from moris_cad.measure.design import Design, DesignError
from moris_cad.measure.moris_mesh import compare, covered, read_blocks
from moris_cad.measure.solids import Shapes

HEX = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]


def write_exodus(path, blocks, separate_axes=False):
    """`blocks` maps names to element corner coordinates, shaped (elements, nodes, 3)."""
    with netCDF4.Dataset(path, "w") as file:
        nodes = np.concatenate([corners.reshape(-1, 3) for corners in blocks.values()])
        for name, size in {"num_dim": 3, "num_nodes": len(nodes), "num_el_blk": len(blocks), "len_name": 33}.items():
            file.createDimension(name, size)
        if separate_axes:
            for k in range(3):
                file.createVariable(f"coord{'xyz'[k]}", "f8", ("num_nodes",))[:] = nodes[:, k]
        else:
            file.createVariable("coord", "f8", ("num_dim", "num_nodes"))[:] = nodes.T
        names = file.createVariable("eb_names", "S1", ("num_el_blk", "len_name"))
        start = 1
        for number, (name, corners) in enumerate(blocks.items(), 1):
            names[number - 1] = np.array(list(name.ljust(33, "\0")), dtype="S1")
            count, width = corners.shape[:2]
            file.createDimension(f"num_el_in_blk{number}", count)
            file.createDimension(f"num_nod_per_el{number}", width)
            variable = file.createVariable(
                f"connect{number}", "i4", (f"num_el_in_blk{number}", f"num_nod_per_el{number}")
            )
            variable.elem_type = {4: "TET4", 8: "HEX8"}[width]
            variable[:] = np.arange(start, start + count * width).reshape(count, width)
            start += count * width


def grid(low, size, cells):
    step = np.asarray(size) / cells
    index = np.array(list(itertools.product(*(range(n) for n in cells))))
    return np.asarray(low) + (index[:, None] + np.asarray(HEX)) * step


def design(solids, csg=None, domain=((-1, -1, -1), (4, 2, 2))):
    data = {"solids": [{"id": name, "kind": "box", "params": {"center": c, "size": s}} for name, c, s in solids]}
    if csg:
        data["csg"] = csg
    if domain:
        data["domain"] = {"origin": domain[0], "size": domain[1], "elements": [40, 20, 20]}
    return Shapes(Design(data))


def voxel_mesh(path, shape, solid_test=None, cells=(40, 20, 20)):
    """What a mesh looks like when each grid cell is solid or empty by the position of its middle."""
    elements = grid([-1, -1, -1], [4, 2, 2], cells)
    middle = elements.mean(axis=1)
    inside = np.asarray(shape.winding_number(middle)) != 0 if solid_test is None else solid_test(middle)
    write_exodus(path, {"HMR_dummy_n_p0": elements[inside], "HMR_dummy_n_p1": elements[~inside]})


BLOCK = ("block", [0, 0, 0], [1, 1, 1])


def test_matching_mesh_passes(tmp_path):
    shapes = design([BLOCK])
    voxel_mesh(tmp_path / "m.exo", shapes.shape())
    result = compare(shapes, tmp_path / "m.exo")
    assert result["status"] == "pass", result["messages"]
    assert result["relative_difference"] == pytest.approx(0, abs=1e-9)
    assert [block["solid"] for block in result["blocks"]] == [True, False]


def test_lost_fin_is_found_although_volume_agrees(tmp_path):
    # the fin is 0.02 thick and the cells are 0.1, so no cell has its middle inside the fin
    shapes = design([BLOCK, ("fin", [1, 0, 0.0], [1, 0.5, 0.02])])
    voxel_mesh(tmp_path / "m.exo", shapes.shape())
    result = compare(shapes, tmp_path / "m.exo")
    assert abs(result["relative_difference"]) < 0.02
    assert result["status"] == "fail"
    assert len(result["lost_walls"]) == 1
    fin = result["lost_walls"][0]
    assert fin["thickness"] == pytest.approx(0.02)
    assert fin["center"] == pytest.approx([1, 0, 0], abs=0.05)
    assert fin["bounding_box"]["max"][0] == pytest.approx(1.5, abs=0.05)
    assert result["closed_gaps"] == []


def test_filled_slot_is_found(tmp_path):
    shapes = design(
        [BLOCK, ("slot", [0.0, 0, 0.5], [0.02, 2, 0.4])], {"op": "difference", "args": ["block", "slot"]}
    )
    voxel_mesh(tmp_path / "m.exo", shapes.shape())
    result = compare(shapes, tmp_path / "m.exo")
    assert result["status"] == "fail" and result["lost_walls"] == []
    assert len(result["closed_gaps"]) == 1
    assert result["closed_gaps"][0]["center"] == pytest.approx([0, 0, 0.4], abs=0.05)


def test_wrong_volume_missing_part_and_grid_limits(tmp_path):
    shapes = design([BLOCK])
    voxel_mesh(tmp_path / "m.exo", None, lambda p: (np.abs(p) < 0.45).all(axis=1))
    smaller = compare(shapes, tmp_path / "m.exo")
    assert smaller["status"] == "fail" and smaller["relative_difference"] < -0.02
    voxel_mesh(tmp_path / "m.exo", None, lambda p: p[:, 0] > 2)
    empty = compare(shapes, tmp_path / "m.exo")
    assert empty["mesh_volume"] == 0 and "no block" in empty["messages"][0]
    outside = design([("block", [-1, 0, 0], [1, 1, 1])])
    voxel_mesh(tmp_path / "m.exo", outside.shape())
    result = compare(outside, tmp_path / "m.exo")
    assert result["volume_outside_grid"] == pytest.approx(0.5)
    assert result["messages"] == ["50.00% of the shape lies outside the background grid"]


def test_named_blocks(tmp_path):
    shapes = design([BLOCK])
    voxel_mesh(tmp_path / "m.exo", shapes.shape())
    assert compare(shapes, tmp_path / "m.exo", blocks=["*_p0"])["status"] == "pass"
    assert compare(shapes, tmp_path / "m.exo", blocks=["*_p1"])["status"] == "fail"
    with pytest.raises(DesignError, match="no block matches"):
        compare(shapes, tmp_path / "m.exo", blocks=["*_p7"])


def test_tetrahedra_and_separate_axes(tmp_path):
    hexes = grid([0, 0, 0], [1, 1, 1], (3, 3, 3))
    split = [[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]]
    write_exodus(tmp_path / "t.exo", {"HMR_dummy_c_p0": hexes[:, split].reshape(-1, 4, 3)}, separate_axes=True)
    tets = read_blocks(tmp_path / "t.exo")["HMR_dummy_c_p0"].reshape(-1, 4, 3)
    points = np.random.default_rng(1).uniform(-0.2, 1.2, (2000, 3))
    assert (covered(points, tets) == ((points > 0) & (points < 1)).all(axis=1)).all()


def test_files_from_the_repository():
    root = Path(__file__).parents[4] / "projects"
    path = root / "XTK/test/test_exodus_files/sandwich.e"
    blocks = read_blocks(path)
    assert {name: len(tets) for name, tets in blocks.items()} == {
        "meat": 1280, "bottom_bread": 1280, "top_bread": 1280,
    }
    meat = design([("meat", [0, 0, 0], [10, 10, 3])], domain=None)
    result = compare(meat, path)
    assert result["status"] == "pass", result["messages"]
    assert result["mesh_volume"] == pytest.approx(300)
    assert [block["name"] for block in result["blocks"] if block["solid"]] == ["meat"]
    # the design also asks for a thin flange that the mesh does not have
    more = design([("meat", [0, 0, 0], [10, 10, 3]), ("flange", [6, 0, 0], [2, 4, 0.05])], domain=None)
    lost = compare(more, path)["lost_walls"]
    assert len(lost) == 1 and lost[0]["center"] == pytest.approx([6, 0, 0], abs=0.3)
    with pytest.raises(DesignError, match="3D"):
        read_blocks(root / "EXA/structure/linear/Plane_Strain/4elements.e")
