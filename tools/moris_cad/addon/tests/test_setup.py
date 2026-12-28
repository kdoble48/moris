"""The checks on what the nodes say, and the design file. No Blender."""

import numpy as np
import pytest

from moris_cad.addon.moris_blender.setup import FORCE, PRESSURE, Setup, SetupError
from moris_cad.core import load_design
from moris_cad.export.obj import read_obj

CORNERS = np.array([[x, y, z] for z in (0, 10) for y in (0, 10) for x in (0, 40)], float)
QUADS = [(0, 4, 6, 2), (1, 3, 7, 5), (0, 1, 5, 4), (2, 6, 7, 3), (0, 2, 3, 1), (4, 5, 7, 6)]  # -x, +x, -y, +y, -z, +z


def block(**changes) -> Setup:
    """A block of 40 x 10 x 10 mm, held at x = 0 and pulled at x = 40 mm."""
    values = {
        "support": np.repeat([7, 0, 0, 0, 0, 0], 2), "load": np.repeat([0, 1, 0, 0, 0, 0], 2), "load_kind": np.full(12, FORCE),
        "load_value": np.tile([500.0, 0, 0], (12, 1)), "material": np.tile([69.0, 0.33, 2700.0], (12, 1)),
        "cell_size": np.full(12, 2.0), "order": np.full(12, 1), **changes}
    triangles = np.array([t for a, b, c, d in QUADS for t in ((a, b, c), (a, c, d))])
    return Setup("Block", CORNERS, triangles, **values)


def test_design_file_is_valid(tmp_path):
    design = load_design(block().write(tmp_path)).data
    held, pulled = design["regions"]
    assert held["selector"]["ids"] == [0, 1] and "value" not in held
    assert pulled["selector"]["ids"] == [2, 3] and pulled["value"] == [500.0, 0.0, 0.0]
    assert design["materials"]["part"]["youngs_modulus"] == pytest.approx(69e9)
    assert design["domain"]["elements"] == [25, 10, 10]
    assert design["options"] == {"order": 1}
    vertices, triangles = read_obj(tmp_path / "part.obj")
    assert np.allclose(vertices, CORNERS) and len(triangles) == 12


def test_partly_held_and_pressed():
    regions = block(support=np.repeat([1, 0, 2, 0, 4, 0], 2), load_kind=np.full(12, PRESSURE)).design()["regions"]
    assert [region.get("value") for region in regions] == [[0.0, None, None], [None, 0.0, None], [None, None, 0.0], 500.0]


def test_cell_size_without_a_grid_node():
    assert block(cell_size=np.zeros(12)).cell == pytest.approx(40 / 30)


@pytest.mark.parametrize("changes, message", [
    ({"support": np.zeros(12, int)}, "Nothing is held"),
    ({"support": np.repeat([3, 0, 0, 0, 0, 0], 2)}, "slide along Z"),
    ({"load": np.zeros(12, int)}, "Nothing is loaded"),
    ({"load_value": np.zeros((12, 3))}, "Load 1 is zero"),
    ({"load_value": np.arange(36.0).reshape(12, 3)}, "not the same on all its faces"),
    ({"load": np.repeat([1, 0, 0, 0, 0, 0], 2)}, "faces that are held"),
    ({"material": np.zeros((12, 3))}, "no material"),
    ({"material": np.repeat([[69.0, 0.33, 2700], [200, 0.3, 7850]], 6, axis=0)}, "more than one material"),
    ({"cell_size": np.linspace(1, 2, 12)}, "cell size is not the same"),
    ({"cell_size": np.full(12, 0.05)}, "larger Cell Size"),
    ({"load_count": np.full(12, 2)}, "Load 2, in the order of the nodes, has no faces"),
    ({"support_count": np.full(12, 1)}, "Support 1, in the order of the nodes, has no faces"),
    ({"overlap": np.eye(1, 12, 3, int)[0]}, "picked by two loads"),
])
def test_faults_are_named(changes, message):
    with pytest.raises(SetupError, match=message):
        block(**changes).design()


def plate(**changes) -> Setup:
    """The block as a plate in 2D, 10 mm thick."""
    return block(**{"flat": np.full(12, 1), **changes})


def test_a_plate_becomes_its_outline(tmp_path):
    design = load_design(plate(support=np.repeat([7, 0, 0, 0, 0, 0], 2)).write(tmp_path)).data
    assert design["dimension"] == 2 and design["domain"]["elements"] == [25, 10]
    assert design["plate"] == {"bottom": 0.0, "thickness": 10.0}
    lines = (tmp_path / "part.obj").read_text().splitlines()
    points = np.array([line.split()[1:] for line in lines if line.startswith("v")], float)
    faces = np.array([line.split()[1:] for line in lines if line.startswith("f")], int) - 1
    assert points.shape == (4, 2) and faces.shape == (4, 2)
    start, end = points[faces].transpose(1, 0, 2)
    assert (start[:, 0] * end[:, 1] - end[:, 0] * start[:, 1]).sum() / 2 == pytest.approx(400)  # counterclockwise
    held, pulled = design["regions"]
    assert held["id"] == "support_3" and "value" not in held
    assert pulled["value"] == [50.0, 0.0]  # for each mm of the thickness
    for region, x in ((held, 0), (pulled, 40)):
        assert len(region["selector"]["ids"]) == 1 and (points[faces[region["selector"]["ids"]]][..., 0] == x).all()


def test_a_plate_does_not_have_to_be_held_along_z():
    assert [region.get("value") for region in plate(support=np.repeat([1, 0, 6, 0, 0, 0], 2)).design()["regions"][:2]] == [[0.0, None], [None, 0.0]]
    with pytest.raises(SetupError, match="slide along Y"):
        plate(support=np.repeat([5, 0, 0, 0, 0, 0], 2)).design()


@pytest.mark.parametrize("changes, message", [
    ({"load": np.repeat([0, 0, 0, 0, 0, 1], 2)}, "The loads are on the flat faces"),
    ({"support": np.repeat([7, 0, 0, 0, 7, 0], 2)}, "The supports are on the flat faces"),
    ({"load": np.array([0, 0, 1, *[0] * 9])}, "The loads cover only a part of the thickness"),
    ({"load_value": np.tile([0.0, 0, 500], (12, 1))}, "along Z, out of the plate"),
])
def test_what_does_not_work_in_2d_is_named(changes, message):
    with pytest.raises(SetupError, match=message):
        plate(**changes).design()


def test_a_part_that_is_no_plate_is_refused_in_2d():
    part = plate()
    part.vertices = np.where((CORNERS == [40, 10, 10]).all(axis=1)[:, None], [40, 10, 14], CORNERS)
    with pytest.raises(SetupError, match="not a flat plate"):
        part.design()
    part.vertices = CORNERS * [1, 1, 0]
    with pytest.raises(SetupError, match="no thickness"):
        part.design()


def test_an_open_or_flipped_surface_is_refused():
    part = block()
    assert part.open_edges() == 0
    part.triangles[5] = part.triangles[5][::-1]
    with pytest.raises(SetupError, match="not closed"):
        part.design()
    whole = block()
    kept = {name: getattr(whole, name)[:-1] for name in ("triangles", "support", "load", "load_kind", "load_value", "material", "cell_size", "order")}
    with pytest.raises(SetupError, match="not closed at 3 edges"):
        Setup("Open", CORNERS, **kept).design()
