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


def test_optimization(tmp_path):
    part = block(share=np.full(12, 0.6), designs=np.full(12, 100), keep=np.repeat([5.0, 0, 0, 0, 0, 3.0], 2))
    design = load_design(part.write(tmp_path)).data
    assert design["optimize"] == {"volume_fraction": 0.6, "max_iterations": 100}
    assert [(region["value"], region["selector"]["ids"]) for region in design["keep"]] == [(3.0, [10, 11]), (5.0, [0, 1])]
    assert "optimize" not in block().design()
    with pytest.raises(SetupError, match="between 5% and 99%"):
        block(share=np.full(12, 1.0)).design()
