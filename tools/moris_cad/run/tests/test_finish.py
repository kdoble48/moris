"""The solid that is made of the last design of an optimization."""

import json

import numpy as np
import pytest
import trimesh

from moris_cad.reconstruct.export import write_obj
from moris_cad.reconstruct.surface import Surface
from moris_cad.run.finish import finish


def surface(*boxes):
    """Boxes from (low, high) corners, as one surface."""
    mesh = trimesh.boolean.union([trimesh.creation.box(bounds=box) for box in boxes], engine="manifold")
    return Surface(np.array(mesh.vertices), np.array(mesh.faces, dtype=np.int64))


def run(tmp_path, *boxes, skin=1.0):
    """The result in a CAD part of 40 x 20 x 10 mm on 2 mm cells."""
    (tmp_path / "model").mkdir()
    write_obj(tmp_path / "model/part.obj", surface(([0, 0, 0], [40, 20, 10])))
    design = {"units": "mm", "solids": [{"id": "part", "kind": "mesh", "file": "part.obj", "material": "steel"}], "csg": "part",
              "domain": {"origin": [-4, -4, -4], "size": [48, 28, 18], "elements": [24, 14, 9]}, "regions": []}
    (tmp_path / "model/design.json").write_text(json.dumps(design))
    return finish(surface(*boxes), tmp_path / "model/design.json", tmp_path / "clean", skin)


# Two blocks at the ends of the part.
ENDS = ([0, 0, 0], [12, 20, 10]), ([28, 0, 0], [40, 20, 10])


def test_the_shape_grows_but_stays_in_the_part(tmp_path):
    found = run(tmp_path, ([0, 0, 0], [21, 20, 10]))
    mesh = trimesh.load(found["files"][0])
    assert mesh.is_watertight and found["pieces"] == 1
    assert found["volume"] == pytest.approx(22 * 20 * 10, rel=0.01) and mesh.volume == pytest.approx(found["volume"], rel=1e-3)
    assert mesh.bounds == pytest.approx(np.array([[0, 0, 0], [22, 20, 10]]), abs=0.05)
    assert found["thin"] == 0
    # The design file has the CAD part cut by the new shape, and both files are where it says.
    design = json.loads(found["design"].read_text())
    assert design["csg"] == {"op": "intersection", "args": ["part", "optimized_shape"]}
    assert all((found["design"].parent / solid["file"]).is_file() for solid in design["solids"])


def test_the_edges_of_the_cad_part_stay_sharp(tmp_path):
    # The free face at x = 22 leaves the part through four CAD faces at right angles, although the shape was not grown.
    found = run(tmp_path, ([0, 0, 0], [22, 20, 10]), skin=0)
    assert found["volume"] == pytest.approx(22 * 20 * 10, rel=2e-3)
    end = trimesh.load(found["files"][0]).vertices
    assert np.ptp(end[end[:, 0] > 20][:, 0]) < 0.1


def test_the_shape_has_flat_sides_outside_the_part(tmp_path):
    # Moris cuts at every sharp edge, so there may only be those of a box.
    design = run(tmp_path, ([0, 0, 0], [22, 20, 10]), skin=0)["design"]
    mesh = trimesh.load(design.parent / "optimized_shape.obj")
    assert mesh.bounds == pytest.approx(np.array([[-0.8, -0.8, -0.8], [22, 20.8, 10.8]]), abs=0.05)
    sharp = mesh.face_adjacency_edges[mesh.face_adjacency_angles > np.radians(30)]
    middle = mesh.vertices[sharp].mean(axis=1)
    on_sides = (np.isclose(middle, mesh.bounds[0], atol=0.1) | np.isclose(middle, mesh.bounds[1], atol=0.1)).sum(axis=1)
    assert len(sharp) and on_sides.min() >= 2


@pytest.mark.parametrize("width", [2, 6])
def test_the_narrowest_neck_is_measured(tmp_path, width):
    half = width / 2
    found = run(tmp_path, *ENDS, ([10, 10 - half, 5 - half], [30, 10 + half, 5 + half]))
    # The neck is 2 mm wider than the solved one, on cells of 2 mm. The measured width is up to a cell too small, never too large.
    assert found["pieces"] == 1 and (width + 2) / 2 - 1 <= found["neck"] <= (width + 2) / 2


def test_thin_walls_are_measured(tmp_path):
    # A plate of 1.4 mm joins the ends, on cells of 2 mm. Its two large faces are 624 of 2,876 mm² of surface.
    found = run(tmp_path, *ENDS, ([10, 0, 4.5], [30, 20, 5.5]), skin=0.2)
    assert found["thin"] == pytest.approx(624 / 2876, abs=0.03)


def test_loose_pieces_are_counted_and_specks_dropped(tmp_path):
    assert run(tmp_path, *ENDS, ([19.5, 9.5, 4.5], [20, 10, 5]), skin=0.2)["pieces"] == 2


def test_nothing_left(tmp_path):
    with pytest.raises(ValueError, match="nothing is left"):
        run(tmp_path, ([60, 0, 0], [70, 10, 10]))
