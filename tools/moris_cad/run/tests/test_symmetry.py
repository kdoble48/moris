"""Mirror planes of a part, and the way from one half to the whole."""

import json

import numpy as np
import pytest
import trimesh

from moris_cad.reconstruct.export import write_obj
from moris_cad.reconstruct.surface import Surface
from moris_cad.run.symmetry import grid, mirror_axes, whole

HIGH = [40, 20, 10]


def part(folder, force=(0, 0, -100), notch=None):
    """A box of 40 x 20 x 10 mm, held at x = 0 and loaded at x = 40, with a block taken out."""
    box = trimesh.creation.box(bounds=[[0, 0, 0], HIGH])
    if notch:
        box = trimesh.boolean.difference([box, trimesh.creation.box(bounds=notch)], engine="manifold")
    write_obj(folder / "part.obj", Surface(np.array(box.vertices), np.array(box.faces, dtype=np.int64)))
    x = np.array(box.vertices)[box.faces][:, :, 0]
    regions = [{"id": name, "kind": kind, "value": value, "solid": "part",
                "selector": {"type": "faces", "ids": np.flatnonzero((x == at).all(axis=1)).tolist()}}
               for name, kind, value, at in (("wall", "fixed", None, 0), ("end", "force", list(force), 40))]
    return {"units": "mm", "solids": [{"id": "part", "kind": "mesh", "file": "part.obj", "material": "steel"}], "csg": "part",
            "domain": {"origin": [-5, -5, -5], "size": [50, 30, 20], "elements": [20, 12, 8]}, "regions": regions}


@pytest.mark.parametrize("force, notch, axes", [
    ((0, 0, -100), None, [1]),
    ((-100, 0, 0), None, [1, 2]),
    ((0, -100, 0), None, [2]),
    # A block out of one side, and one through the middle.
    ((0, 0, -100), [[10, -1, -1], [20, 5, 11]], []),
    ((0, 0, -100), [[10, 5, -1], [20, 15, 11]], [1]),
], ids=["bending", "pull", "sideways", "notch", "window"])
def test_mirror_planes(tmp_path, force, notch, axes):
    assert mirror_axes(part(tmp_path, force, notch), tmp_path) == axes


def test_a_support_on_one_side_has_no_mirror_plane(tmp_path):
    design = part(tmp_path)
    design["regions"][0]["selector"]["ids"].pop()
    assert mirror_axes(design, tmp_path) == []


def test_one_half_is_solved_with_half_of_the_force(tmp_path):
    design = part(tmp_path)
    half = grid(design, tmp_path, [1])
    low, size, count = (np.array(half["domain"][name]) for name in ("origin", "size", "elements"))
    cell = size / count
    # The grid ends in the mirror plane y = 10, and no other face of the part is close to a grid plane.
    assert low[1] + size[1] == pytest.approx(10)
    for axis, faces in enumerate(((0, 40), (0,), (0, 10))):
        for face in faces:
            assert 0.24 < (face - low[axis]) / cell[axis] % 1 < 0.76
    assert 2 < cell.min() and cell.max() <= 2.5
    held, end, mirror = half["regions"]
    assert end["value"] == [0, 0, -50] and mirror["value"] == [None, 0.0, None] and mirror["keep"] is False
    # The design itself is unchanged.
    assert design == json.loads(json.dumps(part(tmp_path)))


def test_two_halves_make_a_closed_surface():
    box = trimesh.creation.box(bounds=[[0, 0, 0], [40, 10, 10]])
    design = {"domain": {"origin": [-5, -5, -5], "size": [50, 15, 20]}}
    both = whole(Surface(np.array(box.vertices), np.array(box.faces, dtype=np.int64)), design, [1])
    mesh = trimesh.Trimesh(both.vertices, both.faces, process=False)
    assert mesh.is_watertight and mesh.volume == pytest.approx(8000)
    assert mesh.bounds.tolist() == [[0, 0, 0], [40, 20, 10]]
