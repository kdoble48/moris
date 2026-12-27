"""The thickness of walls, and which of them an optimization can hold."""

import json

import numpy as np
import pytest
import trimesh

from moris_cad.reconstruct.export import write_obj
from moris_cad.run.walls import too_thin, wall_thickness

from .test_finish import surface


def test_the_thickness_is_measured_between_opposite_faces():
    points, thickness = wall_thickness(trimesh.creation.box(bounds=[[0, 0, 0], [40, 20, 3]]))
    flat = np.isclose(points[:, 2], 0) | np.isclose(points[:, 2], 3)
    assert thickness[flat] == pytest.approx(3, abs=1e-2) and thickness[~flat].min() > 19


@pytest.fixture
def check(tmp_path):
    """Checks a block of 60 x 40 x 20 mm on 2 mm cells, with a fin on top that is as thick as asked for."""
    def run(fin, length=60, regions=(), radius=None, scale=1.0):
        part = surface(([0, 0, 0], [60, 40, 20]), ([0, 10, 19], [length, 10 + fin, 60]))
        part.vertices *= scale
        write_obj(tmp_path / "part.obj", part)
        design = {"units": "mm", "solids": [{"id": "part", "file": "part.obj"}], "csg": "part", "regions": list(regions),
                  "domain": {"size": [80 * scale, 60 * scale, 80 * scale], "elements": [40, 30, 40]}}
        (tmp_path / "design.json").write_text(json.dumps(design))
        top = np.flatnonzero((np.array(part.vertices)[part.faces][:, :, 2] > 59 * scale).all(1)).tolist()
        for region in regions:
            region["selector"] = {"type": "face_ids", "ids": top}
        return too_thin(design, tmp_path, None, radius)
    return run


def test_a_part_with_thin_walls_is_refused(check):
    refused, text = check(6)
    assert refused and "one of 6 mm" in text and "3 cells of 2 mm" in text and "less than 4 cells" in text and "cell_size of 1.5 mm" in text
    # The same part in meters, although the text says mm.
    assert "cell_size of 0.0015 mm" in check(6, scale=1e-3)[1]
    # Four cells are enough, and so are three with less smoothing.
    assert check(8) == (False, "") and check(6, radius=3) == (False, "")


def test_a_few_thin_walls_are_a_warning(check):
    refused, text = check(6, length=8)
    assert not refused and "too thin to optimize" in text


def test_walls_that_stay_anyway_do_not_count(check):
    assert check(6, regions=[{"id": "top", "kind": "keep", "solid": "part", "value": 45}]) == (False, "")
