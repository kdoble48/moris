"""The material that stays around holes, loads and supports."""

import json
import math

import pytest

from moris_cad.run.job import JobError, load_job
from moris_cad.run.keep import hole_regions, kept_share
from moris_cad.run.pipeline import _add_job
from moris_cad.step.importer import import_step

from .test_run import EXAMPLES, bracket


@pytest.fixture
def model(tmp_path):
    """The bracket with two through holes of the same size, as a design and its folder."""
    found = import_step(EXAMPLES / "bracket.step", tmp_path, grid_size=2.5, units="mm")
    return _add_job(tmp_path, found, load_job(bracket()))[0], tmp_path


def _faces(model):
    design, folder = model
    return folder / design["solids"][0]["step"]["faces"]


def _radius(model):
    return json.loads(_faces(model).read_text())["holes"][0]["radius"]


def test_holes_of_one_size_are_one_region(model):
    region, = hole_regions(*model, 3)
    # The ring is three hole diameters wide outside, so one diameter of material stays all around.
    assert region["kind"] == "keep" and region["value"] == pytest.approx(2 * _radius(model)) and len(region["selector"]["ids"]) == 192
    assert hole_regions(*model, 0) == []
    for ring in (1, -2, "3", True):
        with pytest.raises(JobError, match="keep_holes"):
            hole_regions(*model, ring)


def test_a_counterbore_gets_the_ring_of_the_bolt(model):
    design, folder = model
    path, radius = _faces(model), _radius(model)
    faces = json.loads(path.read_text())
    # Make the first hole twice as wide, once on an axis of its own and once on that of the other hole.
    faces["holes"][0]["radius"] = 2 * radius
    path.write_text(json.dumps(faces))
    assert [region["value"] for region in hole_regions(design, folder, 3)] == pytest.approx([2 * radius, 4 * radius])
    faces["holes"][0]["center"] = [65, 20, 12]
    path.write_text(json.dumps(faces))
    assert [region["value"] for region in hole_regions(design, folder, 3)] == pytest.approx([2 * radius])


def test_the_share_that_stays(model):
    design, folder = model
    pads = 5 * 40 * 40 + 5 * 40 * 10
    volume = 32000 + 12000 - 2 * math.pi * _radius(model) ** 2 * 10
    assert kept_share(design, folder) == pytest.approx(pads / volume, rel=0.05)
    design["regions"] += hole_regions(design, folder, 2.5)
    radius = _radius(model)
    rings = 2 * math.pi * ((2.5 * radius) ** 2 - radius**2) * 10
    assert kept_share(design, folder) == pytest.approx((pads + rings) / volume, rel=0.05)
