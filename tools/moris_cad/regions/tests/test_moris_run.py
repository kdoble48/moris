"""Runs only with a Moris executable: ``MORIS_BIN=/path/to/moris pytest ...``."""

import json
import os

import pytest

from moris_cad.regions import moris_check
from moris_cad.regions.obj import write_obj
from moris_cad.regions.tests import shapes

MORIS = os.environ.get("MORIS_BIN")
pytestmark = pytest.mark.skipif(not MORIS, reason="set MORIS_BIN to a moris executable")


def _design(tmp_path, v, f, regions):
    pytest.importorskip("netCDF4")
    write_obj(tmp_path / "body.obj", v, f)
    design = {
        "schema": "moris-cad/1", "name": "check", "units": "m", "dimension": 3,
        "solids": [{"id": "body", "kind": "mesh", "file": "body.obj"}], "regions": regions,
        # the origin is shifted so that no grid plane lies on a flat face of the body
        "domain": {"origin": [-1.537, -1.021, -0.813], "size": [3.1, 2.05, 1.65], "elements": [30, 20, 16]},
    }
    (tmp_path / "design.json").write_text(json.dumps(design))
    return tmp_path / "design.json"


def test_bar_side_sets_exist_where_painted(tmp_path):
    v, f = shapes.box([0, 0, 0], [2.0, 1.0, 0.6], 4)
    regions = [
        {"id": "clamp", "kind": "fixed", "solid": "body",
         "selector": {"type": "plane", "point": [-1, 0, 0], "normal": [-1, 0, 0], "tol": 1e-6}},
        {"id": "push", "kind": "traction", "solid": "body",
         "selector": {"type": "box", "min": [0.49, -0.26, 0.29], "max": [1.01, 0.26, 0.31]}},
    ]
    report = moris_check.run_check(str(_design(tmp_path, v, f, regions)), MORIS, str(tmp_path / "run"))
    assert report["exit_code"] == 0 and report["names_found"], report
    assert report["unexpected"] == []
    assert report["regions"]["clamp"]["side_sets"] == ["iside_b0_0_b1_2"]
    assert report["regions"]["push"]["side_sets"] == ["iside_b0_0_b1_3"]
    h = 3.1 / 30
    for r in report["regions"].values():
        # the signed-distance route rounds edges by about one element
        assert 0.8 < r["area_ratio"] < 1.05 and r["max_distance_to_patch"] < 0.5 * h, r


def test_bracket_with_hole(tmp_path):
    """Needs a Moris whose ray cast handles concave parts (fixed by the geometry-query work)."""
    v, f, wall = shapes.plate_with_hole(size=(2.0, 1.0, 0.6), radius=0.3, segments=48)
    regions = [
        {"id": "clamp", "kind": "fixed", "solid": "body",
         "selector": {"type": "plane", "point": [-1, 0, 0], "normal": [-1, 0, 0], "tol": 1e-6}},
        {"id": "bore", "kind": "heat_flux", "solid": "body", "selector": {"type": "face_ids", "ids": wall.tolist()}},
    ]
    report = moris_check.run_check(str(_design(tmp_path, v, f, regions)), MORIS, str(tmp_path / "run"))
    assert report["exit_code"] == 0 and report["names_found"], report
    if report["regions"]["clamp"]["max_distance_to_patch"] > 0.15:
        pytest.xfail("this Moris build meshes the drilled body wrong (ray-cast defect on concave parts)")
    assert report["regions"]["clamp"]["area_ratio"] > 0.8
    assert report["regions"]["bore"]["area_ratio"] > 0.6
