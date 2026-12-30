"""The command with a stand-in for Moris, and with the real one if MORIS_BIN is set."""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

from moris_cad.results.tests import exodus_files
from moris_cad.run import picture
from moris_cad.run.__main__ import main
from moris_cad.run.job import JobError, load_job
from moris_cad.run.pipeline import run_part
from moris_cad.run.report import load_text, number
from moris_cad.run.results import read_result

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

# Reports the areas of the CAD part times SCALE and copies a finished result, as Moris would.
FAKE = """
import json, os, shutil, sys
case = json.load(open("case.json"))
scale = float(os.environ.get("SCALE", 1))
sets = [{"name": region["mesh_set_names"][0], "measure": scale * region["expected_area"]} for region in case["regions"]]
report = {"criteria": [294.0, 1.0, 1.0]}
if "--check-geometry" in sys.argv:
    report = {"geometry": {"phases": [{"phase": 1, "measure": scale * float(os.environ["VOLUME"])}], "sets": sets, "findings": []}}
else:
    shutil.copy(os.environ["RESULT"], case["outputs"][0]["path"])
json.dump(report, open("run.json", "w"))
sys.exit(int(os.environ.get("CODE", 0)))
"""


@pytest.fixture
def moris(tmp_path, monkeypatch):
    """The command of the stand-in. Its result is a block with a stress of 50 MPa in one element and 10 MPa in the others."""
    coords, conn = exodus_files.hex_grid(8, 4, 1, (80.0, 40.0, 10.0))
    stress = np.full((1, len(conn)), 10.0)
    stress[0, 3] = 50.0
    down = -0.6 * (coords[:, 0] / 80)[None]
    exodus_files.write(tmp_path / "result.exo", coords, [("part", "HEX8", conn)], times=[0.0], elemental={"VON_MISES": [stress]},
                       nodal={"UX": 0 * down, "UY": 0 * down, "UZ": down})
    (tmp_path / "fake.py").write_text(FAKE)
    monkeypatch.setenv("RESULT", str(tmp_path / "result.exo"))
    monkeypatch.setenv("VOLUME", "43525")
    return [sys.executable, str(tmp_path / "fake.py")]


def bracket(**changes):
    return json.loads((EXAMPLES / "bracket.json").read_text()) | changes


def test_every_fault_of_a_job_is_reported_at_once():
    with pytest.raises(JobError) as error:
        load_job({"cell_size": -1, "cells": 3, "regions": [
            {"id": "a", "kind": "force", "faces": {"side": 1}}, {"id": "a", "kind": "glued", "value": 1}]})
    for text in ("unknown entry 'cells'", "'material' is missing", "cell_size must be", "its own id", "a force needs a value",
                 "unknown face filter 'side'", "kind must be one of", "faces must have at least one", "no region of kind fixed"):
        assert text in str(error.value)


def test_a_job_file_that_cannot_be_read(tmp_path):
    with pytest.raises(JobError, match="cannot read"):
        load_job(tmp_path / "none.json")
    (tmp_path / "bad.json").write_text("{")
    with pytest.raises(JobError, match="not JSON"):
        load_job(tmp_path / "bad.json")


def test_from_the_step_file_to_the_report(tmp_path, moris):
    steps = []
    report = run_part(EXAMPLES / "bracket.step", bracket(), tmp_path / "out", command=moris, say=steps.append)
    assert report["largest_stress_MPa"] == pytest.approx(50) and report["largest_displacement_mm"] == pytest.approx(0.6)
    assert report["strain_energy_J"] == pytest.approx(0.294) and not report["warnings"]
    wall, end = report["regions"]
    assert len(wall["faces"]) == 1 and sum(place["area"] for place in wall["places"]) == pytest.approx(1600)
    assert end["places"][0]["center"] == pytest.approx([80, 20, 5]) and end["places"][0]["normal"] == pytest.approx([1, 0, 0])
    # No compiler is needed: the input is XML.
    assert report["files"]["input"] == "case/bracket.xml" and (tmp_path / "out/case/bracket.xml").is_file()
    assert json.loads((tmp_path / "out/report.json").read_text()) == report
    assert "total force, 1,000 N" in (tmp_path / "out/report.md").read_text()
    assert (tmp_path / "out/result.png").read_bytes().startswith(b"\x89PNG") and len(steps) == 5


def test_a_mesh_that_differs_from_the_part_is_reported(tmp_path, moris, monkeypatch):
    monkeypatch.setenv("SCALE", "0.9")
    report = run_part(EXAMPLES / "bracket.step", bracket(), tmp_path / "out", command=moris)
    assert len(report["warnings"]) == 3 and "-10.0% volume" in report["warnings"][0]
    assert "-10.0% area" in report["warnings"][1] and report["warnings"][1] in (tmp_path / "out/report.md").read_text()


def test_faults_of_the_run_have_a_message(tmp_path, moris, monkeypatch, capsys):
    regions = bracket()["regions"]
    regions[1]["faces"] = {"radius": 77}
    with pytest.raises(JobError, match=r"region 'end': no face .* matches .*77"):
        run_part(EXAMPLES / "bracket.step", bracket(regions=regions), tmp_path / "a", command=moris)
    with pytest.raises(JobError, match="unobtainium"):
        run_part(EXAMPLES / "bracket.step", bracket(material="unobtainium"), tmp_path / "b", command=moris)
    monkeypatch.setenv("CODE", "3")
    with pytest.raises(JobError, match="exited with code 3"):
        run_part(EXAMPLES / "bracket.step", bracket(), tmp_path / "c", command=moris)
    assert main([str(tmp_path / "none.step"), str(EXAMPLES / "bracket.json"), "--out", str(tmp_path / "d")]) == 1
    assert "none.step" in capsys.readouterr().err


def test_only_an_earlier_run_is_replaced(tmp_path, moris):
    out = tmp_path / "out"
    (out / "model").mkdir(parents=True)
    (out / "model/mine.txt").write_text("keep")
    for overwrite in (False, True):
        with pytest.raises(JobError, match="has other files in it"):
            run_part(EXAMPLES / "bracket.step", bracket(), out, command=moris, overwrite=overwrite)
    # A person's own job file does not make it the folder of an earlier run.
    for name in ("job.json", "report.md", "moris-cad-run.json"):
        (out / name).write_text("{}")
        with pytest.raises(JobError, match="has other files in it"):
            run_part(EXAMPLES / "bracket.step", bracket(), out, command=moris, overwrite=True)
    assert (out / "model/mine.txt").read_text() == "keep" and (out / "report.md").read_text() == "{}"
    second = tmp_path / "second"
    run_part(EXAMPLES / "bracket.step", bracket(), second, command=moris)
    (second / "notes.txt").write_text("keep")
    with pytest.raises(JobError, match="earlier run"):
        run_part(EXAMPLES / "bracket.step", bracket(), second, command=moris)
    run_part(EXAMPLES / "bracket.step", bracket(), second, command=moris, overwrite=True)
    assert (second / "notes.txt").read_text() == "keep"
    # A run that failed can be replaced too.
    with pytest.raises(JobError, match="unobtainium"):
        run_part(EXAMPLES / "bracket.step", bracket(material="unobtainium"), second, command=moris, overwrite=True)
    run_part(EXAMPLES / "bracket.step", bracket(), second, command=moris, overwrite=True)


def test_stress_at_the_nodes_is_used_when_the_result_has_it(tmp_path):
    coords, conn = exodus_files.hex_grid(4, 2, 1, (40.0, 20.0, 10.0))
    average = {"VON_MISES": [np.full((1, len(conn)), 7.0)]}
    still = {name: np.zeros((1, len(coords))) for name in ("UX", "UY", "UZ")}
    for name, nodal in (("averages", still), ("nodes", still | {"VON_MISES_NODAL": coords[:, 0][None]})):
        exodus_files.write(tmp_path / f"{name}.exo", coords, [("part", "HEX8", conn)], times=[0.0], elemental=average, nodal=nodal)
    averages, nodes = (read_result(tmp_path / f"{name}.exo", 1e-3) for name in ("averages", "nodes"))
    assert averages.stress.shape == (len(averages.corners),) and np.allclose(averages.stress, 7.0)
    # Newton per square millimetre is megapascal, so the value at a corner is its x.
    assert np.allclose(nodes.stress, nodes.corners[..., 0])
    assert averages.largest_stress == nodes.largest_stress == pytest.approx(7.0)


def test_values_at_the_corners_are_blended():
    corners = np.array([[[0, 0, 0], [1, 0, 0], [1, 1, 0]], [[0, 0, 0], [1, 1, 0], [0, 1, 0]]], float)
    value = lambda x, y: 3 * x - 2 * y + 5  # noqa: E731
    skin = picture.Skin(corners, value(corners[..., 0], corners[..., 1]), np.ones((2, 3), bool))
    low, scale = np.array([-0.1, -0.1]), 100.0
    owner, _ = picture.rasterize(skin, np.eye(3), low, scale, (120, 120))
    rows, columns = np.nonzero(owner >= 0)
    x, y = (columns + 0.5) / scale + low[0], (rows + 0.5) / scale + low[1]
    # A linear field comes out exactly, also across the edge between the triangles.
    assert np.allclose(picture.blend(skin.values, (corners[..., :2] - low) * scale, owner), value(x, y), atol=1e-6)
    assert np.array_equal(picture.blend(np.array([1.0, 2.0]), corners[..., :2], owner), np.array([1.0, 2.0])[owner[rows, columns]])


def test_the_nearer_triangle_is_drawn():
    def square(z):
        return [[[0, 0, z], [1, 0, z], [1, 1, z]], [[0, 0, z], [1, 1, z], [0, 1, z]]]

    corners = np.array(square(0.0) + square(1.0) + [t[::-1] for t in square(2.0)], float)
    skin = picture.Skin(corners, np.arange(6.0), np.tile([True, True, False], (6, 1)))
    owner, edge = picture.rasterize(skin, np.eye(3), np.array([-0.1, -0.1]), 100.0, (120, 120))
    assert set(np.unique(owner)) == {-1, 2, 3}  # not the one behind, and not the one that faces away
    assert np.count_nonzero(owner >= 0) == pytest.approx(10000, rel=0.03)
    assert edge[60, 109] and not edge[40, 80]


def test_a_label_finds_free_space():
    taken = np.zeros((600, 1000), bool)
    taken[200:400, 300:990] = True
    for place in ((310, 300), (985, 390), (650, 210)):
        spot, half = picture._beside(taken, np.array(place, float), np.array([1.0, 0.0]), 10), picture._text_size(10, 1000)
        low, high = (spot - half).astype(int), (spot + half).astype(int)
        assert (low >= 0).all() and (high <= [1000, 600]).all() and not taken[low[1]:high[1], low[0]:high[0]].any()


def test_numbers_have_units_and_no_exponents():
    assert [number(value) for value in (0, 0.05238, 67.83, 12000)] == ["0", "0.0524", "67.8", "12,000"]
    assert load_text({"kind": "force", "value": [3000, 4000, 0]}, "mm") == "5,000 N"
    assert load_text({"kind": "pressure", "value": 2.5}, "mm") == "2.5 N/mm²"


# Strain energy in J and largest movement in mm on cells of 2.5 mm. The test takes 4 mm to be faster.
@pytest.mark.skipif(not os.environ.get("MORIS_BIN"), reason="needs Moris: set MORIS_BIN")
@pytest.mark.parametrize("name, energy, movement", [("bracket", 0.287, 0.585), ("plate", 0.314, 0.0524), ("crank", 0.472, 0.823)])
def test_reference_parts_in_moris(tmp_path, name, energy, movement):
    job = json.loads((EXAMPLES / f"{name}.json").read_text()) | {"cell_size": 4}
    report = run_part(EXAMPLES / f"{name}.step", job, tmp_path / "out", timeout=600)
    volume = report["geometry"]["volume"]
    assert volume["mesh"] == pytest.approx(volume["cad"], rel=0.005)
    assert all(area["mesh"] == pytest.approx(area["cad"], rel=0.02) for area in report["geometry"]["areas"].values())
    assert report["strain_energy_J"] == pytest.approx(energy, rel=0.05)
    assert report["largest_displacement_mm"] == pytest.approx(movement, rel=0.05)
