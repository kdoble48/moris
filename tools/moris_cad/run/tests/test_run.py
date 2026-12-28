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

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"

# Material and removed volume and the area between them, of every design of an optimization, in mm3 and mm2.
VOLUMES = [28000, 15000, 1600]

# Reports the areas of the CAD part times SCALE and copies a finished result, as Moris would.
FAKE = """
import json, os, shutil, sys
case = json.load(open("case.json"))
scale = float(os.environ.get("SCALE", 1))
sets = [{"name": region["mesh_set_names"][0], "measure": scale * region["expected_area"]} for region in case["regions"]]
report = {"criteria": [294.0, 1.0, 1.0]}
if "--check-geometry" in sys.argv:
    report = {"geometry": {"phases": [{"phase": 1, "measure": scale * float(os.environ["VOLUME"])}], "sets": sets, "findings": []}}
elif "--status" in sys.argv:
    energies = json.loads(os.environ.get("ENERGIES", "[600, 700, 500]"))
    with open(sys.argv[sys.argv.index("--status") + 1], "w") as status:
        for i, energy in enumerate(energies):
            values = {"names": ["IQIStrainEnergy", "IQIVolume", "IQIVolumeRemoved", "IQIPerimeter"], "values": [energy, *VOLUMES]}
            status.write(json.dumps({"event": "criteria", "iteration": i, **values}) + "\\n")
            # Only the last design has the shape that is right.
            shutil.copy(os.environ["RESULT" if i == len(energies) - 1 else "EARLY"], f"{case['name']}.exo.e-s.{i + 1:04}")
else:
    shutil.copy(os.environ["RESULT"], case["outputs"][0]["path"])
json.dump(report, open("run.json", "w"))
sys.exit(int(os.environ.get("CODE", 0)))
""".replace("VOLUMES", str(VOLUMES))

# Writes an empty library, the last argument of the command.
COMPILER = [sys.executable, "-c", "import sys; open(sys.argv[-1], 'w')"]


@pytest.fixture
def moris(tmp_path, monkeypatch):
    """The command of the stand-in. Its result is a block with a stress of 50 MPa in one element and 10 MPa in the others."""
    coords, conn = exodus_files.hex_grid(32, 16, 4, (80.0, 40.0, 10.0))
    stress = np.full((1, len(conn)), 10.0)
    stress[0, 3] = 50.0
    down = -0.6 * (coords[:, 0] / 80)[None]
    exodus_files.write(tmp_path / "result.exo", coords, [("HMR_dummy_n_p1", "HEX8", conn)], times=[0.0], elemental={"VON_MISES": [stress]},
                       nodal={"UX": 0 * down, "UY": 0 * down, "UZ": down})
    exodus_files.write(tmp_path / "early.exo", 0.5 * coords, [("HMR_dummy_n_p1", "HEX8", conn)])
    (tmp_path / "fake.py").write_text(FAKE)
    monkeypatch.setenv("EARLY", str(tmp_path / "early.exo"))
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


SETTLED = "[900, 700, 501, 500, 500, 500, 500, 500, 500, 500, 500, 500]"


def optimized(tmp_path, moris, **options):
    return run_part(EXAMPLES / "bracket.step", bracket(optimize={"volume_fraction": 0.7, "symmetry": False, **options}), tmp_path / "out",
                    command=moris, compiler=COMPILER)["optimized"], (tmp_path / "out/report.md").read_text()


def test_a_settled_optimization_becomes_a_part(tmp_path, moris, monkeypatch):
    monkeypatch.setenv("ENERGIES", SETTLED)
    best, text = optimized(tmp_path, moris, skin=0.3)
    assert best["unfinished"] == [] and best["skin"] == 0.75
    assert [step["strain_energy_J"] for step in best["history"]][:3] == pytest.approx([0.9, 0.7, 0.501])
    # The volume of the part to be made, which is thicker than what was solved.
    assert best["history"][-1]["volume"] == 28000 + 0.75 * 1600
    # The last design is a block of 80 x 40 x 10 mm. The CAD part cuts its two holes of 5.5 mm, and leaves room to get thicker only at the upright.
    assert best["geometry"]["volume"]["cad"] == pytest.approx(31525, rel=0.01)
    assert best["largest_stress_MPa"] == pytest.approx(50)
    # The faces are still those of the CAD file.
    assert best["geometry"]["areas"]["end"]["cad"] == pytest.approx(400) and best["neck"] >= 3.5
    assert best["kept"] == pytest.approx(0.32, abs=0.02) and "a ring of 3 hole diameters around every round hole" in text
    assert "## Optimized shape" in text and "| Result | Full part | Optimized |" in text
    for name in ("result.png", "optimized.png", "history.png", "clean/optimized.stl", "clean/optimized.3mf"):
        assert (tmp_path / "out" / name).stat().st_size > 1000


@pytest.mark.parametrize("energies, options, reason", [
    ("[900, 700, 500]", {}, "still moved by 80.0% over the last 3 designs"),
    ("[900, 599, 590, 580, 570, 560, 550, 540, 530, 520, 510, 500]", {}, "still moved by 18.0% over the last 10 designs"),
    (SETTLED, {"volume_fraction": 0.5}, "30% more material than asked for"),
], ids=["short", "moving", "volume"])
def test_an_unfinished_shape_is_never_called_optimized(tmp_path, moris, monkeypatch, energies, options, reason):
    monkeypatch.setenv("ENERGIES", energies)
    best, text = optimized(tmp_path, moris, **options)
    assert len(best["unfinished"]) == 1 and reason in best["unfinished"][0] and reason in text
    assert "## Unfinished shape, do not use" in text and "| Unfinished |" in text and "ptimized shape" not in text
    names = {path.name for path in (tmp_path / "out").rglob("*")}
    assert {"unfinished.png", "unfinished.stl"} <= names and not {"optimized.png", "optimized.stl"} & names


@pytest.mark.parametrize("energies", ["[600, 700, 4e9]", "[3e9, 4.6e9, 2.9e9]"], ids=["later", "from the start"])
def test_a_part_that_comes_apart_is_reported(tmp_path, moris, monkeypatch, energies):
    monkeypatch.setenv("ENERGIES", energies)
    best, text = optimized(tmp_path, moris, skin=0.3)
    assert "came apart" in best["unfinished"][0] and "geometry" not in best and "came apart" in text


def test_an_optimization_needs_a_compiler(tmp_path, moris, monkeypatch):
    monkeypatch.delenv("MORIS_COMPILER", raising=False)
    with pytest.raises(JobError, match="set MORIS_COMPILER"):
        run_part(EXAMPLES / "bracket.step", bracket(optimize={}), tmp_path / "out", command=moris)
    assert not (tmp_path / "out").exists()
    with pytest.raises(JobError, match="does not compile"):
        run_part(EXAMPLES / "bracket.step", bracket(optimize={}), tmp_path / "out", command=moris, compiler=["false"])
    with pytest.raises(JobError, match="optimize must be an object"):
        load_job(bracket(optimize=True))


def test_the_solved_design_has_the_rings(tmp_path, moris, monkeypatch):
    monkeypatch.setenv("ENERGIES", SETTLED)
    optimized(tmp_path, moris)
    code = (tmp_path / "out/shape/bracket.cpp").read_text()
    assert "Distance_holes_1( aCoordinates ) - 5.5" in code and "Distance_end( aCoordinates ) - 5.0" in code


def test_material_that_has_to_stay_can_be_too_much(tmp_path, moris):
    with pytest.raises(JobError, match="already 32% of the part, so volume_fraction 0.3 is too small"):
        optimized(tmp_path, moris, volume_fraction=0.3)


def test_walls_that_are_too_thin_to_optimize_are_refused_before_the_first_run(tmp_path, moris):
    job = json.loads((EXAMPLES / "crank.json").read_text()) | {"optimize": {"volume_fraction": 0.6}}
    with pytest.raises(JobError, match="too thin to optimize, such as one of 2.8. mm .* 1.1 cells of 2.5 mm"):
        run_part(EXAMPLES / "crank.step", job, tmp_path / "out", command=moris, compiler=COMPILER)
    assert not (tmp_path / "out/case").exists()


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
