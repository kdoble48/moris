"""Runs the examples in Moris and compares with known solutions.

Set MORIS_COMPILER to the compiler with the flags Moris was built with, and MORIS_BIN to the moris executable.
"""

import json
import os
import re
import shlex
import subprocess
from pathlib import Path

import pytest

from moris_cad.cases import build_case, compile_case

EXAMPLES = Path(__file__).parents[1] / "examples"

pytestmark = pytest.mark.skipif(not (os.environ.get("MORIS_COMPILER") and os.environ.get("MORIS_BIN")),
                                reason="MORIS_COMPILER and MORIS_BIN are not set")


def run(template, design, folder, **options):
    """Criteria by name."""
    manifest = build_case(template, design, folder, options)
    compile_case(folder, shlex.split(os.environ["MORIS_COMPILER"]))
    # Moris resolves relative paths with $PWD, which cwd alone does not change.
    result = subprocess.run([os.environ["MORIS_BIN"], *manifest["run"][1:]], cwd=folder,
                            env={**os.environ, "PWD": str(folder)}, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout[-2000:]
    assert (folder / manifest["outputs"][0]["path"]).is_file()
    values = re.findall(r"IQI values: \(([^)]*)\)", result.stdout)
    return dict(zip(manifest["criteria"], map(float, values[-1].split(",")))) if values else {}


def test_cantilever_energy_matches_beam_theory(tmp_path):
    values = run("linear_elasticity", EXAMPLES / "cantilever.json", tmp_path)
    force, length, stiffness, shear = 1000.0, 1.0, 210e9 * 0.1**4 / 12, 5 / 6 * 210e9 / 2.6 * 0.1**2
    energy = force**2 * (length**3 / (3 * stiffness) + length / shear) / 2
    assert values["IQIStrainEnergy"] == pytest.approx(energy, rel=0.03)
    assert values["IQIVolume"] == pytest.approx(0.01, rel=1e-6)
    assert values["IQIArea_tip"] == pytest.approx(0.01, rel=1e-6)


def test_total_force_on_a_mesh_face(tmp_path):
    """A steel bar as a closed mesh, off the grid. The force and the loaded area must not depend on the grid."""
    trimesh = pytest.importorskip("trimesh")
    bar = trimesh.creation.box(extents=(0.8, 0.1, 0.1))
    bar.export(tmp_path / "bar.obj")
    x = bar.triangles_center[:, 0]
    faces = {side: [int(i) for i in (abs(x - end) < 1e-9).nonzero()[0]] for side, end in (("held", -0.4), ("pulled", 0.4))}
    design = {
        "schema": "moris-cad/1", "name": "bar", "units": "m", "dimension": 3,
        "solids": [{"id": "bar", "kind": "mesh", "file": "bar.obj", "material": "steel"}], "csg": "bar",
        "regions": [{"id": "held", "kind": "fixed", "solid": "bar", "value": [0, None, None],
                     "selector": {"type": "face_ids", "ids": faces["held"]}},
                    {"id": "corner", "kind": "fixed", "solid": "bar",
                     "selector": {"type": "sphere", "center": [-0.4, 0, 0], "radius": 0.03}},
                    {"id": "pulled", "kind": "force", "solid": "bar", "value": [1e5, 0, 0],
                     "selector": {"type": "face_ids", "ids": faces["pulled"]}}],
        "domain": {"origin": [-0.4617, -0.0823, -0.0771], "size": [0.92, 0.16, 0.16], "elements": [23, 4, 4]},
    }
    (tmp_path / "design.json").write_text(json.dumps(design))
    values = run("linear_elasticity", tmp_path / "design.json", tmp_path / "run")
    assert values["IQIArea_pulled"] == pytest.approx(0.01, rel=1e-5)
    # F^2 L / 2 E A. The small support in the middle of the held end only stops sliding.
    assert values["IQIStrainEnergy"] == pytest.approx(1e10 * 0.8 / (2 * 210e9 * 0.01), rel=0.01)


def test_heated_bar_matches_the_exact_solution(tmp_path):
    netcdf = pytest.importorskip("netCDF4")
    assert run("heat_conduction", EXAMPLES / "heated_bar.json", tmp_path)["IQIVolume"] == pytest.approx(0.2, rel=1e-6)
    with netcdf.Dataset(tmp_path / "heated_bar.exo") as file:
        names = ["".join(c.decode() for c in row.compressed()).strip("\0 ") for row in file["name_nod_var"][:]]
        temperature = file[f"vals_nod_var{names.index('TEMP') + 1}"][-1]
        exact = 20.0 + 5000.0 / 50.0 * file["coordx"][:]
    used = temperature == temperature  # Nodes outside the bar are NaN.
    assert used.any() and abs(temperature[used] - exact[used]).max() < 1e-6


@pytest.mark.parametrize("load", ["traction", "force"])
def test_optimization_gradients_match_finite_differences(tmp_path, load):
    h5py = pytest.importorskip("h5py")
    design = json.loads((EXAMPLES / "short_cantilever.json").read_text())
    design["domain"]["elements"] = [12, 6]
    design["regions"][1]["kind"] = load
    # Without the perimeter term, whose gradient is not exact where the free edge meets a pad. See NOTES.md.
    run("compliance_minimization", design, tmp_path, algorithm="sweep", perimeter_penalty=0.0)
    with h5py.File(tmp_path / "short_cantilever_sweep.hdf5") as file:
        for name in ("objective", "constraint"):
            analytical = file[f"{name}_gradients eval_1-1 analytical"][:]
            differences = file[f"{name}_gradients eval_1-1 epsilon_1-1 fd_central"][:]
            assert abs(differences).max() > 1e-3
            assert abs(analytical - differences).max() < 1e-4 * abs(differences).max()
