"""Read the measured numbers of the example pages from the output of the runs, into results/<page>.json.

usage: python doc/examples/exa/measure.py RUNS [PAGE ...]     default: all pages

RUNS holds one folder per run, with the deck's output and the printed log in the file "log". Each function below lists its
runs. "as it is" means the example's test, for example: ctest -R CAD_Cylinder_Hole_Radius. For the others, make the change
in the deck, compile it and run the same test. Its checks can fail then, because they belong to the unchanged deck.
doc/tests/test_example_numbers.py compares the pages with the results files. Needs numpy and netCDF4.
"""

import json
import re
import sys
from pathlib import Path

import netCDF4
import numpy as np

ROOT = Path(__file__).resolve().parents[3]


def cad_cylinder_hole_radius(runs):
    """cylinder: as it is. cylinder_fine: 40 x 20 x 4 elements."""
    results = {}
    for run in ("cylinder", "cylinder_fine"):
        last = max((runs / run).glob("ADV_Alg_1_Iter_*.hdf5"), key=lambda file: int(re.findall(r"\d+", file.stem)[-1]))
        results[run] = {"radius": float(np.ravel(netCDF4.Dataset(last)["ADVs"][:])[0])}
    return results


def laplace_2d_cell_agglomeration(runs):
    """laplace: as it is. laplace_plain: tUseCellAgglomeration = false."""
    results = {}
    for run in ("laplace", "laplace_plain"):
        for order in ("Linear", "Quadratic"):
            row, column, value = np.loadtxt(runs / run / f"Laplace_Cell_Agglomeration_{order}.0.0.jac.dat", unpack=True)
            matrix = np.zeros((int(row.max()), int(column.max())))
            np.add.at(matrix, (row.astype(int) - 1, column.astype(int) - 1), value)
            results[f"{run}_{order.lower()}"] = {
                "unknowns": len(matrix),
                "negative_eigenvalues": int((np.linalg.eigvalsh((matrix + matrix.T) / 2) < 0).sum()),
                "condition_number": float(np.linalg.cond(matrix)),
            }
    return results


def stk_xtk_heatconduction(_runs):
    """No run: the size of the square in the mesh file."""
    mesh = netCDF4.Dataset(ROOT / "projects/EXA/thermal/diffusion/STK_XTK_HeatConduction/STK_XTK_HeatConduction.g")
    return {"mesh": {axis: [float(mesh[f"coord{axis}"][:].min()), float(mesh[f"coord{axis}"][:].max())] for axis in "xy"}}


MEASURE = {
    "CAD_Cylinder_Hole_Radius": cad_cylinder_hole_radius,
    "Laplace_2D_Cell_Agglomeration": laplace_2d_cell_agglomeration,
    "STK_XTK_HeatConduction": stk_xtk_heatconduction,
}

if __name__ == "__main__":
    folder = Path(__file__).with_name("results")
    folder.mkdir(exist_ok=True)
    for page in sys.argv[2:] or MEASURE:
        rows = [f' "{run}": {json.dumps(values)}' for run, values in MEASURE[page](Path(sys.argv[1])).items()]
        (folder / f"{page}.json").write_text("{\n" + ",\n".join(rows) + "\n}\n", encoding="utf-8")
