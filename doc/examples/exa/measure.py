"""Read the measured numbers of the example pages from the output of the runs, into results/<page>.json.

usage: python doc/examples/exa/measure.py RUNS [PAGE ...]     default: all pages

RUNS holds one folder per run, with the deck's output and the printed log in the file "log". Each function below lists its
runs. "as it is" means the example's test, for example: ctest -R CAD_Cylinder_Hole_Radius. For the others, make the change
in the deck, compile it and run the same test. Its checks can fail then, because they belong to the unchanged deck.
doc/tests/test_example_numbers.py compares the pages with the results files. Needs numpy, scipy and netCDF4.
"""

import json
import re
import sys
from pathlib import Path

import netCDF4
import numpy as np
from scipy.optimize import least_squares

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


def hertz_pressure(runs, case):
    """Positions and pressures on the top face of the flat body, y = 0.5025. Values of several elements at one node are averaged."""
    data = netCDF4.Dataset(runs / f"hertz{case}" / f"Struc_Hertz_Contact_Case_{case}.e-s.0000")
    names = [b"".join(name.compressed()).decode() for name in data["name_nod_var"][:]]
    stress = np.ma.filled(data[f"vals_nod_var{names.index('STRESSNodalBottomYY') + 1}"][-1], np.nan)
    face = (abs(data["coordy"][:] - 0.5025) < 1e-7) & np.isfinite(stress)
    x, index = np.unique(np.round(data["coordx"][face], 7), return_inverse=True)
    return x, -np.bincount(index, stress[face]) / np.bincount(index)


def hertz(x, peak, half_width, center):
    return peak * np.sqrt(np.maximum(1 - ((x - center) / half_width) ** 2, 0))


def closest_half_ellipse(x, pressure, peak, half_width, center):
    """The factors on the peak and the half-width that bring the Hertz pressure closest to the computed one."""
    weight = np.sqrt(np.gradient(x))
    return least_squares(lambda free: weight * (hertz(x, free[0] * peak, free[1] * half_width, center) - pressure), [1.0, 1.0]).x


def struc_hertz_contact(runs):
    """hertz1, hertz3, hertz4, hertz5, hertz7: the cases 1, 3, 4, 5 and 7 as they are."""
    results, radius, modulus = {}, 0.5, 500.0
    for case, elements in ((1, 80), (3, 40), (4, 80), (5, 160), (7, 80)):
        x, pressure = hertz_pressure(runs, case)
        load = np.trapezoid(np.maximum(pressure, 0), x)
        center = np.trapezoid(x * np.maximum(pressure, 0), x) / load
        half_width, peak = 2 * np.sqrt(load * radius / np.pi / modulus), np.sqrt(load * modulus / np.pi / radius)
        fit = closest_half_ellipse(x, pressure, peak, half_width, center)
        inside = abs(x - center) < half_width
        exact, found, x = hertz(x, peak, half_width, center)[inside], pressure[inside], x[inside]
        results[f"case_{case}"] = {
            "elements": elements,
            "load": float(load),
            "half_width_ratio": float(fit[1]),
            "peak_ratio": float(fit[0]),
            "half_width_over_radius": float(fit[1] * half_width / radius),
            "error_l2": float(np.sqrt(np.trapezoid((found - exact) ** 2, x) / np.trapezoid(exact**2, x))),
            "r_squared": float(1 - ((found - exact) ** 2).sum() / ((found - found.mean()) ** 2).sum()),
        }
    coarse, fine = results["case_3"], results["case_5"]
    results["order"] = {"error_l2": float(np.log2(coarse["error_l2"] / fine["error_l2"]) / 2)}
    return results


MEASURE = {
    "CAD_Cylinder_Hole_Radius": cad_cylinder_hole_radius,
    "Laplace_2D_Cell_Agglomeration": laplace_2d_cell_agglomeration,
    "STK_XTK_HeatConduction": stk_xtk_heatconduction,
    "Struc_Hertz_Contact": struc_hertz_contact,
}

if __name__ == "__main__":
    folder = Path(__file__).with_name("results")
    folder.mkdir(exist_ok=True)
    for page in sys.argv[2:] or MEASURE:
        rows = [f' "{run}": {json.dumps(values)}' for run, values in MEASURE[page](Path(sys.argv[1])).items()]
        (folder / f"{page}.json").write_text("{\n" + ",\n".join(rows) + "\n}\n", encoding="utf-8")
