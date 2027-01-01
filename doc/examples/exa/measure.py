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
from level_set_boundary import distance_to, roughness
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parents[3]


def global_values(file):
    """The global variables at the end of an Exodus file, by name."""
    data = netCDF4.Dataset(file)
    names = [b"".join(name.compressed()).decode() for name in data["name_glo_var"][:]]
    return dict(zip(names, data["vals_glo_var"][-1].tolist(), strict=True))


def cad_cylinder_hole_radius(runs):
    """cylinder: as it is. cylinder_fine: 40 x 20 x 4 elements."""
    results = {}
    for run in ("cylinder", "cylinder_fine"):
        last = max((runs / run).glob("ADV_Alg_1_Iter_*.hdf5"), key=lambda file: int(re.findall(r"\d+", file.stem)[-1]))
        results[run] = {"radius": float(np.ravel(netCDF4.Dataset(last)["ADVs"][:])[0])}
    return results


def embedded_plate_bracket(runs):
    """plate: as it is. The others set these environment variables: plate_10 BRACKET_CELL=10, plate_3.5 BRACKET_CELL=3.5,
    plate_refined BRACKET_REFINE=1, plate_solid BRACKET_SOLID=1, plate_refined_solid both of the last two.
    reference: the lines that the example's reference.py prints for element sizes of 4 and 3 mm, in the file "log"."""
    results = {}
    for run in ("plate", "plate_10", "plate_3.5", "plate_refined", "plate_solid", "plate_refined_solid"):
        area, sag = list(global_values(runs / run / "Embedded_Plate_Bracket.exo").values())[:2]
        results[run] = {"mean_sag": sag / area}
    lines = re.findall(r"^h (\S+) .* mean sag (\S+)$", (runs / "reference" / "log").read_text(), re.M)
    results["reference"] = {f"mean_sag_{size}_mm": float(sag) for size, sag in lines}
    results["plate_3.5"]["cell"] = 3.5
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


def sweep(file):
    """The initial criteria, and the largest difference between analytic and central-difference gradients, divided by the largest entry."""
    data, results = netCDF4.Dataset(file), {}
    for name in ("objective", "constraint"):
        analytic, difference = (np.ravel(data[f"{name}_gradients eval_1-1 {kind}"][:]) for kind in ("analytical", "epsilon_1-1 fd_central"))
        results[name] = float(np.ravel(data[f"{name}s eval_1-1"][:])[0])
        results[f"{name}_gradient_error"] = float(abs(analytic - difference).max() / abs(analytic).max())
        results[f"{name}_gradient_nonzero"] = int((abs(analytic) > 1e-9 * abs(analytic).max()).sum())
    return results


def design(folder, stem, cell):
    """Criteria and boundary of the last design. The file numbers start with 1 for the starting design."""
    files = sorted(folder.glob(f"{stem}.exo.e-s.*"))
    file = files[-1]
    values = global_values(file)
    return {"iterations": int(file.name[-4:]) - 1, "strain_energy": values["StrainEnergy"], "volume": values["Volume"], **roughness(file, cell)}


def level_set_change(runs, case):
    """The mesh nodes and the change of the level set there, both in cells, when one design variable moves by one cell, and the nodes of each cell."""
    start, step = (netCDF4.Dataset(runs / f"filter{case}_{run}/gen_levelset_adv_filter_{case}.exo") for run in ("start", "step"))
    nodes = np.c_[start["coordx"][:], start["coordy"][:]] * 20
    return nodes, np.ma.getdata(step["vals_nod_var1"][0] - start["vals_nod_var1"][0]) * 20, start["connect1"][:] - 1


def levelset_adv_filter(runs):
    """filter0 to filter3: the cases 0 to 3 as they are. part_3d/coarse and part_3d/fine: the two runs of the 3D part.
    filter2_start, filter2_step, filter3_start, filter3_step: the starting design of the cases 2 and 3, by SWEEP without gradients
    and restart_file = a copy of ADV_Alg_0_Iter_0.hdf5 from filter2. The step runs add 0.05 to entry 483 of its ADVs."""
    results = {f"case_{case}": sweep(runs / f"filter{case}/levelset_adv_filter_{case}.hdf5") for case in (0, 1)}
    results |= {f"case_{case}": design(runs / f"filter{case}", f"levelset_adv_filter_{case}", 1 / 20) for case in (2, 3)}
    for case in (2, 3):
        _, change, cells = level_set_change(runs, case)
        changed = (change[cells] > 1e-9).any(axis=1)
        results[f"one_variable_case_{case}"] = {"largest_change_percent": float(100 * change.max()), "changed_cells": int(changed.sum())}
    for name, step in (("start", 1), ("end", 17)):
        values = global_values(runs / f"part_3d/fine/part3d.exo.e-s.{step:04}")
        results[f"part_3d_{name}"] = {"strain_energy": values["STRAIN_ENERGY"], "volume": values["VOLUME"]}
    for run in ("coarse", "fine"):
        step_size = re.search(r'"step_size", (\S+) ', (runs / f"part_3d/{run}/part3d.cpp").read_text())[1]
        results[f"part_3d_{run}"] = {"step_size": float(step_size)}
    return results


def levelset_cad_design(runs):
    """caddesign0, caddesign2: the cases 0 and 2 as they are. caddesign_nofilter: gCaseIndex = 1 in the deck, run as case 2.
    caddesign_r2: case 2 with a filter radius of 2 cells instead of 4."""
    corners = [(1.8287, 0.5 - 0.2613), (1.8287, 0.5 + 0.2613)]
    results = {"case_0": sweep(runs / "caddesign0/levelset_cad_design_0.hdf5")}
    for name, case, folder in (("case_1", 1, "caddesign_nofilter"), ("radius_2_cells", 2, "caddesign_r2"), ("case_2", 2, "caddesign2")):
        results[name] = design(runs / folder, f"levelset_cad_design_{case}", 1 / 40)
        last = sorted((runs / folder).glob("levelset_cad_design_*.exo.e-s.*"))[-1]
        results[name]["corner_distance"] = max(distance_to(last, corners))
    start = global_values(runs / "caddesign2/levelset_cad_design_2.exo.e-s.0001")
    results["start"] = {"strain_energy": start["StrainEnergy"], "volume": start["Volume"]}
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
    "Embedded_Plate_Bracket": embedded_plate_bracket,
    "Laplace_2D_Cell_Agglomeration": laplace_2d_cell_agglomeration,
    "LevelSet_ADV_Filter": levelset_adv_filter,
    "LevelSet_CAD_Design": levelset_cad_design,
    "STK_XTK_HeatConduction": stk_xtk_heatconduction,
    "Struc_Hertz_Contact": struc_hertz_contact,
}

if __name__ == "__main__":
    folder = Path(__file__).with_name("results")
    folder.mkdir(exist_ok=True)
    for page in sys.argv[2:] or MEASURE:
        rows = [f' "{run}": {json.dumps(values)}' for run, values in MEASURE[page](Path(sys.argv[1])).items()]
        (folder / f"{page}.json").write_text("{\n" + ",\n".join(rows) + "\n}\n", encoding="utf-8")
