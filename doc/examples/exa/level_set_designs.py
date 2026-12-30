"""Draw the designs of the pages LevelSet_ADV_Filter and LevelSet_CAD_Design, and the reach of one design variable.

usage: python doc/examples/exa/level_set_designs.py RUNS     RUNS as for measure.py; needs matplotlib too
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import netCDF4
import numpy as np
from level_set_boundary import boundary
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from measure import design, global_values, level_set_change

FIGURES = {
    "LevelSet_ADV_Filter": {
        "title": "Cantilever, 40 × 20 cells: stiffest design at half the volume",
        "cell": 1 / 20,
        "start": "filter2/levelset_adv_filter_2",
        "runs": (("Without the filter", "filter2", "levelset_adv_filter_2"), ("Filter radius 1.5 cells", "filter3", "levelset_adv_filter_3")),
        "window": (0.7, 0.3, 0.7, 0.55),
        "time": "Run time: 3.6 min without and 3.1 min with the filter",
    },
    "LevelSet_CAD_Design": {
        "title": "Part with a fixed flange, ring and load block, 80 × 40 cells",
        "cell": 1 / 40,
        "start": "caddesign2/levelset_cad_design_2",
        "runs": (("Without the filter", "caddesign_nofilter", "levelset_cad_design_1"), ("Filter radius 4 cells", "caddesign2", "levelset_cad_design_2")),
        "window": (1.35, 0.55, 0.65, 0.43),
        "time": "Run time: 3.7 min without and 7.7 min with the filter",
    },
}
RED = "#c0392b"


def draw(panel, file, cell, title):
    data = netCDF4.Dataset(file)
    points = np.c_[data["coordx"][:], data["coordy"][:]]
    for block in range(1, len(data.dimensions["num_el_blk"]) + 1):
        elements = np.asarray(data[f"connect{block}"][:]) - 1
        corners = 3 if elements.shape[1] in (3, 6) else 4
        panel.add_collection(PolyCollection(points[elements[:, :corners]], facecolor="#9db8cf", edgecolor="#9db8cf", lw=0.4))
    for line in boundary(file, cell):
        panel.plot(*(line * cell).T, color="#1d3345", lw=1.3)
    panel.set_title(title, loc="left", fontsize=13, fontweight="bold")
    panel.set_aspect("equal")
    panel.tick_params(labelsize=11)
    panel.set_ylabel("y (input units)", fontsize=11)


def figure(runs, name, setup):
    cell, window = setup["cell"], setup["window"]
    sheet = plt.figure(figsize=(7.2, 14.6), layout="constrained")
    grid = sheet.add_gridspec(4, 2, height_ratios=[1, 1, 1, 0.95])
    start = runs / f"{setup['start']}.exo.e-s.0001"
    values = global_values(start)
    wide = [sheet.add_subplot(grid[row, :]) for row in range(3)]
    draw(wide[0], start, cell, f"Start: strain energy {values['StrainEnergy']:.1f}, volume {values['Volume']:.2f}")
    for column, (label, folder, stem) in enumerate(setup["runs"]):
        file = sorted((runs / folder).glob(f"{stem}.exo.e-s.*"))[-1]
        result = design(runs / folder, stem, cell)
        title = f"{label}, {result['iterations']} iterations: strain energy {result['strain_energy']:.1f}"
        draw(wide[column + 1], file, cell, f"{title}, volume {result['volume']:.2f}")
        wide[column + 1].add_patch(Rectangle(window[:2], *window[2:], fill=False, ec=RED, lw=1.8))
        zoom = sheet.add_subplot(grid[3, column])
        draw(zoom, file, cell, f"Red window:\n{label.lower()}")
        zoom.set_xticks(np.arange(0, 2 + cell, cell), minor=True)
        zoom.set_yticks(np.arange(0, 1 + cell, cell), minor=True)
        zoom.set(xlim=(window[0], window[0] + window[2]), ylim=(window[1], window[1] + window[3]), xlabel="x (input units)")
        zoom.grid(which="minor", color="white", lw=0.5)
        zoom.tick_params(which="minor", length=0)
        zoom.xaxis.label.set_size(11)
    for panel in wide:
        panel.set(xlim=(-0.06, 2.12), ylim=(-0.03, 1.03))
        panel.set_xlabel("x (input units)", fontsize=11)
        panel.plot([0, 0], [0, 1], color=RED, lw=5, solid_capstyle="butt")
        panel.annotate("", (2.05, 0.36), (2.05, 0.64), arrowprops={"arrowstyle": "-|>", "color": RED, "lw": 2.5})
        panel.spines[["top", "right"]].set_visible(False)
    sheet.suptitle(f"{setup['title']}\nRed: held on the left edge, total force 1 down on the right edge", fontsize=13)
    sheet.supxlabel(f"{setup['time']}, one process each.\nSquares in the red windows: cells.", fontsize=11, color="#555555")
    sheet.savefig(Path(__file__).parent / "optimization/img" / f"{name}_designs.png", dpi=110)


def one_variable(runs):
    sheet, panels = plt.subplots(2, 1, figsize=(7.2, 13), layout="constrained")
    for panel, case, label in zip(panels, (2, 3), ("Without the filter", "Filter radius 1.5 background cells"), strict=True):
        nodes, change, cells = level_set_change(runs, case)
        x, y = (np.unique(np.round(nodes[:, axis], 6)) for axis in (0, 1))
        field = np.zeros((len(y), len(x)))
        field[tuple(np.searchsorted(line, np.round(nodes[:, axis], 6)) for axis, line in ((1, y), (0, x)))] = 100 * change
        center = nodes[change.argmax()]
        shades = LinearSegmentedColormap.from_list("change", plt.get_cmap("coolwarm")(np.linspace(0.5, 1, 128)))
        image = panel.pcolormesh(x - center[0], y - center[1], field, shading="gouraud", cmap=shades, vmin=0, vmax=60)
        panel.plot(0, 0, "k+", ms=14, mew=2)
        panel.annotate(f"{field.max():.0f} %", (0, 0), (8, 8), textcoords="offset points", fontsize=17, fontweight="bold")
        changed = (change[cells] > 1e-9).any(axis=1).sum()
        panel.set_title(f"{label}:\nthe level set changes in {changed} background cells", loc="left", fontsize=15, fontweight="bold")
        ticks = np.arange(-3.5, 4)
        panel.set(xlim=(-3.5, 3.5), ylim=(-3.5, 3.5), xticks=ticks, yticks=ticks, aspect="equal")
        panel.grid(color="#8a8a8a", lw=0.7)
        panel.set_xlabel("x from the variable's centre (background cells)", fontsize=13)
        panel.set_ylabel("y from the variable's centre (background cells)", fontsize=13)
        panel.tick_params(labelsize=12)
        bar = sheet.colorbar(image, ax=panel, shrink=0.85)
        bar.set_label("change of the level set\n(% of the variable's step)", fontsize=13)
        bar.ax.tick_params(labelsize=12)
    sheet.suptitle("One design variable (+) of the cantilever moves by one background cell.\nHow much does the level set move around it?", fontsize=15)
    note = "Difference of two MORIS runs, 40 × 20 background cells (grid lines).\nRun time: 2 s per run, one process."
    sheet.supxlabel(note, fontsize=12, color="#555555")
    sheet.savefig(Path(__file__).parent / "optimization/img/LevelSet_ADV_Filter_influence.png", dpi=110)


if __name__ == "__main__":
    one_variable(Path(sys.argv[1]))
    for name, setup in FIGURES.items():
        figure(Path(sys.argv[1]), name, setup)
