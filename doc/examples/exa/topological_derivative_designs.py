"""Draw the designs of the page LevelSet_Topological_Derivative.

usage: python doc/examples/exa/topological_derivative_designs.py RUNS     RUNS as for measure.py; needs matplotlib too
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import netCDF4
import numpy as np
from matplotlib.collections import PolyCollection
from measure import levelset_topological_derivative

RED, BLUE = "#c0392b", "#2f6fa7"


def draw(panel, file):
    data = netCDF4.Dataset(file)
    points = np.c_[data["coordx"][:], data["coordy"][:]]
    names = [b"".join(name.compressed()).decode() for name in data["eb_names"][:]]
    for block, name in enumerate(names, 1):
        if name.endswith("p0") and f"connect{block}" in data.variables:
            corners = np.asarray(data[f"connect{block}"][:]) - 1
            panel.add_collection(PolyCollection(points[corners], facecolor=BLUE, edgecolor=BLUE, lw=0.9))
    panel.plot([0, 0], [0, 1], color="black", lw=6, solid_capstyle="butt", clip_on=False)
    panel.annotate("", (1.985, 0.22), (1.985, 0.5), arrowprops={"arrowstyle": "-|>", "color": RED, "lw": 2.5})
    panel.set(xlim=(0, 2), ylim=(0, 1), aspect="equal", xlabel="x (input units)", ylabel="y (input units)")


def figure(runs):
    steps = list(levelset_topological_derivative(runs).values())
    last = len(steps) - 1
    sheet, panels = plt.subplots(5, 1, figsize=(7.2, 18), layout="constrained")
    for panel, step in zip(panels, (0, 3, 5, last)):
        values = steps[step]
        draw(panel, sorted((runs / "topological_derivative").glob("*.exo.e-s.*"))[values["file"] - 1])
        label = {0: "Start", last: f"Last design, step {last}"}.get(step, f"Step {step}")
        numbers = f"compliance {values['compliance']:.3f}, area {values['area']:.2f}, objective {values['objective']:.3f}"
        panel.set_title(f"{label}: {numbers}", loc="left", fontweight="bold")
    chart = panels[4]
    for name, factor, color, text in (("objective", 1, "black", "objective"), ("area", 0.5, BLUE, "0.5 × area"), ("compliance", 1, RED, "compliance")):
        line = [factor * values[name] for values in steps]
        chart.plot(line, color=color, marker="o", lw=2)
        chart.annotate(text, (1, line[1]), (0, -18 if name == "compliance" else 8), textcoords="offset points", color=color, fontweight="bold")
    chart.set(xlabel="Optimization step", ylabel="Value (input units)", ylim=(0, 1.8))
    chart.grid(alpha=0.3)
    chart.set_title("Objective = compliance + 0.5 × area", loc="left", fontweight="bold")
    sheet.suptitle("Cantilever from a solid plate, 60 × 30 background cells\nBlack: clamped edge. Red: load, total force 0.1 down", fontsize=14)
    sheet.supxlabel("Run time: 10 s, one process", fontsize=11, color="#555555")
    sheet.savefig(Path(__file__).parent / "optimization/img/LevelSet_Topological_Derivative_designs.png", dpi=110)


if __name__ == "__main__":
    figure(Path(sys.argv[1]))
