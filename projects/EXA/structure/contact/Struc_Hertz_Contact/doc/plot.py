"""Draw hertz_profile.png: the contact pressure on three meshes against the Hertz solution.

usage: python plot.py RUNS     RUNS is the folder of runs that doc/examples/exa/measure.py describes (hertz3, hertz4, hertz5)
"""

import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5] / "doc/examples/exa"))
from measure import hertz, hertz_pressure, struc_hertz_contact    # noqa: E402

if __name__ == "__main__":
    runs = Path(sys.argv[1])
    results = struc_hertz_contact(runs)
    seconds = [float(re.search(r"Run total wall.*?: ([\d.]+) s", (runs / f"hertz{case}" / "log").read_text(errors="ignore"))[1]) for case in (3, 4, 5)]
    figure, panels = plt.subplots(3, 1, figsize=(7.2, 10.4), sharex=True, sharey=True, layout="constrained")
    for panel, case, color in zip(panels, (3, 4, 5), ("#eb6834", "#1baf7a", "#2a78d6")):
        result = results[f"case_{case}"]
        x, pressure = hertz_pressure(runs, case)
        half_width, peak = 2 * np.sqrt(result["load"] / 1000 / np.pi), np.sqrt(result["load"] * 1000 / np.pi)
        line = np.linspace(-half_width, half_width, 400)
        panel.plot(line, hertz(line, peak, half_width, 0), color="#333333", lw=2)
        panel.plot(x - 0.5, pressure, "o", color=color, ms=5.5, mec="white", mew=0.6)
        n = result["elements"]
        panel.set_title(f"{n} × {n} background cells", loc="left", fontsize=14, fontweight="bold", pad=24)
        panel.text(0, 1.025, f"Error inside the contact: {100 * result['error_l2']:.0f} %. False pull beside it: {-100 * pressure.min() / pressure.max():.0f} % of the peak pressure.",
                   transform=panel.transAxes, fontsize=12, color="#333333")
        panel.set_ylabel("Contact pressure\n(stress unit of E = 1000)", fontsize=12)
        panel.tick_params(labelsize=12)
        panel.grid(color="#e4e4e4")
        panel.spines[["top", "right"]].set_visible(False)
    panels[0].annotate("Hertz solution\nfor the same force", (0.0305, 13.0), (0.045, 14), fontsize=12, color="#333333", arrowprops={"arrowstyle": "-", "color": "#333333"})
    panels[0].annotate("MORIS, one dot\nper mesh node", (-0.0277, 13.6), (-0.078, 14), fontsize=12, color="#333333", arrowprops={"arrowstyle": "-", "color": "#333333"})
    panels[-1].set(xlim=(-0.08, 0.08), ylim=(-4.5, 22.5))
    panels[-1].set_xlabel("Distance from the center of the contact (domain width = 1)", fontsize=12)
    figure.suptitle("Parabolic indenter (radius 0.5) pressed 0.005 into a flat body", fontsize=14)
    figure.supxlabel("Run time: " + ", ".join(f"{time:.0f} s" for time in seconds) + " on one process (top to bottom)", fontsize=11, color="#555555")
    figure.savefig(HERE / "hertz_profile.png", dpi=160)
