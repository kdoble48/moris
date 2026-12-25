"""Memory and time estimates for a Moris mesh generation run.

The default model was fitted to the runs in ``measured_runs.json``: Moris at commit 1cc76be, one process,
no extraction operators, up to 7.4 GB. The build was a test build with asserts off. It also gives 9.2 GB
for the Dragon example, whose own note says about 10 GB; that example was not part of the fit.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

GB = 1e9
SPREAD = 1.3  # every measured run lies within this factor
RUNS = Path(__file__).with_name("measured_runs.json")
# bytes, one entry per B-spline order 1, 2, 3; order 3 rests on three runs only
DEFAULT_MODEL = {
    "fixed": 0.12 * GB,
    "per_cell": [16e3, 53e3, 250e3],
    "per_cut_cell": [90e3, 140e3, 400e3],
}
SECONDS_PER_TEST = 6e-8  # one node against one facet, from three torus runs


def memory(cells: int, cut_cells: int, order=1, model=None) -> dict:
    """Estimated peak memory in GB, with a range."""
    model = model or DEFAULT_MODEL
    cost = model["per_cell"][order - 1] * cells + model["per_cut_cell"][order - 1] * cut_cells
    value = (model["fixed"] + cost) / GB
    return {
        "memory_gb": round(value, 2),
        "memory_gb_low": round(value / SPREAD, 2),
        "memory_gb_high": round(value * SPREAD, 2),
        "quality": "fitted to measured runs of up to 7.4 GB" if model == DEFAULT_MODEL else "custom model",
    }


def distance_minutes(facets: int, nodes: int) -> float:
    """Time to find which nodes are inside the meshes: Moris tests every node against every facet."""
    return facets * nodes * SECONDS_PER_TEST / 60.0


def calibrate(runs: list[dict]) -> dict:
    """Fit the model to measured runs: ``{"cells", "cut_cells", "order", "peak_gb"}`` each.

    Orders without runs keep the default costs.
    """
    model = json.loads(json.dumps(DEFAULT_MODEL))
    for order in sorted({run.get("order", 1) for run in runs}):
        some = [run for run in runs if run.get("order", 1) == order]
        free = np.array([run["peak_gb"] * GB for run in some]) - model["fixed"]
        if np.any(free <= 0.0):
            raise ValueError(f"every peak_gb must exceed the fixed {model['fixed'] / GB} GB")
        # relative errors count equally
        rows = np.array([[run["cells"], run["cut_cells"]] for run in some]) / free[:, None]
        scale = np.linalg.norm(rows, axis=0)
        if len(some) < 2 or np.any(scale == 0.0) or np.linalg.matrix_rank(rows / scale, 1e-3) < 2:
            raise ValueError(f"order {order} needs runs with different shares of cut cells")
        cost = np.linalg.lstsq(rows / scale, np.ones(len(some)), rcond=None)[0] / scale
        if np.any(cost < 0.0):
            raise ValueError(f"the runs of order {order} give a negative cost; add other cell counts")
        model["per_cell"][order - 1], model["per_cut_cell"][order - 1] = cost.tolist()
    return model


def load_model(path=None) -> dict:
    """A model written by ``calibrate``, or the default."""
    if path is None:
        return DEFAULT_MODEL
    model = json.loads(Path(path).read_text())
    if missing := DEFAULT_MODEL.keys() - model.keys():
        raise ValueError(f"{path} lacks {', '.join(sorted(missing))}")
    return model
