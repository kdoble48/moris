"""Rough memory estimate for a Moris mesh generation run.

The only published number is the note in ``share/doc/mesh_generation/examples/Dragon_Example.xml``:
about 10 GB for 80 x 80 x 70 linear cells. This package counts 22,140 cut cells on that grid. One number
cannot fix two costs, so the split between plain and cut cells below is an assumption. Pass measured
runs to ``calibrate`` to replace it.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

GB = 1e9
UNCERTAINTY = 3.0  # the true value may be this factor lower or higher
DEFAULT_MODEL = {"fixed": 0.2 * GB, "per_cell": 10e3, "per_cut_cell": 240e3, "calibrated": False}


def order_factor(order: int) -> float:
    """Nodes per cell relative to a linear cell. That memory follows this ratio is an assumption."""
    return ((order + 1) / 2) ** 3


def memory(cells: int, cut_cells: int, order=1, model=None) -> dict:
    """Estimated peak memory in GB, with a range."""
    model = model or DEFAULT_MODEL
    variable = model["per_cell"] * cells + model["per_cut_cell"] * cut_cells
    value = (model["fixed"] + variable * order_factor(order)) / GB
    spread = 1.5 if model["calibrated"] else UNCERTAINTY
    return {
        "memory_gb": round(value, 2),
        "memory_gb_low": round(value / spread, 2),
        "memory_gb_high": round(value * spread, 2),
        "quality": "calibrated on measured runs" if model["calibrated"] else "rough, not calibrated",
    }


def calibrate(runs: list[dict]) -> dict:
    """Fit the model to measured runs: ``{"cells", "cut_cells", "order", "peak_gb"}`` each."""
    if len(runs) < 3:
        raise ValueError("calibration needs at least three measured runs")
    rows = np.array(
        [[1.0] + [run[key] * order_factor(run.get("order", 1)) for key in ("cells", "cut_cells")] for run in runs]
    )
    peak = np.array([run["peak_gb"] * GB for run in runs])
    if np.any(peak <= 0.0):
        raise ValueError("peak_gb must be positive")
    rows, target = rows / peak[:, None], np.ones(len(runs))  # relative errors count equally
    scale = np.linalg.norm(rows, axis=0)
    if np.any(scale == 0.0) or np.linalg.matrix_rank(rows / scale) < 3:
        raise ValueError("the runs do not separate plain cells from cut cells; vary both")
    cost = np.linalg.lstsq(rows / scale, target, rcond=None)[0] / scale
    if np.any(cost < 0.0):
        raise ValueError("the runs give a negative cost; add runs with other cell counts")
    return dict(zip(("fixed", "per_cell", "per_cut_cell"), cost.tolist())) | {"calibrated": True}


def load_model(path=None) -> dict:
    """A model written by ``calibrate``, or the built-in rough one."""
    if path is None:
        return dict(DEFAULT_MODEL)
    model = json.loads(Path(path).read_text())
    if missing := DEFAULT_MODEL.keys() - model.keys():
        raise ValueError(f"{path} lacks {', '.join(sorted(missing))}")
    return model
