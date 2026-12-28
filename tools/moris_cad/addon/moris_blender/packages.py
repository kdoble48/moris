"""The animations that the add-on offers. Each one is a block of nodes for a result, the input that moves, and how it moves."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from . import designs, result


@dataclass(frozen=True)
class Package:
    label: str
    about: str  # the tooltip
    icon: str
    block: str
    moves: str  # the input of the block that has the keyframes
    # The keys of one loop, as (share of the loop, value).
    keys: Callable[[object], list[tuple[float, float]]]
    seconds: Callable[[object], float]  # how long one loop takes, about
    # The other settings that it needs. They go back to what they were when the animation is removed.
    settings: Callable[[object], dict]
    steps: bool = False  # jump from value to value
    reads: str = ""  # another block that it can not do without
    offered: Callable[[object], bool] = lambda shown: True
    needs: str = ""  # what is missing if it is not offered


def fitting_exaggeration(size: float, movement: float) -> float:
    """1, 2, 5, 10, 20 and so on, so that the part moves by up to 6 % of its size. Both are in mm."""
    if movement <= 0:
        return 1.0
    wanted = max(0.06 * size / movement, 1.0)
    power = 10.0 ** math.floor(math.log10(wanted))
    return max(step * power for step in (1, 2, 5) if step * power <= wanted)


def _load_settings(shown) -> dict:
    modifier = shown.modifiers[result.MODIFIER]
    settings = {"Name the Load": True}
    if result.has_input(modifier, "Exaggerate") and result.get_input(modifier, "Exaggerate") == 0.0:  # else the part would stand still
        points = np.empty(3 * len(shown.data.vertices), np.float32)
        shown.data.vertices.foreach_get("co", points)
        size = float(np.linalg.norm(np.ptp(points.reshape(-1, 3), axis=0))) / result.get_input(modifier, "Units per mm")
        settings["Exaggerate"] = fitting_exaggeration(size, result.report_of(shown)["largest_displacement_mm"])
    return settings


def _design_keys(shown) -> list[tuple[float, float]]:
    """Every design for the same time, and the last one longer."""
    count = len(shown[designs.GROUP].objects)
    return [(0.85 * place / count, place + 1.0) for place in range(count)] + [(1.0, 1.0)]


def _design_settings(shown) -> dict:
    """The same colors for all designs, and no exaggerated movement or cells, which would look like a change of the shape."""
    largest = max((entry.get("largest_stress_MPa", 0.0) for entry in designs.report_of(shown)["designs"]), default=0.0)
    settings = {"Designs": shown[designs.GROUP], "Exaggerate": 0.0, "Cell Edges": False, "Title": designs.title(shown)}
    return settings | ({"Show": "Stress", "Highest": largest} if largest > 0 else {"Show": "Movement", "Highest": 0.0})


PACKAGES = {
    "LOAD": Package(
        "Load Build-Up", "The load goes from zero to full and back. Movement and stress colors grow with it", "FORCE_FORCE",
        "Load", "Share of Load", lambda shown: [(0.0, 0.0), (0.6, 1.0), (0.75, 1.0), (1.0, 0.0)], lambda shown: 3.0, _load_settings),
    "DESIGNS": Package(
        "Design Iterations", "Go through the designs of the optimization, with the stress and the material of each", "MOD_REMESH",
        "Design", "Design", _design_keys, lambda shown: min(max(3.0, 0.8 * len(shown[designs.GROUP].objects)), 12.0), _design_settings,
        steps=True, offered=designs.available, needs="needs an optimization"),
    "HOT_SPOTS": Package(
        "Hot Spots", "Color the places with the largest stress first, and then more and more of the part", "LIGHT_SUN",
        "Hot spots", "Color Above", lambda shown: [(0.0, 1.0), (0.7, 0.0), (0.85, 0.0), (1.0, 1.0)], lambda shown: 5.0, lambda shown: {}, reads="Colors"),
    "TURNTABLE": Package(
        "Turntable", "Turn the result once around", "FILE_REFRESH",
        "Turntable", "Angle", lambda shown: [(0.0, 0.0), (1.0, 2 * math.pi)], lambda shown: 8.0, lambda shown: {}),
}
