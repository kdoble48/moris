"""Writes the report for people: ``report.md`` and ``result.png``."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .picture import Mark, Skin, draw
from .results import Result

_WHAT = {"fixed": "held", "force": "total force", "traction": "force per area", "pressure": "pressure"}


def number(value: float) -> str:
    """Three or more digits, with commas and without an exponent where that is readable."""
    if value == 0:
        return "0"
    return f"{value:,.0f}" if abs(value) >= 1000 else f"{value:.3g}"


def load_text(region: dict, units: str) -> str:
    """The size of a load with its unit."""
    if region["kind"] == "fixed":
        return "held"
    size = float(np.linalg.norm(np.atleast_1d(np.array(region["value"], float))))
    return f"{number(size)} N" if region["kind"] == "force" else f"{number(size)} N/{units}²"


def _mark(region: dict, units: str) -> Mark:
    # A load gets one arrow, at its largest face. A support shows every face.
    first, *others = sorted(region["places"], key=lambda place: -place["area"])
    normal, direction = np.array(first["normal"]), None
    if region["kind"] == "pressure":
        direction = -np.sign(float(np.atleast_1d(region["value"])[0])) * normal
    elif region["kind"] != "fixed":
        direction = np.array(region["value"], float)
    text = f"held: {region['id']}" if region["kind"] == "fixed" else f"{region['id']}: {load_text(region, units)}"
    return Mark(text, np.array(first["center"]), normal, direction,
                [np.array(place["center"]) for place in others] if direction is None else [])


def write_report(report: dict, result: Result, out: Path) -> None:
    """Write both files, and add them to ``report['files']``."""
    units, seconds = report["units"], report["seconds"]
    loads = ", ".join(f"{load_text(region, units)} on {region['id']}" for region in report["regions"] if region["kind"] != "fixed")
    held = ", ".join(region["id"] for region in report["regions"] if region["kind"] == "fixed")
    # A few elements at sharp corners would use up the whole color range.
    top = float(np.nanpercentile(result.stress, 99.5))
    skin = Skin(result.corners, result.stress, result.drawn, [_mark(region, units) for region in report["regions"]])
    cells = " x ".join(map(str, report["elements"]))
    draw(skin, out / "result.png", f"Stress in {report['name']}",
         _wrap(f"{report['material'].capitalize()} part from {report['part']}. Load: {loads or 'none'}. Held at: {held}."),
         _wrap(f"Largest stress {number(result.largest_stress)} MPa as an average of one element, "
               f"largest movement {number(result.largest_displacement)} mm, "
               f"strain energy {number(report['strain_energy_J'])} J. Grid of {cells} cells of {number(report['cell_size'])} {units}, "
               f"thin lines are elements. Run time {number(seconds['analysis'])} s on {report['processes']} "
               f"process{'es' if report['processes'] > 1 else ''}."),
         "Von Mises stress, MPa", (0.0, top if top > 0 else 1.0))
    (out / "report.md").write_text(_markdown(report, result, loads, held, cells), encoding="utf-8")
    report["files"].update(picture="result.png", report="report.md")


def _wrap(text: str, width: int = 62) -> str:
    lines = [""]
    for word in text.split():
        if len(lines[-1]) + len(word) + 1 > width and lines[-1]:
            lines.append("")
        lines[-1] = f"{lines[-1]} {word}".strip()
    return "\n".join(lines)


def _markdown(report: dict, result: Result, loads: str, held: str, cells: str) -> str:
    units, seconds, volume = report["units"], report["seconds"], report["geometry"]["volume"]
    rows = "\n".join(
        f"| {region['id']} | {_WHAT[region['kind']]}{'' if region['kind'] == 'fixed' else ', ' + load_text(region, units)} | "
        f"{', '.join(map(str, region['faces']))} | {_areas(report['geometry']['areas'][region['id']])} |"
        for region in report["regions"])
    warnings = "".join(f"- {warning}\n" for warning in report["warnings"]) or "None.\n"
    return f"""# {report['name']}

![Stress in the part](result.png)

| Result | Value |
| --- | --- |
| Largest von Mises stress | {number(result.largest_stress)} MPa |
| Largest movement | {number(result.largest_displacement)} mm |
| Strain energy | {number(report['strain_energy_J'])} J |
| Compliance (force times movement) | {number(2 * report['strain_energy_J'])} J |

The largest stress is an average over one element. At a sharp inner corner and at the edge of a support it grows with every
smaller cell, so compare two cell sizes before you use it.

## Part and mesh

{report['material'].capitalize()} part from `{report['part']}`, in a grid of {cells} cells of {number(report['cell_size'])} {units}.
Its volume is {number(volume['mesh'])} {units}³ in the mesh and {number(volume['cad'])} {units}³ in CAD ({volume['mesh'] / volume['cad'] - 1:+.2%}).

| Region | Condition | CAD faces | Area in the mesh and in CAD, {units}² |
| --- | --- | --- | --- |
{rows}

## Warnings

{warnings}
## Run time

| Step | Seconds |
| --- | --- |
| Read the STEP file and pick faces | {seconds['import']:.1f} |
| Write the Moris input | {seconds['case']:.1f} |
| Check the mesh | {seconds['check']:.1f} |
| Analysis, {report['processes']} process{'es' if report['processes'] > 1 else ''} | {seconds['analysis']:.1f} |

Files: `{report['files']['design']}`, `{report['files']['input']}`, `{report['files']['result']}`.
"""


def _areas(areas: dict) -> str:
    return f"{number(areas['mesh'])} and {number(areas['cad'])}" if areas["cad"] else number(areas["mesh"])
