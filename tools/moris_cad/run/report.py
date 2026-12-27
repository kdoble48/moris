"""Writes the report for people: ``report.md`` and ``result.png``."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .picture import Mark, Skin, draw, draw_history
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


def write_report(report: dict, result: Result, out: Path, better: Result | None = None) -> None:
    """Write the text and the pictures, and add them to ``report['files']``. ``better`` is the result of the optimized shape."""
    units, processes = report["units"], report["processes"]
    loads = ", ".join(f"{load_text(region, units)} on {region['id']}" for region in report["regions"] if region["kind"] != "fixed")
    held = ", ".join(region["id"] for region in report["regions"] if region["kind"] == "fixed")
    marks = [_mark(region, units) for region in report["regions"]]
    cells = " x ".join(map(str, report["elements"]))
    case = f"{report['material'].capitalize()} part from {report['part']}. Load: {loads or 'none'}. Held at: {held}."
    grid = f"Grid of {cells} cells of {number(report['cell_size'])} {units}, thin lines are elements."
    on = f"on {processes} process{'es' if processes > 1 else ''}"
    # A few elements at sharp corners would use up the whole color range. Both pictures have the same colors.
    top = max(float(np.nanpercentile(entry.stress, 99.5)) for entry in (result, better) if entry) or 1.0

    def picture(name: str, title: str, text: str, shown: Result, caption: str) -> None:
        draw(Skin(shown.corners, shown.stress, shown.drawn, marks), out / name, title, _wrap(text), _wrap(caption),
             "Von Mises stress, MPa", (0.0, top))
        report["files"][name.split(".")[0].replace("result", "picture")] = name

    picture("result.png", f"Stress in {report['name']}", case, result,
            f"{_summary(report)} {grid} Run time {number(report['seconds']['analysis'])} s {on}.")
    optimized = report.get("optimized")
    if better:
        volume, before = optimized["geometry"]["volume"]["mesh"], report["geometry"]["volume"]["mesh"]
        # A shape that is not done must not look like a result, also when somebody passes the picture on without the report.
        name, title, why = "optimized.png", f"Stress in {report['name']}, optimized", ""
        if optimized["unfinished"]:
            name, title = "unfinished.png", f"UNFINISHED SHAPE, DO NOT USE: {report['name']}"
            why = f" Not done: {'; '.join(reason.split(';')[0] for reason in optimized['unfinished'])}."
        picture(name, title, f"{case} Shape number {len(optimized['history'])} of the optimization, with {volume / before:.0%} of the "
                f"material: {number(volume)} of {number(before)} {units}³.{why}", better,
                f"{_summary(optimized)} The full part has {number(report['strain_energy_J'])} J. {grid} Run time: optimization "
                f"{number(optimized['seconds']['optimization'])} s, this analysis {number(optimized['seconds']['analysis'])} s, {on}.")
    if optimized:
        thinner = (f"The energy is that of the copy that is solved, {number(optimized['skin'])} {units} thinner at every free face. "
                   if optimized["skin"] else "")
        draw_history(optimized["history"], out / "history.png", f"Optimization of {report['name']}",
                     _wrap(f"{case} {thinner}Run time {number(optimized['seconds']['optimization'])} s {on}."), units,
                     {"strain_energy_J": report["strain_energy_J"], "volume": report["geometry"]["volume"]["mesh"]})
        report["files"]["history"] = "history.png"
    (out / "report.md").write_text(_markdown(report, loads, held, cells), encoding="utf-8")
    report["files"]["report"] = "report.md"


def _summary(numbers: dict) -> str:
    return (f"Largest stress {number(numbers['largest_stress_MPa'])} MPa, largest movement "
            f"{number(numbers['largest_displacement_mm'])} mm, strain energy {number(numbers['strain_energy_J'])} J.")


def _wrap(text: str, width: int = 62) -> str:
    lines = [""]
    for word in text.split():
        if len(lines[-1]) + len(word) + 1 > width and lines[-1]:
            lines.append("")
        lines[-1] = f"{lines[-1]} {word}".strip()
    return "\n".join(lines)


def _markdown(report: dict, loads: str, held: str, cells: str) -> str:
    units, seconds, volume = report["units"], report["seconds"], report["geometry"]["volume"]
    rows = "\n".join(
        f"| {region['id']} | {_WHAT[region['kind']]}{'' if region['kind'] == 'fixed' else ', ' + load_text(region, units)} | "
        f"{', '.join(map(str, region['faces']))} | {_areas(report['geometry']['areas'][region['id']])} |"
        for region in report["regions"])
    compared = f" and {number(volume['cad'])} {units}³ in CAD ({volume['mesh'] / volume['cad'] - 1:+.2%})" if volume["cad"] else ""
    return f"""# {report['name']}

![Stress in the part](result.png)

| Result | Value |
| --- | --- |
{_rows([report])}

The largest stress is an average over one element. At a sharp inner corner and at the edge of a support it grows with every
smaller cell, so compare two cell sizes before you use it.
{_optimized(report) if "optimized" in report else ""}
## Part and mesh

{report['material'].capitalize()} part from `{report['part']}`, in a grid of {cells} cells of {number(report['cell_size'])} {units}.
Its volume is {number(volume['mesh'])} {units}³ in the mesh{compared}.

| Region | Condition | CAD faces | Area in the mesh and in CAD, {units}² |
| --- | --- | --- | --- |
{rows}

## Warnings

{_list(report['warnings'])}
## Run time

| Step | Seconds |
| --- | --- |
| Read the STEP file and pick faces | {seconds['import']:.1f} |
| Write the Moris input | {seconds['case']:.1f} |
| Check the mesh | {seconds['check']:.1f} |
| Analysis, {report['processes']} process{'es' if report['processes'] > 1 else ''} | {seconds['analysis']:.1f} |

Files: `{report['files']['design']}`, `{report['files']['input']}`, `{report['files']['result']}`.
"""


def _rows(columns: list[dict]) -> str:
    """The main numbers of the part, and of the optimized shape in a second column."""
    lines = (("Largest von Mises stress", "MPa", lambda c: c["largest_stress_MPa"]),
             ("Largest movement", "mm", lambda c: c["largest_displacement_mm"]),
             ("Strain energy", "J", lambda c: c["strain_energy_J"]),
             ("Compliance (force times movement)", "J", lambda c: 2 * c["strain_energy_J"]))
    return "\n".join(f"| {name} | " + " | ".join(f"{number(value(column))} {unit}" for column in columns) + " |"
                     for name, unit, value in lines)


def _optimized(report: dict) -> str:
    best, units = report["optimized"], report["units"]
    done = not best["unfinished"]
    text = f"\n## {'Optimized shape' if done else 'Unfinished shape, do not use'}\n"
    if not done:
        text += f"\nThe optimization did not lead to a shape that can be used:\n\n{_list(best['unfinished'])}"
    text += """
![Strain energy and volume of every design](history.png)

"""
    if "geometry" in best:
        before, after = (entry["geometry"]["volume"]["mesh"] for entry in (report, best))
        text += f"""![Stress in the new shape]({'optimized' if done else 'unfinished'}.png)

| Result | Full part | {'Optimized' if done else 'Unfinished'} |
| --- | --- | --- |
| Volume | {number(before)} {units}³ | {number(after)} {units}³ ({after / before:.0%}) |
{_rows([report, best])}

Both columns come from the same kind of analysis, the second one of the solid in `{best['files']['stl']}`. Its narrowest neck is
{'at least ' if best['neck'] >= 4 else ''}{best['neck'] * report['cell_size']:.3g} {units} wide, {best['neck']:g} cells.
"""
    history, seconds = best["history"], best["seconds"]
    ring = f", and a ring of {best['ring']:g} hole diameters around every round hole" if best["ring"] else ""
    text += f"""
The optimization made {len(history)} designs in {seconds['optimization']:,.0f} s. It had to leave {best['kept']:.0%} of the part: the material
at the held and loaded faces{ring}. It minimized the strain energy plus a price on
peaks of the stress and on free surface, so the shape is stiff and clean, but not the stiffest one possible.

Warnings:

{_list(best['warnings'])}"""
    return text


def _list(warnings: list[str]) -> str:
    return "".join(f"- {warning}\n" for warning in warnings) or "None.\n"


def _areas(areas: dict) -> str:
    return f"{number(areas['mesh'])} and {number(areas['cad'])}" if areas["cad"] else number(areas["mesh"])
