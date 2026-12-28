"""The designs of an optimization: one mesh for each, to go through them on the timeline.

A run with an optimization leaves ``designs/designs.json`` in its folder, next to one ``.npz`` for each design with the arrays of a
result. The file has ``seconds`` of the whole run, ``cell_size_mm``, and for each of ``designs``: ``file``, ``number``, ``compliance_J``,
``volume_mm3``, ``share`` (of the material, 1 for all) and ``largest_stress_MPa``, which is 0 if the stress was not calculated.
"""

from __future__ import annotations

import json
from pathlib import Path

import bpy
import numpy as np

from . import ops, result

FILE = Path("designs", "designs.json")
GROUP, REPORT = "moris_designs", "moris_report"  # on the result, and on the collection with the meshes


def file_of(shown) -> Path:
    return ops.run_folder(shown.get(result.PART) or shown) / FILE


def available(shown) -> bool:
    return shown.get(GROUP) is not None or file_of(shown).is_file()


def load(shown, mm: float) -> bpy.types.Collection:
    """The designs as objects of a collection that is not in the scene, sorted by name. The file wins over what was loaded before."""
    path, group = file_of(shown), shown.get(GROUP)
    if not path.is_file():
        return group
    report = json.loads(path.read_text(encoding="utf-8"))
    entries = sorted(report["designs"], key=lambda entry: entry["number"])
    if not entries:
        raise ValueError(f"{path} has no designs")
    meshes = []
    try:
        for place, entry in enumerate(entries, 1):
            with np.load(path.with_name(entry["file"])) as data:
                mesh = result._mesh(f"{shown.name} design {place:04d}", data, mm)
            meshes.append(mesh)
            facts = np.tile([entry["number"], entry["compliance_J"], 100 * entry["share"]], (len(mesh.vertices), 1))
            result._attribute(mesh, "moris_design", "FLOAT_VECTOR", "POINT", "vector", facts)
            facts = np.tile([entry.get("largest_stress_MPa", 0.0), entry["volume_mm3"] / 1000, 0.0], (len(mesh.vertices), 1))
            result._attribute(mesh, "moris_design_more", "FLOAT_VECTOR", "POINT", "vector", facts)
    except Exception:
        for mesh in meshes:
            bpy.data.meshes.remove(mesh)
        raise
    if group is None:
        group = shown[GROUP] = bpy.data.collections.new(f"{shown.name} designs")
    for old in list(group.objects):
        mesh = old.data
        bpy.data.objects.remove(old)
        bpy.data.meshes.remove(mesh)
    for mesh in meshes:
        group.objects.link(bpy.data.objects.new(mesh.name, mesh))
    group[REPORT] = json.dumps(report | {"designs": entries})
    return group


def report_of(shown) -> dict:
    return json.loads(shown[GROUP].get(REPORT, '{"designs": []}'))


def title(shown) -> str:
    """What the clip shows. The numbers of each design are below the color bar."""
    report, of_part = report_of(shown), result.report_of(shown)
    entries = report["designs"]
    return "\n".join((
        f"{of_part['name']}, shape optimization",
        result.describe_loads(of_part["regions"]),
        f"{len(entries)} designs, {result.number(report['cell_size_mm'])} mm cells, solved by Moris in {result.number(report['seconds'])} s"))


def table(shown) -> str:
    """All designs in numbers, for the box next to the block."""
    lines = ["The designs that Moris tried, one after the other.", "", "Design  Compliance  Largest stress  Material"]
    for entry in report_of(shown)["designs"]:
        stress = entry.get("largest_stress_MPa", 0.0)
        lines.append(f"{entry['number'] or 'start':>6}  {entry['compliance_J']:>8.3g} J  "
                     f"{f'{stress:.0f} MPa' if stress else '-':>14}  {entry['volume_mm3'] / 1000:.1f} cm³, {100 * entry['share']:.0f} %")
    return "\n".join(lines)
