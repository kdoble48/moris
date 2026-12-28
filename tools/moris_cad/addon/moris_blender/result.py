"""Puts a result into the scene, with the blocks of `outcome` on it."""

from __future__ import annotations

import json
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix

from . import nodes, outcome
from .setup import Setup

MODIFIER = "Moris Result"
PART, ROLE, REPORT, SETUP = "moris_part", "moris_role", "moris_report", "moris_setup"
# What an object shows: the analysis of the part, the designs of an optimization, or the analysis of the new shape.
RESULT, DESIGNS, OPTIMIZED = "result", "designs", "optimized"


def number(value: float) -> str:
    """Three digits, with separators from 1,000 on."""
    return f"{value:,.0f}" if abs(value) >= 100 else f"{value:.3g}"


def describe_loads(regions: list[dict]) -> str:
    """The loads in a few words, such as ``1,000 N along -Z``."""
    words = []
    for region in regions:
        value = region.get("value")
        if region["kind"] == "pressure":
            words.append(f"{number(value)} MPa pressure")
        elif region["kind"] == "force":
            size = float(np.linalg.norm(value))
            axis = int(np.argmax(np.abs(value)))
            straight = abs(value[axis]) > 0.9999 * size
            words.append(f"{number(size)} N" + (f" along {'-' if value[axis] < 0 else '+'}{'XYZ'[axis]}" if straight else ""))
    return " and ".join(words)


def describe_setup(setup: Setup) -> tuple[str, ...]:
    """What a run would solve, one line each. It does not say whether the setup is complete."""
    held = setup.supports()
    return (
        f"Held: {held} {'place' if held == 1 else 'places'}" if held else "Held: nothing yet",
        f"Loaded: {describe_loads([setup.load_region(number) for number in setup.loads()]) or 'nothing yet'}",
        f"Grid: {number(setup.cell)} mm cells")


def title(report: dict) -> str:
    """What the picture shows, so that it can stand alone."""
    return "\n".join((
        f"{report['name']}, {describe_loads(report['regions'])}",
        f"Compliance {number(report['compliance_J'])} J, largest movement {number(report['largest_displacement_mm'])} mm",
        f"{number(report['cell_size_mm'])} mm cells, solved by Moris in {number(report['seconds'])} s"))


def optimized_title(report: dict) -> str:
    """The same for the new shape, next to the numbers of the whole part."""
    shape = report["optimized"]
    lines = [f"{report['name']}, optimized, {describe_loads(report['regions'])}",
             f"Compliance {number(shape['compliance_J'])} J, whole part {number(report['compliance_J'])} J",
             f"Volume {number(shape['volume_mm3'])} mm³, whole part {number(report['volume_mm3'])} mm³",
             f"{shape['designs']} designs by Moris in {number(shape['seconds_optimization'])} s, {number(shape['cell_size_mm'])} mm cells"]
    return "\n".join((*lines, *(["Unfinished shape, do not use it"] if shape["unfinished"] else [])))


def designs_title(report: dict, time: str) -> str:
    """The same for the designs on the way. Each of them has its own numbers on it. ``report`` is that of the whole part."""
    return "\n".join((f"{report['name']}, shape optimization, {describe_loads(report['regions'])}",
                      f"Compliance of the whole part {number(report['compliance_J'])} J",
                      f"{number(report['cell_size_mm'])} mm cells, {time}"))


def _attribute(mesh, name: str, kind: str, domain: str, slot: str, values: np.ndarray) -> None:
    mesh.attributes.new(name, kind, domain).data.foreach_set(slot, np.ascontiguousarray(values, np.float32).ravel())


def _mesh(name: str, data, mm: float) -> bpy.types.Mesh:
    """``mm`` is the length of one mm in the scene."""
    mesh = bpy.data.meshes.new(name)
    mesh.vertices.add(len(data["points"]))
    mesh.vertices.foreach_set("co", (data["points"] * mm).astype(np.float32).ravel())
    mesh.loops.add(len(data["loops"]))
    mesh.loops.foreach_set("vertex_index", data["loops"])
    mesh.polygons.add(len(data["sizes"]))
    mesh.polygons.foreach_set("loop_start", (np.cumsum(data["sizes"]) - data["sizes"]).astype(np.int32))
    mesh.update(calc_edges=True)
    _attribute(mesh, "displacement", "FLOAT_VECTOR", "POINT", "vector", data["displacement"])
    _attribute(mesh, "stress", "FLOAT", "FACE", "value", data["stress"])
    mesh.validate()  # Blender crashes on a mesh with a fault
    return mesh


def _identifier(modifier, name: str) -> str:
    for item in modifier.node_group.interface.items_tree:
        if item.item_type == "SOCKET" and item.in_out == "INPUT" and item.name == name:
            return item.identifier
    raise KeyError(f"{modifier.node_group.name} has no input {name!r}")


def set_input(modifier, name: str, value) -> None:
    """Set an input of a node modifier by its name. For a result, it can also be on a block."""
    socket = outcome.block_with(modifier.node_group, name)
    if socket is not None:
        socket.default_value = value
        return
    # Blender 5.3 moved these inputs from custom properties to modifier.properties.
    properties = getattr(modifier, "properties", None)
    if properties is not None:
        getattr(properties.inputs, _identifier(modifier, name)).value = value
    else:
        identifier = _identifier(modifier, name)
        choices = modifier.id_properties_ui(identifier).as_dict().get("items") if isinstance(value, str) else None
        if choices:  # a menu is stored as a number there
            value = next(choice[-1] for choice in choices if choice[1] == value)
        modifier[identifier] = value
        modifier.id_data.update_tag()  # Blender does not notice such a change by itself


def get_input(modifier, name: str):
    """The value of an input of a node modifier. For a result, it can also be on a block."""
    socket = outcome.block_with(modifier.node_group, name)
    if socket is not None:
        return socket.default_value
    properties = getattr(modifier, "properties", None)
    if properties is not None:
        return getattr(properties.inputs, _identifier(modifier, name)).value
    identifier = _identifier(modifier, name)
    choices = modifier.id_properties_ui(identifier).as_dict().get("items") or ()  # those of a menu, which is stored as a number
    return next((choice[1] for choice in choices if choice[-1] == modifier[identifier]), modifier[identifier])


SETTINGS = ("Show", "Exaggerate", "Lowest", "Highest", "Smooth Colors", "Cell Edges", "Color Bar", "Title", "Units per mm")


def use_blocks(modifier, name: str) -> None:
    """Give a result of an older version, which had all nodes in one group, the blocks. It keeps its settings."""
    if modifier.node_group is None or not modifier.node_group.name.startswith("Moris Result"):
        return
    settings = {key: get_input(modifier, key) for key in SETTINGS}
    modifier.node_group = outcome.new_tree(f"{name} Moris result")
    for key, value in settings.items():
        set_input(modifier, key, value)


def find(part, role: str):
    """The object that shows ``role`` of ``part``, or None."""
    # Before there were optimizations, a result had no role.
    return next((obj for obj in bpy.data.objects if obj.get(PART) == part and obj.get(ROLE, RESULT) == role), None)


def _object(part, role: str, placement: Matrix, mesh) -> bpy.types.Object:
    """The object for ``role`` with ``mesh``. If it exists, only its mesh is replaced, and its settings stay as they are."""
    obj = find(part, role)
    if obj is None:
        obj = bpy.data.objects.new(f"{part.name} {role}", mesh)
        (part.users_collection or (bpy.context.scene.collection,))[0].objects.link(obj)
        if role == DESIGNS:
            obj.modifiers.new("Moris Designs", "NODES").node_group = nodes.ensure("Designs")
        modifier = obj.modifiers.new(MODIFIER, "NODES")
        modifier.node_group = outcome.new_tree(f"{part.name} Moris {role}", has_deck=role != DESIGNS)
        if role == DESIGNS:  # they have no stress
            set_input(modifier, "Show", "Movement")
        obj[PART], obj[ROLE] = part, role
    else:
        old, obj.data = obj.data, mesh
        if not old.users:
            bpy.data.meshes.remove(old)
        if MODIFIER in obj.modifiers:
            use_blocks(obj.modifiers[MODIFIER], part.name)
    obj.matrix_world = placement
    return obj


def _describe(obj, text: str, mm: float) -> None:
    modifier = obj.modifiers.get(MODIFIER)
    if modifier is not None:  # the user may have removed it
        set_input(modifier, "Title", text)
        set_input(modifier, "Units per mm", mm)
    obj.update_tag()


def _show_deck(obj, part, file: Path) -> None:
    modifier = obj.modifiers.get(MODIFIER)
    if modifier is not None and outcome.is_ours(modifier.node_group) and file.is_file():
        outcome.show_deck(modifier.node_group, part.name, file.read_text(encoding="utf-8"))


def show(part, placement: Matrix, folder: Path, report: dict, mm: float) -> bpy.types.Object:
    """Add or replace the result of ``part``, and that of its optimized shape if there is one. Returns the newest."""
    obj = None
    for role, entry, text in ((RESULT, report, title), (OPTIMIZED, report.get("optimized"), optimized_title)):
        if entry is None:
            continue
        with np.load(folder / entry["result"]) as data:
            mesh = _mesh(f"{part.name} {role}", data, mm)
        obj = _object(part, role, placement, mesh)
        obj[REPORT] = json.dumps(report)
        _describe(obj, text(report), mm)
        _show_deck(obj, part, folder / entry.get("deck", ""))
    return obj


def add_design(part, placement: Matrix, folder: Path, design: dict, seconds: float, mm: float) -> bpy.types.Object:
    """Add one design of a running optimization. The first one replaces the designs of an earlier run.

    The designs are in a collection that is not in the scene. The node group Moris Designs shows one of them.
    """
    obj = find(part, DESIGNS)
    if obj is None:
        obj = _object(part, DESIGNS, placement, bpy.data.meshes.new(f"{part.name} designs"))
    group = obj.get("moris_designs")
    if group is None:
        group = obj["moris_designs"] = bpy.data.collections.new(f"{part.name} designs")
        set_input(obj.modifiers["Moris Designs"], "Designs", group)
    if design["number"] == 1:
        for old in list(group.objects):
            mesh = old.data
            bpy.data.objects.remove(old)
            bpy.data.meshes.remove(mesh)
    with np.load(folder / design["file"]) as data:
        mesh = _mesh(f"{part.name} design {design['number']:04d}", data, mm)
    facts = np.tile([design["number"], design["compliance_J"], 100 * design["share"]], (len(mesh.vertices), 1))
    _attribute(mesh, "moris_design", "FLOAT_VECTOR", "POINT", "vector", facts)
    group.objects.link(bpy.data.objects.new(mesh.name, mesh))
    obj.matrix_world = placement
    _describe(obj, designs_title(report_of(part), f"Moris runs for {number(seconds)} s so far"), mm)
    return obj


def end_designs(part, report: dict, mm: float) -> None:
    """Put the final run time on the designs."""
    obj = find(part, DESIGNS)
    if obj is not None and "optimized" in report:
        shape = report["optimized"]
        _describe(obj, designs_title(report, f"{shape['designs']} designs by Moris in {number(shape['seconds_optimization'])} s"), mm)


def report_of(part) -> dict | None:
    """The report of the last run of ``part``."""
    obj = find(part, RESULT)
    return json.loads(obj[REPORT]) if obj is not None and REPORT in obj else None
