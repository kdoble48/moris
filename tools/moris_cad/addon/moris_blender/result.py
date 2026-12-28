"""Puts a result into the scene, with the blocks of `outcome` on it."""

from __future__ import annotations

import json
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix

from . import outcome
from .setup import Setup

MODIFIER = "Moris Result"
PART, REPORT, SETUP = "moris_part", "moris_report", "moris_setup"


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


def has_input(modifier, name: str) -> bool:
    """Whether the input is still there. The user can remove the block that it is on."""
    tree = modifier.node_group
    return outcome.block_with(tree, name) is not None or any(
        item.item_type == "SOCKET" and item.in_out == "INPUT" and item.name == name for item in tree.interface.items_tree)


def get_input(modifier, name: str):
    """The value of an input of a node modifier. For a result, it can also be on a block."""
    socket = outcome.block_with(modifier.node_group, name)
    if socket is not None:
        return socket.default_value
    properties = getattr(modifier, "properties", None)
    if properties is not None:
        return getattr(properties.inputs, _identifier(modifier, name)).value
    return modifier[_identifier(modifier, name)]


SETTINGS = ("Show", "Exaggerate", "Lowest", "Highest", "Smooth Colors", "Cell Edges", "Color Bar", "Title", "Units per mm")


def use_blocks(modifier, name: str, with_load: bool = False) -> bool:
    """Give a result of an older version, which has no blocks, new ones. It keeps its settings. Returns whether it did.

    One with blocks stays as the user has changed it, unless it needs the block Load and has none.
    """
    tree = modifier.node_group
    if tree is None or not (tree.name.startswith("Moris Result")
                            or (with_load and outcome.is_ours(tree) and "Load" not in outcome.blocks_of(tree))):
        return False
    settings = {key: get_input(modifier, key) for key in SETTINGS if has_input(modifier, key)}
    texts = [node.text for node in tree.nodes if node.type == "FRAME" and node.text is not None]
    modifier.node_group = None
    # A node editor that shows the tree counts as a user, but is not in the map.
    if not tree.use_fake_user and not bpy.data.user_map(subset={tree})[tree]:  # else its name is taken, and the new one gets ".001"
        bpy.data.node_groups.remove(tree)
        for text in texts:
            if text.users == text.use_fake_user:  # Blender gives every text a user of its own
                bpy.data.texts.remove(text)
    modifier.node_group = outcome.new_tree(f"{name} Moris result")
    for key, value in settings.items():
        set_input(modifier, key, value)
    return True


def show(part, placement: Matrix, folder: Path, report: dict, mm: float) -> bpy.types.Object:
    """Add or replace the result of ``part``. The settings of an earlier result stay as they are."""
    name = f"{part.name} result"
    with np.load(folder / report["result"]) as data:
        mesh = _mesh(name, data, mm)
    obj = next((o for o in bpy.data.objects if o.get(PART) == part and o.type == "MESH"), None)
    if obj is None:
        obj = bpy.data.objects.new(name, mesh)
        (part.users_collection or (bpy.context.scene.collection,))[0].objects.link(obj)
        modifier = obj.modifiers.new(MODIFIER, "NODES")
        modifier.node_group = outcome.new_tree(f"{part.name} Moris result")
        obj[PART] = part
    else:
        old, obj.data = obj.data, mesh
        if not old.users:
            bpy.data.meshes.remove(old)
        modifier = obj.modifiers.get(MODIFIER)
        if modifier is not None:
            use_blocks(modifier, part.name)
    obj.matrix_world = placement
    obj[REPORT] = json.dumps(report)
    if modifier is not None:
        set_input(modifier, "Title", title(report))
        set_input(modifier, "Units per mm", mm)
        written = folder / report.get("deck", "")
        if outcome.is_ours(modifier.node_group) and written.is_file():
            outcome.show_deck(modifier.node_group, part.name, written.read_text(encoding="utf-8"))
    obj.update_tag()
    return obj


def report_of(obj) -> dict | None:
    return json.loads(obj[REPORT]) if obj is not None and REPORT in obj else None
