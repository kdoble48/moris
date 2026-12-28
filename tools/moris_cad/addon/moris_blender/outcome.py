"""The nodes of a result: blocks from top to bottom, each next to the lines of the input deck that ask Moris for what it shows."""

from __future__ import annotations

import re

import bpy

from . import deck, nodes, starter

# Block, its color, and what its lines of the deck are about.
BLOCKS = {
    "Output file": ((0.06, 0.24, 0.24), "output file"),
    "Load": ((0.40, 0.22, 0.05), "loads"),
    "Movement": ((0.12, 0.20, 0.32), "movement"),
    "Colors": ((0.30, 0.12, 0.28), "stress"),
    "Totals": ((0.26, 0.26, 0.06), "strain energy and volume"),
    "Drawing only": ((0.16, 0.16, 0.16), ""),
}
FIRST = "Output file"  # not a block, but where the geometry comes in
_GROUPS = {"Load": "Result Load", "Movement": "Result Movement", "Colors": "Result Colors", "Totals": "Result Totals",
           "Drawing only": "Result Drawing"}
# What the add-on sets or reads stays on the modifier, and goes from there to a block.
_GIVEN = {"Movement": "Units per mm", "Totals": "Title", "Drawing only": "Color Bar"}
_NAME = "Result "  # before the name of a node, so that nobody takes it for one of the setup


def is_ours(tree) -> bool:
    return tree is not None and _NAME + FIRST in tree.nodes


def blocks_of(tree) -> dict[str, bpy.types.Node]:
    """The nodes by block, without those that the user removed. The first one is the input of the tree."""
    return {block: tree.nodes[_NAME + block] for block in BLOCKS if _NAME + block in tree.nodes}


def _input(tree, name: str, only: str):
    """A node with one input of the modifier, to stand where that is used."""
    node = tree.nodes.new("NodeGroupInput")
    node.name = name
    for socket in node.outputs:
        socket.hide = socket.name != only
    return node


def new_tree(name: str) -> bpy.types.NodeTree:
    tree = bpy.data.node_groups.new(name, "GeometryNodeTree")
    tree.is_modifier = True
    tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    for title, kind, text in (("Geometry", "Geometry", ""), ("Color Bar", "Bool", "Show the scale in the corner of the 3D view, and in that of a render"),
                              ("Title", "String", "Text above the color bar"),
                              ("Units per mm", "Float", "Length of a mm in the scene. The add-on sets it")):
        socket = tree.interface.new_socket(title, in_out="INPUT", socket_type=f"NodeSocket{kind}")
        socket.description = text
        if kind in ("Bool", "Float"):
            socket.default_value = True if kind == "Bool" else 1.0
    above = _input(tree, _NAME + FIRST, "Geometry")
    above.label, above.width = "Result from Moris", starter.WIDTH
    for number, (block, group) in enumerate(_GROUPS.items(), 1):
        node = tree.nodes.new("GeometryNodeGroup")
        node.node_tree, node.name, node.width = nodes.ensure(group), _NAME + block, starter.WIDTH
        node.label = f"{number}  {block}" if BLOCKS[block][1] else block
        for passed in ("Geometry", "Title"):
            if passed in node.inputs and passed in above.outputs and not above.outputs[passed].hide:
                tree.links.new(above.outputs[passed], node.inputs[passed])
        if block in _GIVEN:
            given = _input(tree, f"{_NAME}{block} input", _GIVEN[block])
            given.label = "From the modifier"
            tree.links.new(given.outputs[_GIVEN[block]], node.inputs[_GIVEN[block]])
        above = node
    end = tree.nodes.new("NodeGroupOutput")
    end.name = _NAME + "end"
    tree.links.new(above.outputs["Geometry"], end.inputs["Geometry"])
    for block, node in blocks_of(tree).items():
        node.use_custom_color, node.color = True, BLOCKS[block][0]
        deck.new_frame(tree, f"Deck {_NAME}{block}", BLOCKS[block][0], f"{name_of(tree)}, {block}")
    arrange(tree)
    return tree


def name_of(tree) -> str:
    return f"{tree.name} deck"


def arrange(tree) -> None:
    blocks = blocks_of(tree)
    frames = {block: tree.nodes.get(f"Deck {_NAME}{block}") for block in blocks}
    heights = {block: deck.height_of(frame) if frame is not None else 0.0 for block, frame in frames.items()}
    bottom = starter.stack(blocks, heights)
    for block, node in blocks.items():
        given = tree.nodes.get(f"{_NAME}{block} input")
        if given is not None:
            given.location = (-given.width - 80, node.location.y - 80)
        if frames[block] is not None:
            deck.place(frames[block], node, heights[block])
    if _NAME + "end" in tree.nodes:
        tree.nodes[_NAME + "end"].location = (0, bottom)


def block_with(tree, name: str):
    """The input ``name`` of a block, or None."""
    return next((node.inputs[name] for node in blocks_of(tree).values() if name in node.inputs and not node.inputs[name].is_linked), None)


# --- the text ----------------------------------------------------------------------------------------------------


def _block(section: str, item: str) -> str | None:
    """The block that shows what an item of the deck asks for."""
    if section == "VIS":
        return "Output file"
    asked = re.search(r"<(?:IQI|property)_name>(\w+)<", item)
    if asked and re.match(r"Prop(?!Area)\w*_load_\d", asked[1]):
        return "Load"
    return {"IQIUX": "Movement", "IQIUY": "Movement", "IQIUZ": "Movement", "IQIVonMises": "Colors",
            "IQIStrainEnergy": "Totals", "IQIVolume": "Totals", "PropUnit": "Totals"}.get(asked[1]) if asked else None


def show_deck(tree, name: str, text: str) -> None:
    """Put the lines of the deck that the part ``name`` was solved with next to the blocks."""
    found, _ = deck.split(text, _block, BLOCKS)
    found["Drawing only"] = ["Draws the edges of the cells and the color bar. Nothing of it is in the deck.", "",
                             "The lines for the shape, the supports and the loads are next to the blocks of the part."]
    for block, (_, about) in BLOCKS.items():
        frame = tree.nodes.get(f"Deck {_NAME}{block}")
        if frame is not None:
            deck.fill(tree, frame, f"{name_of(tree)}, {block}", "\n".join(found[block]))
            frame.label = f"Input deck, {about}: {name}" if about else "Not in the input deck"
    arrange(tree)
