"""The nodes of a result: blocks from top to bottom, each next to the lines of the input deck that ask Moris for what it shows."""

from __future__ import annotations

import re

import bpy

from . import deck, nodes, starter

# Block, its color, and what its lines of the deck are about.
BLOCKS = {
    "Output file": ((0.06, 0.24, 0.24), "output file"),
    "Design": ((0.10, 0.28, 0.12), "optimization"),
    "Load": ((0.40, 0.22, 0.05), "loads"),
    "Movement": ((0.12, 0.20, 0.32), "movement"),
    "Colors": ((0.30, 0.12, 0.28), "stress"),
    "Hot spots": ((0.36, 0.10, 0.10), ""),
    "Totals": ((0.26, 0.26, 0.06), "strain energy and volume"),
    "Turntable": ((0.20, 0.20, 0.34), ""),
    "Drawing only": ((0.16, 0.16, 0.16), ""),
}
FIRST = "Output file"  # not a block, but where the geometry comes in
_GROUPS = {"Design": "Result Design", "Load": "Result Load", "Movement": "Result Movement", "Colors": "Result Colors",
           "Hot spots": "Result Hot Spots", "Totals": "Result Totals", "Turntable": "Result Turntable", "Drawing only": "Result Drawing"}
OPTIONAL = ("Design", "Hot spots", "Turntable")  # only there while an animation needs them
_PLAIN = {
    "Hot spots": "Only the places with large values keep their color. The limit goes down in the animation.",
    "Turntable": "Turns the part about its middle. The supports and the loads stay as they were solved.",
    "Drawing only": "Draws the edges of the cells and the color bar. Nothing of it is in the deck.\n\n"
                    "The lines for the shape, the supports and the loads are next to the blocks of the part.",
}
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


def _new_block(tree, block: str) -> bpy.types.Node:
    node = tree.nodes.new("GeometryNodeGroup")
    node.node_tree, node.name, node.width = nodes.ensure(_GROUPS[block]), _NAME + block, starter.WIDTH
    return node


def _finish_block(tree, block: str, node) -> None:
    node.use_custom_color, node.color = True, BLOCKS[block][0]
    deck.new_frame(tree, f"Deck {_NAME}{block}", BLOCKS[block][0], f"{name_of(tree)}, {block}")


def refresh(tree) -> None:
    """Get the current groups for the blocks. A file keeps those that it was saved with."""
    for block, node in blocks_of(tree).items():
        if block in _GROUPS and node.node_tree is not None:
            node.node_tree = nodes.ensure(_GROUPS[block])


def insert(tree, block: str) -> bpy.types.Node | None:
    """Put an optional block at its place in the column. None if the user took the nodes apart too much for that."""
    present, order = blocks_of(tree), list(BLOCKS)
    if block in present:
        return present[block]
    above = [node for name, node in present.items() if order.index(name) < order.index(block)]
    if not above or "Geometry" not in above[-1].outputs:
        return None
    source = above[-1].outputs["Geometry"]
    targets = [link.to_socket for link in source.links]
    node = _new_block(tree, block)
    tree.links.new(source, node.inputs["Geometry"])
    for target in targets:
        tree.links.new(node.outputs["Geometry"], target)
    _finish_block(tree, block, node)
    explain(tree, block, _PLAIN.get(block, ""))
    return node


def take_out(tree, block: str) -> None:
    """Remove a block, and close the gap."""
    node, frame = blocks_of(tree).get(block), tree.nodes.get(f"Deck {_NAME}{block}")
    if node is not None:
        sources = [link.from_socket for link in node.inputs["Geometry"].links]
        targets = [link.to_socket for link in node.outputs["Geometry"].links]
        tree.nodes.remove(node)
        for target in targets if sources else ():
            tree.links.new(sources[0], target)
    if frame is not None:
        text = frame.text
        tree.nodes.remove(frame)
        if text is not None and text.users == text.use_fake_user:
            bpy.data.texts.remove(text)
    arrange(tree)


def explain(tree, block: str, text: str) -> None:
    """Write into the box next to a block that has no lines in the deck."""
    frame = tree.nodes.get(f"Deck {_NAME}{block}")
    if frame is not None:
        deck.fill(tree, frame, f"{name_of(tree)}, {block}", text)
        frame.label = f"{BLOCKS[block][1].capitalize()}, not in the input deck" if BLOCKS[block][1] else "Not in the input deck"
    arrange(tree)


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
    for block in _GROUPS:
        if block in OPTIONAL:
            continue
        node = _new_block(tree, block)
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
        _finish_block(tree, block, node)
    arrange(tree)
    return tree


def name_of(tree) -> str:
    return f"{tree.name} deck"


def arrange(tree) -> None:
    blocks = blocks_of(tree)
    frames = {block: tree.nodes.get(f"Deck {_NAME}{block}") for block in blocks}
    heights = {block: deck.height_of(frame) if frame is not None else 0.0 for block, frame in frames.items()}
    bottom = starter.stack(blocks, heights)
    for number, (block, node) in enumerate(item for item in blocks.items() if item[0] not in (FIRST, "Drawing only")):
        node.label = f"{number + 1}  {block}"
    if "Drawing only" in blocks:
        blocks["Drawing only"].label = "Drawing only"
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
    found["Drawing only"] = [_PLAIN["Drawing only"]]
    for block, (_, about) in BLOCKS.items():
        frame = tree.nodes.get(f"Deck {_NAME}{block}")
        if frame is not None and block not in OPTIONAL:
            deck.fill(tree, frame, f"{name_of(tree)}, {block}", "\n".join(found[block]))
            frame.label = f"Input deck, {about}: {name}" if about else "Not in the input deck"
    arrange(tree)
