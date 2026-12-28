"""Node trees to start from: one for the user's own part, and an example bracket that is made of nodes itself.

Both have the same blocks from top to bottom, one for each step of the setup. Material, Grid and Drawing only are Moris nodes. The
others are groups that belong to the part, with Moris nodes inside."""

from __future__ import annotations

import bpy

from . import nodes

MODIFIER = "Moris"


# The steps of a setup, from top to bottom, with the color of their nodes. Optimize is only there if a shape is looked for. The last one
# is not a part of the analysis.
BLOCKS = {
    "Geometry": (0.10, 0.30, 0.16),
    "Supports": (0.35, 0.10, 0.10),
    "Loads": (0.40, 0.22, 0.05),
    "Material": (0.12, 0.20, 0.32),
    "Grid": (0.22, 0.16, 0.36),
    "Optimize": (0.05, 0.28, 0.32),
    "Drawing only": (0.16, 0.16, 0.16),
}
WIDTH, GAP = 300, 60


class Block(nodes.Group):
    """A step of one part, as a group of its own that the user can open and change."""

    def __init__(self, part: str, step: str, description: str):
        super().__init__(f"{part} {step}", description, shared=False)
        self.geometry = self.input("Geometry", "geometry")

    def add(self, name: str, inputs: dict, label: str = ""):
        """Add one of the Moris nodes."""
        return self.node("GeometryNodeGroup", inputs, node_tree=nodes.ensure(name), label=label, width=190)

    def side(self, geometry, default: str, depth: float, label: str):
        """Pick one side of the part, with a menu on the outside of the block. Returns the selection."""
        socket = self.tree.interface.new_socket("Side", in_out="INPUT", socket_type="NodeSocketMenu")
        socket.description = "The side of the part. Open the block with Tab to pick faces in another way"
        pick = self.add("Pick Side", {"Geometry": geometry, "Side": self._in.outputs["Side"], "Depth": depth}, label)
        socket.default_value = default  # the entries are only known once the socket is linked
        return pick.outputs["Selection"]

    def held(self) -> dict:
        """Inputs for the directions, for the nodes Support."""
        return {f"Hold {axis}": self.input(f"Hold {axis}", "bool", True, description=f"Stops movement along {axis}") for axis in "XYZ"}

    def finish(self, geometry) -> bpy.types.NodeTree:
        self.output("Geometry", "geometry", geometry)
        self.arrange()
        return self.tree


def blocks_of(tree) -> dict[str, bpy.types.Node]:
    """The blocks by step, without those that the user removed."""
    return {step: tree.nodes[step] for step in BLOCKS if step in tree.nodes and tree.nodes[step].type == "GROUP"}


def new_tree(name: str) -> bpy.types.NodeTree:
    """A tree for a modifier, with nothing but its ends."""
    tree = bpy.data.node_groups.new(name, "GeometryNodeTree")
    tree.is_modifier = True
    tree.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    tree.nodes.new("NodeGroupInput").name = "Start"
    tree.nodes.new("NodeGroupOutput").name = "End"
    return tree


def add_blocks(tree, groups: dict[str, bpy.types.NodeTree]) -> dict[str, bpy.types.Node]:
    """Add one node for each step and link them from top to bottom. Returns them by step. ``Optimize`` may be missing."""
    groups = groups | {"Material": nodes.ensure("Material"), "Grid": nodes.ensure("Grid"), "Drawing only": nodes.ensure("Preview")}
    geometry = tree.nodes["Start"].outputs["Geometry"]
    for number, step in enumerate((step for step in BLOCKS if step in groups), 1):
        node = tree.nodes.new("GeometryNodeGroup")
        node.node_tree, node.name, node.width = groups[step], step, WIDTH
        node.label = f"{number}  {step}" if step != "Drawing only" else step
        node.use_custom_color, node.color = True, BLOCKS[step]
        if "Geometry" in node.inputs:
            tree.links.new(geometry, node.inputs["Geometry"])
        geometry = node.outputs["Geometry"]
    tree.links.new(geometry, tree.nodes["End"].inputs["Geometry"])
    arrange(tree)
    return blocks_of(tree)


def stack(blocks: dict[str, bpy.types.Node], heights: dict[str, float]) -> float:
    """Place nodes below each other, and return where the next one would be."""
    y = 0.0
    for name, node in blocks.items():
        node.location = (0, y)
        sockets = sum(not socket.hide for socket in (*node.inputs, *node.outputs))
        y -= max(80 + 22 * sockets, heights.get(name, 0.0)) + GAP
    return y


def arrange(tree, heights: dict[str, float] | None = None) -> None:
    """Place the blocks below each other. ``heights`` is what stands next to them, by step."""
    y = stack(blocks_of(tree), heights or {})
    if "Start" in tree.nodes:
        start = tree.nodes["Start"]
        start.location = (0, 60 + 22 * len(start.outputs) + GAP)
    if "End" in tree.nodes:
        tree.nodes["End"].location = (0, y)


def _fit(obj, tree) -> bpy.types.Modifier:
    modifier = obj.modifiers.get(MODIFIER) or obj.modifiers.new(MODIFIER, "NODES")
    modifier.node_group = tree
    return modifier


def add_setup(obj, scene_to_mm: float) -> bpy.types.Modifier:
    """Give ``obj`` a tree that holds its -X side and pushes its +X side down."""
    depth = 0.1 / scene_to_mm
    shape = Block(obj.name, "Geometry", "Room for nodes that change the shape. The steps below follow it")

    supports = Block(obj.name, "Supports", "Where and how the part is held")
    side = supports.side(supports.geometry, "-X", depth, "Pick Side: held")
    held = supports.add("Support", {"Geometry": supports.geometry, "Selection": side, **supports.held()})

    loads = Block(obj.name, "Loads", "Where and how the part is loaded")
    side = loads.side(loads.geometry, "+X", depth, "Pick Side: pushed")
    force = loads.input("Force", "vector", (0.0, 0.0, -1000.0), description="Total force on this side, in N")
    pushed = loads.add("Force", {"Geometry": loads.geometry, "Selection": side, "Force": force})

    tree = new_tree(f"{obj.name} Moris")
    add_blocks(tree, {"Geometry": shape.finish(shape.geometry), "Supports": supports.finish(held.outputs["Geometry"]),
                      "Loads": loads.finish(pushed.outputs["Geometry"])})
    return _fit(obj, tree)


# Name, value in mm and tooltip of the dimensions of the example.
_BRACKET = {
    "Length": (80.0, "How far the foot reaches out"),
    "Height": (60.0, "Height of the wall"),
    "Width": (40.0, "Width of the bracket"),
    "Thickness": (10.0, "Thickness of the wall and the foot"),
    "Fillet": (8.0, "Radius of the inner corner"),
    "Hole Radius": (2.75, "Radius of the three bolt holes, here for M5"),
}
_QUARTER = 1.5707963267948966


def _bracket_shape(g: nodes.Group) -> None:
    """An L with a rounded inner corner, two bolt holes through its wall and one through its foot. Also gives the middles of the holes."""
    length, height, width, thick, fillet, radius = (
        g.input(name, "float", value, subtype="DISTANCE", min_value=0.0, description=text)
        for name, (value, text) in _BRACKET.items())

    def point(x, y, z):
        return g.node("ShaderNodeCombineXYZ", {"X": x, "Y": y, "Z": z}).outputs[0]

    def move(geometry, translation=(0.0, 0.0, 0.0), rotation=(0.0, 0.0, 0.0)):
        return g.node("GeometryNodeTransform", {"Geometry": geometry, "Translation": translation, "Rotation": rotation}).outputs[0]

    # The outline lies in the x-y plane, the only one that Fill Curve knows, and is turned up as a body.
    index = g.node("GeometryNodeInputIndex").outputs[0]
    corners = [(0.0, 0.0), (length, 0.0), (length, thick), (thick, thick), (thick, height), (0.0, height)]
    pick = g.node("GeometryNodeIndexSwitch", data_type="VECTOR")
    while len(pick.index_switch_items) < len(corners):
        pick.index_switch_items.new()
    g.link(index, pick.inputs["Index"])
    for number, (x, y) in enumerate(corners):
        g.link(point(x, y, 0.0), pick.inputs[1 + number])
    outline = g.node("GeometryNodePoints", {"Count": len(corners), "Position": pick.outputs[0]}).outputs[0]
    outline = g.node("GeometryNodePointsToCurves", {0: outline}).outputs[0]
    outline = g.node("GeometryNodeSetSplineCyclic", {0: outline, "Cyclic": True}).outputs[0]
    is_inner = g.node("FunctionNodeCompare", {"A": index, "B": 3}, data_type="INT", operation="EQUAL").outputs[0]
    outline = g.node("GeometryNodeFilletCurve", {"Curve": outline, "Mode": "Poly", "Count": 10,
                                                 "Radius": g.math("MULTIPLY", is_inner, fillet)}).outputs[0]
    face = g.node("GeometryNodeFillCurve", {"Curve": outline, "Mode": "N-gons"}).outputs[0]
    sides = g.node("GeometryNodeExtrudeMesh", {"Mesh": face, "Offset": (0.0, 0.0, 1.0), "Offset Scale": width}).outputs["Mesh"]
    body = g.node("GeometryNodeJoinGeometry")
    g.link(sides, body.inputs[0])
    g.link(g.node("GeometryNodeFlipFaces", {"Mesh": face}).outputs[0], body.inputs[0])
    body = g.node("GeometryNodeMergeByDistance", {"Geometry": body.outputs[0], "Distance": g.math("MULTIPLY", thick, 1e-4)}).outputs[0]
    body = move(body, point(0.0, width, 0.0), (_QUARTER, 0.0, 0.0))

    cut = g.node("GeometryNodeMeshBoolean", {"Mesh 1": body}, operation="DIFFERENCE", solver="EXACT")
    drill = g.node("GeometryNodeMeshCylinder", {"Vertices": 48, "Radius": radius, "Depth": g.math("MULTIPLY", thick, 4.0)}).outputs["Mesh"]
    middles = [point(0.0, g.math("MULTIPLY", width, share), g.math("MULTIPLY", height, 0.68)) for share in (0.25, 0.75)]
    for middle in middles:
        g.link(move(drill, middle, (0.0, _QUARTER, 0.0)), cut.inputs["Mesh 2"])
    # Two hole diameters from the end, so that a ring of three diameters fits.
    middles.append(point(g.math("SUBTRACT", length, g.math("MULTIPLY", radius, 4.0)), g.math("MULTIPLY", width, 0.5), 0.0))
    g.link(move(drill, middles[2]), cut.inputs["Mesh 2"])
    g.output("Geometry", "geometry", cut.outputs["Mesh"])
    for number, middle in enumerate(middles, 1):
        g.output(f"Hole {number}", "vector", middle)


nodes.GROUPS["Example Bracket"] = ("An L bracket with two bolt holes in its wall and one in its foot", _bracket_shape)


def bracket_tree(scene_to_mm: float) -> bpy.types.NodeTree:
    """The example: held at the two bolt holes of its wall and pushed down by a bolt in its foot. Its dimensions are inputs of the modifier."""
    tree = new_tree("Bracket Moris")
    for name, (value, text) in _BRACKET.items():
        socket = tree.interface.new_socket(name, in_out="INPUT", socket_type="NodeSocketFloat")
        socket.subtype, socket.min_value, socket.description = "DISTANCE", 0.0, text
        socket.default_value = value / scene_to_mm
    force = tree.interface.new_socket("Force", in_out="INPUT", socket_type="NodeSocketVector")
    force.default_value, force.description = (0.0, 0.0, -1000.0), "Total force of the bolt on the hole in the foot, in N"

    def radius_of(block):
        return block.input("Hole Radius", "float", 2.75 / scene_to_mm, subtype="DISTANCE", min_value=0.0)

    def wall_of(block, number: int, radius):
        """Pick the wall of a bolt hole. Returns the selection."""
        middle = block.input(f"Hole {number}", "vector", hide_value=True, description="Middle of the hole")
        axis = (1.0, 0.0, 0.0) if number < 3 else (0.0, 0.0, 1.0)
        return block.add("Pick Hole", {"Center": middle, "Axis": axis, "Radius": radius}, f"Pick Hole: bolt {number}").outputs["Selection"]

    supports = Block("Bracket", "Supports", "Holds the walls of the two bolt holes in the wall")
    radius = radius_of(supports)
    held, part = supports.held(), supports.geometry
    for number in (1, 2):
        part = supports.add("Support", {"Geometry": part, "Selection": wall_of(supports, number, radius), **held},
                            f"Support: bolt {number}").outputs["Geometry"]

    loads = Block("Bracket", "Loads", "Pushes on the wall of the bolt hole in the foot")
    radius = radius_of(loads)
    push = loads.input("Force", "vector", (0.0, 0.0, -1000.0), description="Total force of the bolt, in N")
    pushed = loads.add("Force", {"Geometry": loads.geometry, "Selection": wall_of(loads, 3, radius), "Force": push}, "Force: bolt 3")

    blocks = add_blocks(tree, {"Geometry": nodes.ensure("Example Bracket"), "Supports": supports.finish(part),
                               "Loads": loads.finish(pushed.outputs["Geometry"]), "Optimize": _bracket_optimize(radius_of, wall_of)})
    given = tree.nodes["Start"].outputs
    for step, names in (("Geometry", _BRACKET), ("Supports", ["Hole Radius"]), ("Loads", ["Hole Radius", "Force"]), ("Optimize", ["Hole Radius"])):
        for name in names:
            tree.links.new(given[name], blocks[step].inputs[name])
    for step, numbers in (("Supports", (1, 2)), ("Loads", (3,)), ("Optimize", (1, 2, 3))):
        for number in numbers:
            tree.links.new(blocks["Geometry"].outputs[f"Hole {number}"], blocks[step].inputs[f"Hole {number}"])
    blocks["Grid"].inputs["Cell Size"].default_value = 2.5 / scene_to_mm
    return tree


def _bracket_optimize(radius_of, wall_of) -> bpy.types.NodeTree:
    block = Block("Bracket", "Optimize", "What the button Optimize may change. It leaves a ring of material around each bolt hole")
    radius, part = radius_of(block), block.geometry
    share = block.input("Material to Keep", "float", 0.6, min_value=0.05, max_value=0.99, subtype="FACTOR",
                        description="Share of the material that may stay. Moris looks for the stiffest shape with it")
    ring = block.math("MULTIPLY", radius, 2.0)  # that makes the rings three hole diameters wide
    for number in (1, 2, 3):
        part = block.add("Keep", {"Geometry": part, "Selection": wall_of(block, number, radius), "Depth": ring},
                         f"Keep: ring {number}").outputs["Geometry"]
    return block.finish(block.add("Optimize", {"Geometry": part, "Material to Keep": share}).outputs["Geometry"])


def add_bracket(context, scene_to_mm: float) -> bpy.types.Object:
    """Add the example to the scene and select it."""
    obj = bpy.data.objects.new("Bracket", bpy.data.meshes.new("Bracket"))
    context.collection.objects.link(obj)
    _fit(obj, bracket_tree(scene_to_mm))
    for other in context.selected_objects:
        other.select_set(False)
    obj.select_set(True)
    context.view_layer.objects.active = obj
    return obj
