"""Node trees to start from: one for the user's own part, and an example bracket that is made of nodes itself."""

from __future__ import annotations

import bpy

from . import nodes

MODIFIER = "Moris"


class Sheet:
    """Places nodes in a tree from left to right."""

    def __init__(self, name: str):
        self.tree = bpy.data.node_groups.new(name, "GeometryNodeTree")
        self.tree.is_modifier = True
        self.tree.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
        self.tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
        self.source = self.tree.nodes.new("NodeGroupInput")
        self.target = self.tree.nodes.new("NodeGroupOutput")

    def group(self, name: str, place: tuple[float, float], inputs: dict | None = None, label: str = ""):
        """Add one of the Moris groups. ``inputs`` are values or links by name."""
        node = self.tree.nodes.new("GeometryNodeGroup")
        node.node_tree = nodes.ensure(name)
        node.label = label or nodes.PREFIX + name
        node.width = 190
        node.location = place
        for key, value in (inputs or {}).items():
            if isinstance(value, bpy.types.NodeSocket):
                self.tree.links.new(value, node.inputs[key])
            else:
                node.inputs[key].default_value = value
        return node

    def chain(self, first, *following) -> None:
        """Link the geometry through some nodes and to the output of the tree."""
        for node in (*following, self.target):
            self.tree.links.new(first, node.inputs["Geometry"])
            first = node.outputs["Geometry"] if node is not self.target else None


def _fit(obj, tree) -> bpy.types.Modifier:
    modifier = obj.modifiers.get(MODIFIER) or obj.modifiers.new(MODIFIER, "NODES")
    modifier.node_group = tree
    return modifier


def add_setup(obj, scene_to_mm: float) -> bpy.types.Modifier:
    """Give ``obj`` a tree that holds its -X side and pulls its +X side down."""
    sheet = Sheet(f"{obj.name} Moris")
    part = sheet.source.outputs["Geometry"]
    depth = 0.1 / scene_to_mm
    left = sheet.group("Pick Side", (0, -260), {"Geometry": part, "Side": "-X", "Depth": depth}, "Pick Side: held")
    right = sheet.group("Pick Side", (240, -260), {"Geometry": part, "Side": "+X", "Depth": depth}, "Pick Side: pushed")
    chain = [sheet.group("Support", (240, 0), {"Selection": left.outputs["Selection"]}),
             sheet.group("Force", (480, 0), {"Selection": right.outputs["Selection"]}),
             sheet.group("Material", (720, 0)), sheet.group("Grid", (960, 0)), sheet.group("Preview", (1200, 0))]
    sheet.source.location, sheet.target.location = (-240, 0), (1440, 0)
    sheet.chain(part, *chain)
    return _fit(obj, sheet.tree)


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
    sheet = Sheet("Bracket Moris")
    for name, (value, text) in _BRACKET.items():
        socket = sheet.tree.interface.new_socket(name, in_out="INPUT", socket_type="NodeSocketFloat")
        socket.subtype, socket.min_value, socket.description = "DISTANCE", 0.0, text
        socket.default_value = value / scene_to_mm
    force = sheet.tree.interface.new_socket("Force", in_out="INPUT", socket_type="NodeSocketVector")
    force.default_value, force.description = (0.0, 0.0, -1000.0), "Total force of the bolt on the hole in the foot, in N"
    given = sheet.source.outputs

    shape = sheet.group("Example Bracket", (0, 0), {name: given[name] for name in _BRACKET})
    chain = []
    ring = sheet.tree.nodes.new("ShaderNodeMath")
    ring.operation, ring.label, ring.location = "MULTIPLY", "Twice the radius", (240, -740)
    ring.inputs[1].default_value = 2.0
    sheet.tree.links.new(given["Hole Radius"], ring.inputs[0])
    for row, axis in enumerate(((1.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0))):
        hole = sheet.group("Pick Hole", (240, -80 - 220 * row), {
            "Center": shape.outputs[f"Hole {row + 1}"], "Axis": axis, "Radius": given["Hole Radius"]}, f"Pick Hole: bolt {row + 1}")
        inputs = {"Selection": hole.outputs[0]}
        if row < 2:
            chain.append(sheet.group("Support", (480 + 480 * row, 0), inputs, f"Support: bolt {row + 1}"))
        else:
            chain.append(sheet.group("Force", (480 + 480 * row, 0), inputs | {"Force": given["Force"]}, f"Force: bolt {row + 1}"))
        # Rings of three hole diameters.
        chain.append(sheet.group("Keep", (720 + 480 * row, 0), inputs | {"Depth": ring.outputs[0]}, f"Keep: ring {row + 1}"))
    chain += [sheet.group("Material", (1920, 0)), sheet.group("Grid", (2160, 0), {"Cell Size": 2.5 / scene_to_mm}),
              sheet.group("Optimize", (2400, 0)), sheet.group("Preview", (2640, 0))]
    sheet.source.location, sheet.target.location = (-240, 0), (2880, 0)
    sheet.chain(shape.outputs[0], *chain)
    return sheet.tree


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
