"""The geometry node groups of the add-on.

A node group writes what it says as attributes on the faces of the part, and `setup.read` takes them from there.
So every value can be linked, driven, animated, or made by the user's own nodes instead of ours. The attributes
are listed in ``CONTRACT``. A value that belongs to the whole part is the same on every face.
"""

from __future__ import annotations

from collections.abc import Callable

import bpy

PREFIX = "Moris "
VERSION = 2  # raise it when a group changes, so that files with older groups get the new ones

# Attribute, type, meaning. All of them are on faces.
CONTRACT = {
    "moris_support": ("INT", "directions that are held: 1 for x, 2 for y, 4 for z, added up. 0 is free"),
    "moris_support_number": ("INT", "number of the support node that holds this face, from 1"),
    "moris_support_count": ("INT", "how many support nodes there are, on every face. It shows if one of them picks no face"),
    "moris_load": ("INT", "number of the load on this face, from 1. 0 is no load"),
    "moris_load_count": ("INT", "how many load nodes there are, on every face"),
    "moris_overlap": ("INT", "1 where a load took the face of another load, or a support that of another support"),
    "moris_load_kind": ("INT", "1 for a total force in N, 2 for a pressure in MPa"),
    "moris_load_value": ("FLOAT_VECTOR", "the force of the whole load, or (pressure, 0, 0)"),
    "moris_material": ("FLOAT_VECTOR", "Young's modulus in GPa, Poisson's ratio, density in kg/m³"),
    "moris_cell_size": ("FLOAT", "edge of a grid cell, in scene units"),
    "moris_order": ("INT", "1 for linear and 2 for quadratic elements"),
    "moris_keep": ("FLOAT", "depth of the material behind this face that an optimization has to leave, in scene units"),
    "moris_keep_number": ("INT", "number of the Keep node of this face, from 1"),
    "moris_keep_count": ("INT", "how many Keep nodes there are, on every face"),
    "moris_share": ("FLOAT", "share of the material that an optimization may leave. 0 is no optimization"),
    "moris_designs": ("INT", "the most designs that an optimization may try"),
    "moris_perimeter_penalty": ("FLOAT", "price of free surface in an optimization, against thin lips and grooves. 0 is the default, 0.5"),
}
FORCE, PRESSURE = 1, 2

# Young's modulus in GPa, Poisson's ratio, density in kg/m³. The values of moris_cad.cases.
MATERIALS = {
    "Aluminum": (69.0, 0.33, 2700.0),
    "Steel": (210.0, 0.30, 7850.0),
    "Titanium": (114.0, 0.34, 4430.0),
    "PLA": (3.5, 0.36, 1240.0),
}
SIDES = {"-X": (-1, 0, 0), "+X": (1, 0, 0), "-Y": (0, -1, 0), "+Y": (0, 1, 0), "-Z": (0, 0, -1), "+Z": (0, 0, 1)}

SUPPORT_COLOR, LOAD_COLOR, GRID_COLOR = (0.80, 0.03, 0.03, 1), (1.0, 0.33, 0.0, 1), (0.35, 0.35, 0.35, 1)

_SOCKETS = {
    "geometry": "NodeSocketGeometry", "bool": "NodeSocketBool", "int": "NodeSocketInt", "float": "NodeSocketFloat",
    "vector": "NodeSocketVector", "object": "NodeSocketObject", "collection": "NodeSocketCollection", "string": "NodeSocketString",
    "menu": "NodeSocketMenu",
}


class Group:
    """Builds one node group. Every method that adds a node returns its first output.

    A ``shared`` one is ours: it has our prefix, and `ensure` replaces it when it changes. Others belong to the user."""

    def __init__(self, name: str, description: str, shared: bool = True):
        self.tree = bpy.data.node_groups.new(PREFIX + name if shared else name, "GeometryNodeTree")
        self.tree.description = description
        if shared:
            self.tree["moris_version"] = VERSION
            self.tree.use_fake_user = True
        self._in = self.tree.nodes.new("NodeGroupInput")
        self._out = self.tree.nodes.new("NodeGroupOutput")

    # --- the outside of the group

    def input(self, name: str, kind: str, default=None, *, description: str = "", field: bool = False, **settings):
        """Add an input. Without ``field``, it takes one value and not a different one for every face."""
        socket = self.tree.interface.new_socket(name, in_out="INPUT", socket_type=_SOCKETS[kind])
        socket.description = description
        if default is not None:
            socket.default_value = default
        if kind in ("bool", "int", "float", "vector") and not field:
            socket.structure_type = "SINGLE"
        for key, value in settings.items():
            setattr(socket, key, value)
        return self._in.outputs[name]

    def output(self, name: str, kind: str, link) -> None:
        self.tree.interface.new_socket(name, in_out="OUTPUT", socket_type=_SOCKETS[kind])
        self.link(link, self._out.inputs[name])

    def menu(self, name: str, choices: dict[str, object], default: str, kind: str = "VECTOR", description: str = ""):
        """Add a menu input, and return the value that belongs to the chosen entry."""
        switch = self.tree.nodes.new("GeometryNodeMenuSwitch")
        switch.data_type = kind
        switch.enum_items.clear()
        for choice in choices:
            switch.enum_items.new(choice)
        for choice, value in choices.items():
            self._set(switch.inputs[choice], value)
        socket = self.tree.interface.new_socket(name, in_out="INPUT", socket_type=_SOCKETS["menu"])
        socket.description = description
        self.link(self._in.outputs[name], switch.inputs["Menu"])
        socket.default_value = default  # the entries are only known once the socket is linked
        return switch.outputs["Output"]

    def pass_menu(self, name: str, target, default: str) -> None:
        """Add a menu input with the entries of the menu socket ``target``."""
        socket = self.tree.interface.new_socket(name, in_out="INPUT", socket_type=_SOCKETS["menu"])
        self.link(self._in.outputs[name], target)
        socket.default_value = default

    # --- the inside

    def inner(self, name: str, inputs: dict):
        """Add one of the Moris groups. Returns its first output."""
        return self.node("GeometryNodeGroup", inputs, node_tree=ensure(name), label=name, width=180).outputs[0]

    def link(self, source, target) -> None:
        self.tree.links.new(source, target)

    def _set(self, socket, value) -> None:
        if isinstance(value, bpy.types.NodeSocket):
            self.link(value, socket)
        else:
            socket.default_value = value

    def node(self, kind: str, inputs: dict | None = None, **settings):
        """Add a node. ``inputs`` are values or links by socket name or number."""
        node = self.tree.nodes.new(kind)
        for key, value in settings.items():
            setattr(node, key, value)
        for key, value in (inputs or {}).items():
            # Sockets of other data types have the same name and are switched off.
            socket = node.inputs[key] if isinstance(key, int) else next(
                s for s in node.inputs if s.name == key and s.enabled)
            self._set(socket, value)
        return node

    def math(self, operation: str, *values):
        return self.node("ShaderNodeMath", dict(enumerate(values)), operation=operation).outputs[0]

    def vector(self, operation: str, *values):
        node = self.node("ShaderNodeVectorMath", dict(enumerate(values)), operation=operation)
        return node.outputs["Value" if operation in ("DOT_PRODUCT", "LENGTH", "DISTANCE") else "Vector"]

    def scale(self, vector, factor):
        return self.node("ShaderNodeVectorMath", {0: vector, "Scale": factor}, operation="SCALE").outputs["Vector"]

    def both(self, *values):
        result = values[0]
        for value in values[1:]:
            result = self.node("FunctionNodeBooleanMath", {0: result, 1: value}, operation="AND").outputs[0]
        return result

    def switch(self, kind: str, condition, false, true):
        inputs = {"Switch": condition}
        inputs |= {name: value for name, value in (("False", false), ("True", true)) if value is not None}
        return self.node("GeometryNodeSwitch", inputs, input_type=kind).outputs[0]

    def attribute(self, name: str, kind: str):
        return self.node("GeometryNodeInputNamedAttribute", {"Name": name}, data_type=kind).outputs["Attribute"]

    def store(self, geometry, name: str, value, selection=True):
        kind = CONTRACT[name][0]
        inputs = {"Geometry": geometry, "Selection": selection, "Name": name, "Value": value}
        return self.node("GeometryNodeStoreNamedAttribute", inputs, data_type=kind, domain="FACE").outputs["Geometry"]

    def arrange(self) -> None:
        """Place the nodes in columns, each one to the right of what it reads."""
        depth: dict = {}

        def column(node) -> int:
            if node not in depth:
                depth[node] = 0
                depth[node] = max((column(link.from_node) + 1 for socket in node.inputs for link in socket.links), default=0)
            return depth[node]

        columns: dict[int, list] = {}
        for node in self.tree.nodes:
            columns.setdefault(column(node), []).append(node)
        rows: dict = {}
        for index, nodes in sorted(columns.items()):
            # Next to what they read, so that fewer links cross.
            above = {node: [rows[link.from_node] for socket in node.inputs for link in socket.links] for node in nodes}
            nodes.sort(key=lambda node: sum(above[node]) / len(above[node]) if above[node] else 0.0)
            for row, node in enumerate(nodes):
                rows[node] = row
                node.location = (260 * index, -230 * row)


# --- what the user puts on a part --------------------------------------------------------------------------------


def _support(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    selection = g.input("Selection", "bool", True, field=True, hide_value=True, description="Faces that are held")
    held = [g.input(f"Hold {axis}", "bool", True, description=f"Stops movement along {axis}") for axis in "XYZ"]
    geometry = _count(g, geometry, selection, "moris_support_number", "moris_support_count")
    x, y, z = (g.math("MULTIPLY", axis, factor) for axis, factor in zip(held, (1.0, 2.0, 4.0)))
    g.output("Geometry", "geometry", g.store(geometry, "moris_support", g.math("ADD", g.math("ADD", x, y), z), selection))


def _count(g: Group, geometry, selection, number: str, count: str, once: bool = True):
    """Give the picked faces the next number. The count is on every face, so it is known even if this node picks none.
    ``once`` marks faces that already have a number."""
    if once:
        taken = g.both(selection, g.math("GREATER_THAN", g.attribute(number, "INT"), 0.5))
        geometry = g.store(geometry, "moris_overlap", 1, taken)
    highest = g.node("GeometryNodeAttributeStatistic", {"Geometry": geometry, "Attribute": g.attribute(count, "INT")}, domain="FACE")
    following = g.math("ADD", highest.outputs["Max"], 1.0)
    # The new number is read before it is written, so the picked faces come first.
    return g.store(g.store(geometry, number, following, selection), count, following)


def _add_load(g: Group, geometry, selection, kind: int, value):
    """Write a load with a number of its own, so that two loads with the same value stay two loads."""
    geometry = _count(g, geometry, selection, "moris_load", "moris_load_count")
    for name, entry in (("moris_load_kind", kind), ("moris_load_value", value)):
        geometry = g.store(geometry, name, entry, selection)
    g.output("Geometry", "geometry", geometry)


def _force(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    selection = g.input("Selection", "bool", True, field=True, hide_value=True, description="Faces that are pushed")
    force = g.input("Force", "vector", (0.0, 0.0, -1000.0), description="Total force on all these faces together, in N")
    _add_load(g, geometry, selection, FORCE, force)


def _pressure(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    selection = g.input("Selection", "bool", True, field=True, hide_value=True, description="Faces under pressure")
    pressure = g.input("Pressure", "float", 1.0, description="Pressure in MPa. A positive one pushes into the part")
    _add_load(g, geometry, selection, PRESSURE, g.node("ShaderNodeCombineXYZ", {"X": pressure}).outputs[0])


def _material(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    custom = (0.0, 0.0, 0.0)
    chosen = g.menu("Material", {**MATERIALS, "Custom": custom}, "Aluminum", description="Custom uses the values below")
    own = g.node("ShaderNodeCombineXYZ", {
        "X": g.input("Young's Modulus", "float", 69.0, min_value=0.0, description="In GPa, for Custom"),
        "Y": g.input("Poisson's Ratio", "float", 0.33, min_value=0.0, max_value=0.49, description="For Custom"),
        "Z": g.input("Density", "float", 2700.0, min_value=0.0, description="In kg/m³, for Custom")}).outputs[0]
    is_custom = g.node("FunctionNodeCompare", {"A": g.vector("LENGTH", chosen), "B": 0.0, "Epsilon": 0.001},
                       data_type="FLOAT", operation="EQUAL").outputs[0]
    g.output("Geometry", "geometry", g.store(geometry, "moris_material", g.switch("VECTOR", is_custom, chosen, own)))


def _grid(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    size = g.input("Cell Size", "float", 0.0, min_value=0.0, subtype="DISTANCE",
                   description="Edge of a grid cell. 0 takes a 30th of the longest side of the part")
    quadratic = g.input("Quadratic", "bool", True, description="More accurate stress, about 5 times slower than linear")
    box = g.node("GeometryNodeBoundBox", {"Geometry": geometry})
    sides = g.node("ShaderNodeSeparateXYZ", {0: g.vector("SUBTRACT", box.outputs["Max"], box.outputs["Min"])}).outputs
    longest = g.math("MAXIMUM", g.math("MAXIMUM", sides[0], sides[1]), sides[2])
    given = g.math("GREATER_THAN", size, 0.0)
    size = g.switch("FLOAT", given, g.math("DIVIDE", longest, 30.0), size)
    geometry = g.store(geometry, "moris_cell_size", size)
    g.output("Geometry", "geometry", g.store(geometry, "moris_order", g.math("ADD", quadratic, 1.0)))


def _keep(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    selection = g.input("Selection", "bool", True, field=True, hide_value=True, description="Faces that keep the material behind them")
    depth = g.input("Depth", "float", 0.007, min_value=0.0, subtype="DISTANCE",
                    description="How much material stays. Twice the radius of a bolt hole gives a ring of three hole diameters")
    geometry = _count(g, geometry, selection, "moris_keep_number", "moris_keep_count", once=False)
    g.output("Geometry", "geometry", g.store(geometry, "moris_keep", depth, selection))


def _optimize(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    share = g.input("Material to Keep", "float", 0.6, min_value=0.05, max_value=0.99, subtype="FACTOR",
                    description="Share of the material that may stay. Moris looks for the stiffest shape with it")
    designs = g.input("Most Designs", "int", 200, min_value=1, description="It stops earlier when the shape has settled")
    penalty = g.input("Perimeter Penalty", "float", 0.5, min_value=0.0,
                      description="Price of free surface. Raise it if the shape has thin lips, grooves or necks. It costs some stiffness. 0 is the default, 0.5")
    for name, value in (("moris_share", share), ("moris_designs", designs), ("moris_perimeter_penalty", penalty)):
        geometry = g.store(geometry, name, value)
    g.output("Geometry", "geometry", geometry)


# --- picking faces -----------------------------------------------------------------------------------------------


def _pick_side(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    direction = g.menu("Side", SIDES, "-X", description="Side of the part, along its own axes")
    depth = g.input("Depth", "float", 0.001, min_value=0.0, subtype="DISTANCE",
                    description="How far behind the outermost point a face may lie")
    along = g.vector("DOT_PRODUCT", g.node("GeometryNodeInputPosition").outputs[0], direction)
    outermost = g.node("GeometryNodeAttributeStatistic", {"Geometry": geometry, "Attribute": along}).outputs["Max"]
    near = g.math("GREATER_THAN", along, g.math("SUBTRACT", outermost, g.math("ADD", depth, 1e-6)))
    # Read on the corners: a face counts if all of it is near the side.
    near = g.node("GeometryNodeFieldOnDomain", {0: near}, data_type="FLOAT", domain="FACE").outputs[0]
    facing = g.math("GREATER_THAN", g.vector("DOT_PRODUCT", g.node("GeometryNodeInputNormal").outputs[0], direction), 0.7)
    g.output("Selection", "bool", g.both(facing, g.math("GREATER_THAN", near, 0.999)))


def _pick_hole(g: Group) -> None:
    center = g.input("Center", "vector", (0.0, 0.0, 0.0), subtype="TRANSLATION", description="Any point on the axis of the hole")
    axis = g.vector("NORMALIZE", g.input("Axis", "vector", (0.0, 0.0, 1.0), description="Direction of the hole"))
    radius = g.input("Radius", "float", 0.004, min_value=0.0, subtype="DISTANCE")
    offset = g.vector("SUBTRACT", g.node("GeometryNodeInputPosition").outputs[0], center)
    across = g.vector("LENGTH", g.vector("SUBTRACT", offset, g.vector("PROJECT", offset, axis)))
    # The middle of a facet lies inside the circle, by less than 10% from 8 facets on.
    close = g.math("LESS_THAN", g.math("ABSOLUTE", g.math("SUBTRACT", across, radius)), g.math("MULTIPLY", radius, 0.1))
    normal = g.node("GeometryNodeInputNormal").outputs[0]
    wall = g.math("LESS_THAN", g.math("ABSOLUTE", g.vector("DOT_PRODUCT", normal, axis)), 0.3)
    g.output("Selection", "bool", g.both(close, wall))


def _pick_box(g: Group) -> None:
    box = g.input("Box", "object", description="An empty of the kind Cube. Faces with their middle inside it are picked")
    info = g.node("GeometryNodeObjectInfo", {"Object": box}, transform_space="RELATIVE")
    inverse = g.node("FunctionNodeInvertMatrix", {0: info.outputs["Transform"]}).outputs[0]
    position = g.node("GeometryNodeInputPosition").outputs[0]
    local = g.node("FunctionNodeTransformPoint", {"Vector": position, "Transform": inverse}).outputs[0]
    sides = g.node("ShaderNodeSeparateXYZ", {0: g.vector("ABSOLUTE", local)}).outputs
    outermost = g.math("MAXIMUM", g.math("MAXIMUM", sides[0], sides[1]), sides[2])
    exists = g.node("FunctionNodeCompare", {"A": info.outputs["Scale"], "B": (0.0, 0.0, 0.0), "Epsilon": 1e-9},
                    data_type="VECTOR", operation="NOT_EQUAL").outputs[0]
    g.output("Selection", "bool", g.both(g.math("LESS_THAN", outermost, 1.0), exists))


def _pick_joints(g: Group) -> None:
    held, loaded = (g.math("GREATER_THAN", g.attribute(name, "INT"), 0.5) for name in ("moris_support", "moris_load"))
    g.output("Selection", "bool", g.math("MAXIMUM", held, loaded))


def _pick_marked(g: Group) -> None:
    name = g.input("Name", "string", "support", description="The name given to Mark Faces in the panel")
    full = g.node("GeometryNodeStringJoin", {"Delimiter": ""})
    start = g.node("FunctionNodeInputString", string="moris_mark_").outputs[0]
    g.link(name, full.inputs["Strings"])
    g.link(start, full.inputs["Strings"])  # the last link is the first string
    g.output("Selection", "bool", g.attribute(full.outputs[0], "BOOLEAN"))


# --- preview -----------------------------------------------------------------------------------------------------


def flat_material(name: str, color) -> bpy.types.Material:
    """A material in one color, the same in the solid view and in a render."""
    material = bpy.data.materials.get(name)
    if material is None:
        material = bpy.data.materials.new(name)
        material.use_fake_user = True
        material.diffuse_color = color
        nodes = material.node_tree.nodes
        nodes["Principled BSDF"].inputs["Base Color"].default_value = color
        nodes["Principled BSDF"].inputs["Roughness"].default_value = 0.6
    return material


def _preview(g: Group) -> None:
    """Everything it draws is an instance, never a part of the mesh, so it can not end up in the analysis."""
    geometry = g.input("Geometry", "geometry")
    show = g.input("Show", "bool", True, description="Draw supports, loads and cells")
    size = g.input("Arrow Size", "float", 1.0, min_value=0.0, description="1 draws a force as long as a quarter of the longest side")
    cells = g.input("Show Cells", "bool", False, description="Draw the cells of the Moris grid on the back of its box")

    box = g.node("GeometryNodeBoundBox", {"Geometry": geometry})
    span = g.vector("SUBTRACT", box.outputs["Max"], box.outputs["Min"])
    sides = g.node("ShaderNodeSeparateXYZ", {0: span}).outputs
    longest = g.math("MAXIMUM", g.math("MAXIMUM", sides[0], sides[1]), sides[2])
    length = g.math("MULTIPLY", longest, g.math("MULTIPLY", size, 0.125))

    def points(chosen):
        return g.node("GeometryNodeDistributePointsOnFaces",
                      {"Mesh": geometry, "Selection": chosen, "Distance Min": g.math("MULTIPLY", length, 0.8),
                       "Density Max": g.math("DIVIDE", 30.0, g.math("MULTIPLY", length, length))},
                      distribute_method="POISSON")

    def faces(attribute: str):
        """A copy of some faces, a little in front of the part."""
        chosen = g.math("GREATER_THAN", g.attribute(attribute, "INT"), 0.5)
        copy = g.node("GeometryNodeSeparateGeometry", {"Geometry": geometry, "Selection": chosen}, domain="FACE").outputs[0]
        lift = g.scale(g.node("GeometryNodeInputNormal").outputs[0], g.math("MULTIPLY", longest, 0.001))
        copy = g.node("GeometryNodeSetPosition", {"Geometry": copy, "Offset": lift}).outputs[0]
        return g.node("GeometryNodeGeometryToInstance", {0: copy}).outputs[0]

    def paint(item, material):
        return g.node("GeometryNodeSetMaterial", {"Geometry": item, "Material": material}).outputs[0]

    # An arrow of length 1 along z that ends at the origin, so it touches the face it pushes.
    shaft = g.node("GeometryNodeMeshCylinder", {"Vertices": 12, "Radius": 0.035, "Depth": 0.7}).outputs["Mesh"]
    shaft = g.node("GeometryNodeTransform", {"Geometry": shaft, "Translation": (0, 0, -0.65)}).outputs[0]
    head = g.node("GeometryNodeMeshCone", {"Vertices": 16, "Radius Bottom": 0.11, "Depth": 0.3}).outputs["Mesh"]
    head = g.node("GeometryNodeTransform", {"Geometry": head, "Translation": (0, 0, -0.3)}).outputs[0]
    arrow = g.node("GeometryNodeJoinGeometry")
    g.link(shaft, arrow.inputs[0])
    g.link(head, arrow.inputs[0])

    number = g.attribute("moris_load", "INT")
    value = g.attribute("moris_load_value", "FLOAT_VECTOR")
    is_loaded = g.math("GREATER_THAN", number, 0.5)
    is_pressure = g.math("GREATER_THAN", g.attribute("moris_load_kind", "INT"), 1.5)

    # A pressure has small arrows all over its faces.
    pushed = points(g.both(is_loaded, is_pressure))
    # Normals are known on the faces only, so the points carry them.
    sign = g.math("SIGN", g.node("ShaderNodeSeparateXYZ", {0: value}).outputs[0])
    turn = g.node("FunctionNodeAlignRotationToVector", {
        "Vector": g.scale(pushed.outputs["Normal"], g.math("MULTIPLY", sign, -1.0))}, axis="Z").outputs[0]
    pressures = g.node("GeometryNodeInstanceOnPoints", {
        "Points": pushed.outputs["Points"], "Instance": arrow.outputs[0], "Rotation": turn, "Scale": length}).outputs[0]

    # A force has one large arrow for each patch of faces, at the middle of the patch. It ends where the patch begins, so that the arrow
    # of a force on the wall of a hole does not hide in the part.
    is_force = g.both(is_loaded, g.math("LESS_THAN", g.attribute("moris_load_kind", "INT"), 1.5))
    patches = g.node("GeometryNodeSeparateGeometry", {"Geometry": geometry, "Selection": is_force}, domain="FACE").outputs[0]
    patch = g.math("ADD", g.math("MULTIPLY", g.node("GeometryNodeInputMeshIsland").outputs["Island Index"], 1000.0), number)
    position = g.node("GeometryNodeInputPosition").outputs[0]
    area = g.node("GeometryNodeInputMeshFaceArea").outputs[0]

    def total(field, kind: str):
        return g.node("GeometryNodeAccumulateField", {"Value": field, "Group ID": patch}, data_type=kind, domain="FACE").outputs["Total"]

    def least(field, domain: str):
        return g.node("GeometryNodeFieldMinAndMax", {"Value": field, "Group ID": patch}, data_type="FLOAT", domain=domain).outputs["Min"]

    middle = g.scale(total(g.scale(position, area), "FLOAT_VECTOR"), g.math("DIVIDE", 1.0, total(area, "FLOAT")))
    ahead = g.vector("NORMALIZE", value)
    begin = least(g.vector("DOT_PRODUCT", position, ahead), "CORNER")
    tip = g.vector("ADD", middle, g.scale(ahead, g.math("SUBTRACT", begin, g.vector("DOT_PRODUCT", middle, ahead))))
    index = g.node("GeometryNodeInputIndex").outputs[0]
    is_first = g.math("LESS_THAN", g.math("SUBTRACT", index, least(index, "FACE")), 0.5)
    tips = g.node("GeometryNodeMeshToPoints", {"Mesh": patches, "Selection": is_first, "Position": tip}, mode="FACES").outputs[0]
    turn = g.node("FunctionNodeAlignRotationToVector", {"Vector": value}, axis="Z").outputs[0]
    forces = g.node("GeometryNodeInstanceOnPoints", {
        "Points": tips, "Instance": arrow.outputs[0], "Rotation": turn, "Scale": g.math("MULTIPLY", length, 2.0)}).outputs[0]

    # A support is a small cone that stands on the face.
    held = points(g.math("GREATER_THAN", g.attribute("moris_support", "INT"), 0.5))
    foot = g.node("GeometryNodeMeshCone", {"Vertices": 4, "Radius Bottom": 0.16, "Depth": 0.24}).outputs["Mesh"]
    foot = g.node("GeometryNodeTransform", {"Geometry": foot, "Translation": (0, 0, -0.24)}).outputs[0]
    turn = g.node("FunctionNodeAlignRotationToVector", {"Vector": g.scale(held.outputs["Normal"], -1.0)}, axis="Z").outputs[0]
    feet = g.node("GeometryNodeInstanceOnPoints", {
        "Points": held.outputs["Points"], "Instance": foot, "Rotation": turn, "Scale": length}).outputs[0]

    # The box and the cells of the grid, by the rule of moris_cad.step: 2.37 cells of margin, and 5 cells more than the part.
    cell = g.node("GeometryNodeAttributeStatistic", {
        "Geometry": geometry, "Attribute": g.attribute("moris_cell_size", "FLOAT")}, domain="FACE").outputs["Max"]
    margin = g.math("MULTIPLY", cell, 2.37)
    low = g.vector("SUBTRACT", box.outputs["Min"], g.node("ShaderNodeCombineXYZ", {0: margin, 1: margin, 2: margin}).outputs[0])
    counts = [g.math("ADD", g.math("CEIL", g.math("SUBTRACT", g.math("DIVIDE", side, cell), 1e-4)), 5.0) for side in sides]
    lengths = [g.math("MULTIPLY", count, cell) for count in counts]
    walls = g.node("GeometryNodeJoinGeometry")
    for first, second, rotation in ((0, 1, (0, 0, 0)), (0, 2, (1.5707964, 0, 0)), (2, 1, (0, -1.5707964, 0))):
        wall = g.node("GeometryNodeMeshGrid", {
            "Size X": lengths[first], "Size Y": lengths[second],
            "Vertices X": g.math("ADD", counts[first], 1.0), "Vertices Y": g.math("ADD", counts[second], 1.0)}).outputs["Mesh"]
        wall = g.node("GeometryNodeDeleteGeometry", {"Geometry": wall}, domain="FACE", mode="ONLY_FACE").outputs[0]
        middle = [g.math("MULTIPLY", lengths[axis], 0.5) if axis in (first, second) else 0.0 for axis in range(3)]
        if first == 0 and second == 2:  # the back wall is at the far end of y
            middle[1] = lengths[1]
        place = g.vector("ADD", low, g.node("ShaderNodeCombineXYZ", dict(enumerate(middle))).outputs[0])
        g.link(g.node("GeometryNodeTransform", {"Geometry": wall, "Translation": place, "Rotation": rotation}).outputs[0],
               walls.inputs[0])
    lattice = g.node("GeometryNodeGeometryToInstance", {0: walls.outputs[0]}).outputs[0]
    lattice = g.switch("GEOMETRY", g.both(cells, g.math("GREATER_THAN", cell, 0.0)), None, lattice)

    marks = g.node("GeometryNodeJoinGeometry")
    load_color, support_color = flat_material("Moris Load", LOAD_COLOR), flat_material("Moris Support", SUPPORT_COLOR)
    for item in (paint(forces, load_color), paint(pressures, load_color), paint(faces("moris_load"), load_color), paint(feet, support_color),
                 paint(faces("moris_support"), support_color), lattice):
        g.link(item, marks.inputs[0])
    result = g.node("GeometryNodeJoinGeometry")
    g.link(g.switch("GEOMETRY", show, None, marks.outputs[0]), result.inputs[0])
    g.link(geometry, result.inputs[0])
    g.output("Geometry", "geometry", result.outputs[0])


# --- results -----------------------------------------------------------------------------------------------------

# The color map viridis, as sRGB.
_VIRIDIS = "440154 472d7b 3b528b 2c728e 21918c 28ae80 5ec962 addc30 fde725".split()


def _linear(color: str) -> tuple[float, float, float, float]:
    channels = [int(color[i:i + 2], 16) / 255 for i in (0, 2, 4)]
    return (*(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in channels), 1.0)


def viridis(share: float) -> tuple[float, ...]:
    """The color of a value between 0 and 1, in linear light."""
    place = min(max(share, 0.0), 1.0) * (len(_VIRIDIS) - 1)
    first = min(int(place), len(_VIRIDIS) - 2)
    return tuple(a + (b - a) * (place - first) for a, b in zip(_linear(_VIRIDIS[first]), _linear(_VIRIDIS[first + 1])))


def _color_of(g: Group, share):
    ramp = g.node("ShaderNodeValToRGB", {0: share})
    stops = ramp.color_ramp.elements
    stops[1].position = 1.0
    while len(stops) < len(_VIRIDIS):
        stops.new(0.5)
    for index, color in enumerate(_VIRIDIS):
        stops[index].position = index / (len(_VIRIDIS) - 1)
        stops[index].color = _linear(color)
    return ramp.outputs[0]


def field_material() -> bpy.types.Material:
    """Shows the colors that the nodes wrote. Half of the light is the color itself, so that shadows do not change it much."""
    material = bpy.data.materials.get("Moris Field")
    if material is None:
        material = bpy.data.materials.new("Moris Field")
        material.use_fake_user = True
        tree, shader = material.node_tree, material.node_tree.nodes["Principled BSDF"]
        color, half = tree.nodes.new("ShaderNodeAttribute"), tree.nodes.new("ShaderNodeMix")
        color.attribute_name = "moris_color"
        half.data_type, half.blend_type = "RGBA", "MULTIPLY"
        half.inputs["Factor"].default_value = 1.0
        half.inputs[7].default_value = (0.5, 0.5, 0.5, 1.0)
        tree.links.new(color.outputs["Color"], half.inputs[6])
        for name in ("Base Color", "Emission Color"):
            tree.links.new(half.outputs[2], shader.inputs[name])
        shader.inputs["Emission Strength"].default_value = 1.0
        shader.inputs["Roughness"].default_value = 0.7
        color.location, half.location = (-500, 0), (-250, 0)
    return material


def legend_material(name: str, color=None) -> bpy.types.Material:
    """One color, or the colors that the nodes wrote, without light or shadows. Only the camera sees it, so it throws none either."""
    material = bpy.data.materials.get(name)
    if material is None:
        material = bpy.data.materials.new(name)
        material.use_fake_user = True
        tree = material.node_tree
        tree.nodes.clear()
        glow, clear, mix, path, out = (tree.nodes.new(f"ShaderNode{kind}") for kind in (
            "Emission", "BsdfTransparent", "MixShader", "LightPath", "OutputMaterial"))
        if color is None:
            colors = tree.nodes.new("ShaderNodeAttribute")
            colors.attribute_name = "moris_color"
            tree.links.new(colors.outputs["Color"], glow.inputs["Color"])
        else:
            glow.inputs["Color"].default_value = color
        for source, target in ((path.outputs["Is Camera Ray"], mix.inputs[0]), (clear.outputs[0], mix.inputs[1]),
                               (glow.outputs[0], mix.inputs[2]), (mix.outputs[0], out.inputs["Surface"])):
            tree.links.new(source, target)
    return material


# --- a result: one group for each block, from top to bottom ------------------------------------------------------
#
# A block tells those below it what it did with attributes, so that only the geometry has to be linked.


def _result_movement(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    warp = g.input("Exaggerate", "float", 0.0, description="The part moves by this many times its real movement")
    unit = g.input("Units per mm", "float", 1.0, description="Length of a mm in the scene. The add-on sets it")
    offset = g.scale(g.attribute("displacement", "FLOAT_VECTOR"), g.math("MULTIPLY", warp, unit))  # the attribute is in mm
    moved = g.node("GeometryNodeSetPosition", {"Geometry": geometry, "Offset": offset}).outputs[0]
    g.output("Geometry", "geometry", g.node("GeometryNodeStoreNamedAttribute", {
        "Geometry": moved, "Name": "moris_warp", "Value": warp}, data_type="FLOAT", domain="POINT").outputs[0])


def _result_colors(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    is_movement = g.menu("Show", {"Stress": 0.0, "Movement": 1.0}, "Stress", "FLOAT",
                         "Stress is the von Mises stress in MPa, Movement is in mm")
    low = g.input("Lowest", "float", 0.0, description="Value of the first color")
    high = g.input("Highest", "float", 0.0, description="Value of the last color. 0 takes the largest value")
    smooth = g.input("Smooth Colors", "bool", True, description="Blend the values of neighboring cells")

    length = g.vector("LENGTH", g.attribute("displacement", "FLOAT_VECTOR"))
    value = g.switch("FLOAT", is_movement, g.attribute("stress", "FLOAT"), length)
    largest = g.node("GeometryNodeAttributeStatistic", {"Geometry": geometry, "Attribute": value}, domain="FACE").outputs["Max"]
    # Stress is known per cell. The mean of the cells around a point is the smooth value there.
    averaged = g.node("GeometryNodeFieldOnDomain", {0: value}, data_type="FLOAT", domain="POINT").outputs[0]
    value = g.switch("FLOAT", smooth, value, averaged)
    top = g.switch("FLOAT", g.math("GREATER_THAN", high, 0.0), largest, high)
    share = g.math("DIVIDE", g.math("SUBTRACT", value, low), g.math("MAXIMUM", g.math("SUBTRACT", top, low), 1e-12))
    colored = g.node("GeometryNodeStoreNamedAttribute", {"Geometry": geometry, "Name": "moris_color", "Value": _color_of(g, share)},
                     data_type="FLOAT_COLOR", domain="CORNER").outputs[0]
    colored = g.node("GeometryNodeSetMaterial", {"Geometry": colored, "Material": field_material()}).outputs[0]
    # The legends read here what they have to say, the one of the 3D view and the one of a render.
    scale = g.node("ShaderNodeCombineXYZ", {0: low, 1: top, 2: g.attribute("moris_warp", "FLOAT")}).outputs[0]
    for name, kind, entry in (("moris_scale", "FLOAT_VECTOR", scale), ("moris_is_movement", "FLOAT", is_movement)):
        colored = g.node("GeometryNodeStoreNamedAttribute", {"Geometry": colored, "Name": name, "Value": entry},
                         data_type=kind, domain="POINT").outputs[0]
    g.output("Geometry", "geometry", colored)


def _result_totals(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    title = g.input("Title", "string", "", description="Text above the color bar. The add-on writes the values from Moris into it")
    g.output("Geometry", "geometry", geometry)
    g.output("Title", "string", title)


def _result_drawing(g: Group) -> None:
    geometry = g.input("Geometry", "geometry")
    title = g.input("Title", "string", "", description="Text above the color bar")
    edges = g.input("Cell Edges", "bool", True, description="Draw the edges of the cells faintly")
    outline = g.input("Outline", "bool", True, description="Draw the sharp edges of the part, such as the rims of holes")
    bar = g.input("Color Bar", "bool", True, description="Show the scale in the corner of the 3D view, and in that of a render")

    box = g.node("GeometryNodeBoundBox", {"Geometry": geometry})
    size = g.vector("DISTANCE", box.outputs["Max"], box.outputs["Min"])
    middle = g.scale(g.vector("ADD", box.outputs["Max"], box.outputs["Min"]), 0.5)
    wires = g.inner("Result Edges", {"Geometry": geometry, "Size": size})
    sharp = g.inner("Result Outline", {"Geometry": geometry, "Size": size})

    def told(name: str, kind: str):
        return g.node("GeometryNodeSampleIndex", {"Geometry": geometry, "Value": g.attribute(name, kind), "Index": 0},
                      data_type=kind, domain="POINT").outputs[0]

    low, top, warp = g.node("ShaderNodeSeparateXYZ", {0: told("moris_scale", "FLOAT_VECTOR")}).outputs
    scale = g.inner("Legend Scale", {"Lowest": low, "Highest": top})
    words = g.inner("Legend Words", {"Title": title, "Is Movement": told("moris_is_movement", "FLOAT"), "Exaggerate": warp,
                                     "Design": told("moris_design", "FLOAT_VECTOR")})
    legend = g.inner("Legend Card", {"Scale": scale, "Words": words})
    legend = g.inner("Legend Place", {"Geometry": legend, "Middle": middle, "Size": size})
    # The add-on draws the legend of the 3D view.
    in_view = g.node("GeometryNodeIsViewport").outputs[0]
    bar = g.both(bar, g.node("FunctionNodeBooleanMath", {0: in_view}, operation="NOT").outputs[0])
    whole = g.node("GeometryNodeJoinGeometry")
    for item in (g.switch("GEOMETRY", bar, None, legend), g.switch("GEOMETRY", edges, None, wires),
                 g.switch("GEOMETRY", outline, None, sharp), geometry):
        g.link(item, whole.inputs[0])
    g.output("Geometry", "geometry", whole.outputs[0])


def _wires(g: Group, chosen, thickness: float, material: bpy.types.Material) -> None:
    """Draw the chosen edges. ``thickness`` is a share of the size of the part."""
    geometry, size = g.input("Geometry", "geometry"), g.input("Size", "float", 1.0, description="Size of the part")
    wires = g.node("GeometryNodeMeshToCurve", {"Mesh": geometry, "Selection": chosen}).outputs[0]
    profile = g.node("GeometryNodeCurvePrimitiveCircle", {"Resolution": 3, "Radius": g.math("MULTIPLY", size, thickness)}).outputs[0]
    wires = g.node("GeometryNodeCurveToMesh", {"Curve": wires, "Profile Curve": profile}).outputs[0]
    g.output("Geometry", "geometry", g.node("GeometryNodeSetMaterial", {"Geometry": wires, "Material": material}).outputs[0])


def _result_edges(g: Group) -> None:
    _wires(g, True, 0.00035, flat_material("Moris Edge", (0.12, 0.12, 0.12, 1)))


def _result_outline(g: Group) -> None:
    angle = g.node("GeometryNodeInputMeshEdgeAngle").outputs["Unsigned Angle"]
    _wires(g, g.math("GREATER_THAN", angle, 0.7), 0.0014, flat_material("Moris Outline", (0.01, 0.01, 0.01, 1)))  # 40 degrees


def _legend_line(g: Group) -> None:
    text, size, place = g.input("Text", "string", ""), g.input("Size", "float", 0.1), g.input("Place", "vector")
    letters = g.node("GeometryNodeStringToCurves", {"String": text, "Size": size})
    g.pass_menu("Align", letters.inputs["Align Y"], "Middle")
    letters = g.node("GeometryNodeRealizeInstances", {0: letters.outputs[0]}).outputs[0]
    letters = g.node("GeometryNodeFillCurve", {0: letters}).outputs[0]
    letters = g.node("GeometryNodeTransform", {"Geometry": letters, "Translation": place}).outputs[0]
    material = legend_material("Moris Legend Text", (0.02, 0.02, 0.02, 1))
    g.output("Geometry", "geometry", g.node("GeometryNodeSetMaterial", {"Geometry": letters, "Material": material}).outputs[0])


def _lines(g: Group, lines, first=()):
    """Several lines of text as one geometry. Each line is a text, its size, its place and its alignment."""
    whole = g.node("GeometryNodeJoinGeometry")
    for item in first:
        g.link(item, whole.inputs[0])
    for text, size, place, align in lines:
        g.link(g.inner("Legend Line", {"Text": text, "Size": size, "Place": place, "Align": align}), whole.inputs[0])
    return whole.outputs[0]


def _legend_scale(g: Group) -> None:
    """The color bar is one unit high."""
    low, top = g.input("Lowest", "float", 0.0), g.input("Highest", "float", 1.0)
    strip = g.node("GeometryNodeMeshGrid", {"Size X": 0.09, "Size Y": 1.0, "Vertices X": 2, "Vertices Y": 65}).outputs[0]
    height = g.node("ShaderNodeSeparateXYZ", {0: g.node("GeometryNodeInputPosition").outputs[0]}).outputs[1]
    strip = g.node("GeometryNodeStoreNamedAttribute", {
        "Geometry": strip, "Name": "moris_color", "Value": _color_of(g, g.math("ADD", height, 0.5))},
        data_type="FLOAT_COLOR", domain="CORNER").outputs[0]
    strip = g.node("GeometryNodeSetMaterial", {"Geometry": strip, "Material": legend_material("Moris Legend")}).outputs[0]
    # Three digits are enough for a scale: no decimals from 100 on, and up to four for a small movement.
    digits = g.math("SUBTRACT", 2.0, g.math("FLOOR", g.math("LOGARITHM", g.math("MAXIMUM", top, 1e-3), 10.0)))
    digits = g.math("MAXIMUM", 0.0, g.math("MINIMUM", digits, 4.0))
    span, lines, ticks = g.math("SUBTRACT", top, low), [], 5
    for tick in range(ticks):
        part = tick / (ticks - 1)
        number = g.math("MULTIPLY_ADD", span, part, low)
        text = g.node("FunctionNodeValueToString", {"Value": number, "Decimals": digits}).outputs[0]
        lines.append((text, 0.11, (0.07, part - 0.5, 0.0), "Middle"))
    g.output("Geometry", "geometry", _lines(g, lines, [strip]))


def _legend_words(g: Group) -> None:
    title, is_movement = g.input("Title", "string", ""), g.input("Is Movement", "float", 0.0)
    warp = g.input("Exaggerate", "float", 0.0)
    quantity = g.switch("STRING", is_movement, "von Mises stress, MPa", "Movement, mm")
    # A movement that is drawn larger than it is has to say so.
    times = g.node("FunctionNodeValueToString", {"Value": warp, "Decimals": g.math("GREATER_THAN", g.math("FRACT", warp), 0.05)}).outputs[0]
    note = g.node("GeometryNodeStringJoin", {"Delimiter": ""})
    for part in (g.node("FunctionNodeInputString", string=" times as large").outputs[0], times,
                 g.node("FunctionNodeInputString", string="Movement drawn ").outputs[0]):
        g.link(part, note.inputs["Strings"])  # the last link is the first string
    note = g.switch("STRING", g.math("GREATER_THAN", warp, 0.0), "", note.outputs[0])
    # A design of an optimization has its number, its compliance and its share of the material on it.
    design = g.node("ShaderNodeSeparateXYZ", {0: g.input("Design", "vector")}).outputs
    words = g.node("GeometryNodeStringJoin", {"Delimiter": ""})
    for part in reversed(("Design ", (design[0], 0), ", compliance ", (design[1], 3), " J, ", (design[2], 0), "% of the material")):
        text = (g.node("FunctionNodeInputString", string=part) if isinstance(part, str) else
                g.node("FunctionNodeValueToString", {"Value": part[0], "Decimals": part[1]})).outputs[0]
        g.link(text, words.inputs["Strings"])
    design = g.switch("STRING", g.math("GREATER_THAN", design[0], 0.5), "", words.outputs[0])
    g.output("Geometry", "geometry", _lines(g, (
        (title, 0.09, (-0.045, 0.75, 0.0), "Bottom Baseline"), (quantity, 0.11, (-0.045, 0.59, 0.0), "Bottom Baseline"),
        (note, 0.09, (-0.045, -0.64, 0.0), "Middle"), (design, 0.09, (-0.045, -0.77, 0.0), "Middle"))))


def _legend_card(g: Group) -> None:
    """A white card behind the text keeps it readable on any background."""
    legend = g.node("GeometryNodeJoinGeometry")
    for name in ("Scale", "Words"):
        g.link(g.input(name, "geometry"), legend.inputs[0])
    card = g.node("GeometryNodeBoundBox", {"Geometry": legend.outputs[0]}).outputs
    span = g.node("ShaderNodeSeparateXYZ", {0: g.vector("SUBTRACT", card["Max"], card["Min"])}).outputs
    middle = g.scale(g.vector("ADD", card["Max"], card["Min"]), 0.5)
    sheet = g.node("GeometryNodeMeshGrid", {"Size X": g.math("ADD", span[0], 0.1), "Size Y": g.math("ADD", span[1], 0.1),
                                            "Vertices X": 2, "Vertices Y": 2}).outputs[0]
    sheet = g.node("GeometryNodeTransform", {"Geometry": sheet, "Translation": g.vector("ADD", middle, (0.0, 0.0, -0.005))}).outputs[0]
    sheet = g.node("GeometryNodeSetMaterial", {"Geometry": sheet, "Material": legend_material("Moris Legend Card", (0.9, 0.9, 0.9, 1))}).outputs[0]
    both = g.node("GeometryNodeJoinGeometry")
    g.link(sheet, both.inputs[0])
    g.link(legend.outputs[0], both.inputs[0])
    g.output("Geometry", "geometry", both.outputs[0])


def _legend_place(g: Group) -> None:
    """Put a flat piece of geometry into the lower left corner of what the active camera sees."""
    legend = g.input("Geometry", "geometry")
    middle, size = g.input("Middle", "vector", description="Middle of the part"), g.input("Size", "float", 1.0, description="Size of the part")
    active = g.node("GeometryNodeInputActiveCamera").outputs[0]
    placed = g.node("GeometryNodeObjectInfo", {"Object": active}, transform_space="RELATIVE").outputs["Transform"]
    lens = g.node("GeometryNodeCameraInfo", {"Camera": active}).outputs
    project = lens["Projection Matrix"]
    back = g.node("FunctionNodeInvertMatrix", {0: project}).outputs[0]

    def point(vector, matrix):
        return g.node("FunctionNodeProjectPoint", {"Vector": vector, "Transform": matrix}).outputs[0]

    # In front of the part, but not so close to the camera that the letters suffer from rounding.
    seen = g.node("FunctionNodeTransformPoint", {
        "Vector": middle, "Transform": g.node("FunctionNodeInvertMatrix", {0: placed}).outputs[0]}).outputs[0]
    free = g.math("SUBTRACT", g.math("MULTIPLY", g.node("ShaderNodeSeparateXYZ", {0: seen}).outputs[2], -1.0), size)
    depth = g.math("MAXIMUM", g.math("MULTIPLY", free, 0.5), g.math("MULTIPLY", lens["Clip Start"], 1.5))
    depth = g.node("ShaderNodeCombineXYZ", {2: g.math("MULTIPLY", depth, -1.0)}).outputs[0]
    flat = g.node("ShaderNodeSeparateXYZ", {0: point(depth, project)}).outputs[2]
    corner, other = (point(g.node("ShaderNodeCombineXYZ", {0: x, 1: x, 2: flat}).outputs[0], back) for x in (-1.0, 1.0))
    picture = g.node("ShaderNodeSeparateXYZ", {0: g.vector("SUBTRACT", other, corner)}).outputs
    box = g.node("GeometryNodeBoundBox", {"Geometry": legend}).outputs
    span = g.node("ShaderNodeSeparateXYZ", {0: g.vector("SUBTRACT", box["Max"], box["Min"])}).outputs
    scale = g.math("MINIMUM", g.math("DIVIDE", g.math("MULTIPLY", picture[1], 0.5), span[1]),
                   g.math("DIVIDE", g.math("MULTIPLY", picture[0], 0.45), span[0]))
    margin = g.math("MULTIPLY", g.math("MINIMUM", picture[0], picture[1]), 0.025)
    margin = g.node("ShaderNodeCombineXYZ", {0: margin, 1: margin}).outputs[0]
    place = g.vector("SUBTRACT", g.vector("ADD", corner, margin), g.scale(box["Min"], scale))
    legend = g.node("GeometryNodeTransform", {"Geometry": legend, "Translation": place, "Scale": g.node(
        "ShaderNodeCombineXYZ", {0: scale, 1: scale, 2: scale}).outputs[0]}).outputs[0]
    turned = g.node("GeometryNodeTransform", {"Geometry": legend})
    turned.inputs["Mode"].default_value = "Matrix"
    g.link(placed, turned.inputs["Transform"])
    g.output("Geometry", "geometry", turned.outputs[0])


def _designs(g: Group) -> None:
    """The designs are objects of a collection that is not in the scene, sorted by name."""
    g.input("Geometry", "geometry")
    collection = g.input("Designs", "collection", description="The designs of an optimization, one object each")
    chosen = g.input("Design", "int", 0, min_value=0, description="Number of the design to show. 0 shows the last one")
    play = g.input("Play", "bool", False, description="Show one design per frame of the timeline")
    every = g.node("GeometryNodeCollectionInfo", {"Collection": collection, "Separate Children": True, "Reset Children": True}).outputs[0]
    count = g.node("GeometryNodeAttributeDomainSize", {"Geometry": every}, component="INSTANCES").outputs["Instance Count"]
    frame = g.math("MAXIMUM", g.node("GeometryNodeInputSceneTime").outputs["Frame"], 1.0)
    number = g.switch("FLOAT", play, chosen, frame)
    last = g.math("LESS_THAN", number, 0.5)
    number = g.switch("FLOAT", last, g.math("MINIMUM", number, count), count)
    index = g.node("GeometryNodeInputIndex").outputs[0]
    picked = g.math("LESS_THAN", g.math("ABSOLUTE", g.math("SUBTRACT", index, g.math("SUBTRACT", number, 1.0))), 0.5)
    one = g.node("GeometryNodeSeparateGeometry", {"Geometry": every, "Selection": picked}, domain="INSTANCE").outputs[0]
    g.output("Geometry", "geometry", g.node("GeometryNodeRealizeInstances", {0: one}).outputs[0])


# Name, what it does (the tooltip in Blender), and the function that builds it.
GROUPS: dict[str, tuple[str, Callable[[Group], None]]] = {
    "Support": ("Holds faces of the part", _support),
    "Force": ("Pushes faces with a total force in N", _force),
    "Pressure": ("Presses on faces with a pressure in MPa", _pressure),
    "Material": ("Material of the part", _material),
    "Grid": ("Cells of the Moris grid", _grid),
    "Keep": ("Leaves the material behind faces, such as bolt holes, in an optimization", _keep),
    "Optimize": ("Looks for the stiffest shape with a part of the material", _optimize),
    "Pick Side": ("Faces on one side of the part", _pick_side),
    "Pick Hole": ("The wall of a round hole", _pick_hole),
    "Pick Box": ("Faces inside an empty that you can move", _pick_box),
    "Pick Marked": ("Faces marked by hand in edit mode", _pick_marked),
    "Pick Held or Loaded": ("All faces that the nodes before it hold or load", _pick_joints),
    "Preview": ("Draws supports, loads and cells. Put it last", _preview),
    "Designs": ("Shows one of the designs of an optimization", _designs),
}
# The same for the blocks of a result and what is inside them. They are not in the menu.
INNER: dict[str, tuple[str, Callable[[Group], None]]] = {
    "Result Movement": ("Moves the part as Moris calculated it", _result_movement),
    "Result Colors": ("Colors the part by stress or movement", _result_colors),
    "Result Totals": ("Hands the title with the values for the whole part to the legend", _result_totals),
    "Result Drawing": ("Draws the edges of the cells, the outline of the part, and the legend of a render", _result_drawing),
    "Result Edges": ("The edges of the cells as thin wires", _result_edges),
    "Result Outline": ("The sharp edges of the part as wires", _result_outline),
    "Legend Line": ("One line of text", _legend_line),
    "Legend Scale": ("The color bar with its numbers", _legend_scale),
    "Legend Words": ("The title, the quantity, how much the movement is exaggerated, and which design it is", _legend_words),
    "Legend Card": ("The legend on a white card", _legend_card),
    "Legend Place": ("Pins the legend to the corner of the picture", _legend_place),
}


def ensure(name: str) -> bpy.types.NodeTree:
    """The node group ``name``. It is built if the file does not have it, or has one of another version."""
    old = bpy.data.node_groups.get(PREFIX + name)
    if old is not None and old.get("moris_version") == VERSION:
        return old
    if old is not None:
        old.name += " (old)"
    description, build = (GROUPS | INNER)[name]
    group = Group(name, description)
    build(group)
    group.arrange()
    if old is not None:
        old.user_remap(group.tree)
        bpy.data.node_groups.remove(old)
    return group.tree


def ensure_all() -> None:
    for name in (*GROUPS, *INNER):
        ensure(name)
