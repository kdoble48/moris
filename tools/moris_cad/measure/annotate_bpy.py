"""Draw dimension lines and notes in Blender.

This file needs only Blender and the standard library, so a Blender MCP server can run its text
as it is. tools.annotation_script writes such a script.
"""

import bpy
from mathutils import Vector

COLLECTION = "MORIS_DIMENSIONS"


def _material(name, color):
    material = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    material.diffuse_color = color  # for the solid view
    if material.node_tree is None:  # Blender 5 always has nodes and deprecates the switch
        material.use_nodes = True
    nodes = material.node_tree.nodes
    nodes.clear()
    # light emission keeps the lines readable in any lighting
    emission = nodes.new("ShaderNodeEmission")
    emission.inputs["Color"].default_value = color
    output = nodes.new("ShaderNodeOutputMaterial")
    material.node_tree.links.new(emission.outputs["Emission"], output.inputs["Surface"])
    return material


def _clear():
    collection = bpy.data.collections.get(COLLECTION)
    if collection is None:
        collection = bpy.data.collections.new(COLLECTION)
        bpy.context.scene.collection.children.link(collection)
    for item in list(collection.objects):
        data = item.data
        bpy.data.objects.remove(item)
        if data is not None and data.users == 0:
            (bpy.data.meshes if isinstance(data, bpy.types.Mesh) else bpy.data.curves).remove(data)
    return collection


def _scene_box():
    """Size and center of everything that is not a drawn dimension."""
    corners = [
        item.matrix_world @ Vector(corner)
        for item in bpy.context.scene.objects
        if item.type == "MESH" and COLLECTION not in [c.name for c in item.users_collection]
        for corner in item.bound_box
    ]
    if not corners:
        return 0.0, Vector((0, 0, 0))
    low = Vector([min(c[k] for c in corners) for k in range(3)])
    high = Vector([max(c[k] for c in corners) for k in range(3)])
    return max(high - low), (low + high) / 2


def _beside(start, direction, center, size):
    """Offset that moves a label off its line, away from the middle of the scene."""
    away = start - center
    away -= away.dot(direction) * direction
    if away.length < 0.1 * size:
        away = direction.orthogonal()
    return away.normalized() * 1.2 * size


def _line(collection, name, start, end, width, material):
    curve = bpy.data.curves.new(name, "CURVE")
    curve.dimensions = "3D"
    curve.bevel_depth = width
    spline = curve.splines.new("POLY")
    spline.points.add(1)
    spline.points[0].co = (*start, 1.0)
    spline.points[1].co = (*end, 1.0)
    curve.materials.append(material)
    item = bpy.data.objects.new(name, curve)
    collection.objects.link(item)
    return item


def _cone(collection, name, tip, direction, size, material):
    mesh = bpy.data.meshes.new(name)
    side = direction.orthogonal().normalized()
    other = direction.cross(side)
    base = tip - size * direction
    ring = [base + 0.3 * size * (side * x + other * y) for x, y in ((1, 0), (0, 1), (-1, 0), (0, -1))]
    mesh.from_pydata([tip, *ring], [], [(0, 1, 2), (0, 2, 3), (0, 3, 4), (0, 4, 1), (4, 3, 2, 1)])
    mesh.materials.append(material)
    collection.objects.link(bpy.data.objects.new(name, mesh))


def _text(collection, name, at, label, size, material):
    curve = bpy.data.curves.new(name, "FONT")
    curve.body = label
    curve.size = size
    curve.align_x = "CENTER"
    curve.materials.append(material)
    item = bpy.data.objects.new(name, curve)
    item.location = at
    collection.objects.link(item)
    camera = bpy.context.scene.camera
    if camera is not None:
        facing = item.constraints.new("COPY_ROTATION")
        facing.target = camera
    return item


def draw(annotations, scale=1.0, text_size=None):
    """Replace the drawn dimensions by new ones and return what was drawn.

    `scale` converts design units to Blender units. `text_size` is in Blender units and by default
    follows the size of the scene.
    """
    collection = _clear()
    points = [Vector(a[key]) * scale for a in annotations for key in ("from", "to", "at") if key in a]
    scene_size, center = _scene_box()
    size = text_size or 0.05 * (scene_size or max((p.length for p in points), default=1.0) or 1.0)
    line = _material("MORIS_dimension", (0.02, 0.12, 0.8, 1.0))
    mark = _material("MORIS_note", (0.85, 0.05, 0.02, 1.0))

    for number, annotation in enumerate(annotations):
        name = f"dim_{number:03d}"
        if annotation["type"] == "dimension":
            start, end = Vector(annotation["from"]) * scale, Vector(annotation["to"]) * scale
            span = (end - start).length
            middle = (start + end) / 2
            if span > 0.0:
                direction = (end - start) / span
                _line(collection, name, start, end, 0.03 * size, line)
                if span >= 2.0 * size:
                    _cone(collection, f"{name}_a", start, -direction, 0.5 * size, line)
                    _cone(collection, f"{name}_b", end, direction, 0.5 * size, line)
                    middle += _beside(start, direction, center, size)
                else:
                    # too short for arrows inside, so they point at the ends from outside
                    _line(collection, f"{name}_c", start - direction * size, start, 0.03 * size, line)
                    _line(collection, f"{name}_d", end, end + direction * size, 0.03 * size, line)
                    _cone(collection, f"{name}_a", start, direction, 0.5 * size, line)
                    _cone(collection, f"{name}_b", end, -direction, 0.5 * size, line)
                    # the label goes to the end that is farther from the middle of the scene
                    at_end = (end - center).length > (start - center).length
                    outer, way = (end, direction) if at_end else (start, -direction)
                    middle = outer + way * 2.5 * size
            _text(collection, f"{name}_text", middle, annotation["label"], size, line)
        elif annotation["type"] == "note":
            at = Vector(annotation["at"]) * scale
            _line(collection, name, at, at + Vector((0, 0, 2 * size)), 0.03 * size, mark)
            _cone(collection, f"{name}_a", at, Vector((0, 0, -1)), 0.5 * size, mark)
            _text(collection, f"{name}_text", at + Vector((0, 0, 2.2 * size)), annotation["label"], size, mark)
        else:
            raise ValueError(f"unknown annotation type {annotation['type']!r}")
    for item in collection.objects:
        item.show_in_front = True  # in the viewport, dimensions inside the part stay visible
    return {"collection": COLLECTION, "drawn": len(annotations), "objects": len(collection.objects)}
