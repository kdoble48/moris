"""Runs inside Blender: model an L-shaped bracket with two holes cut by Boolean modifiers.

``args``: ``length``, ``width``, ``height``, ``thickness``, ``hole_radius``.
``result``: the triangulated ``vertices`` and ``faces`` after the cuts, and ``open_edges``.
"""

import bmesh
import bpy
from mathutils import Matrix, Vector


def link(name, bm):
    mesh = bpy.data.meshes.new(name)
    bm.to_mesh(mesh)
    bm.free()
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.scene.collection.objects.link(obj)
    return obj


def bracket_blank(length, width, height, thickness):
    t = thickness
    outline = [(0, 0), (length, 0), (length, t), (t, t), (t, height), (0, height)]
    bm = bmesh.new()
    face = bm.faces.new([bm.verts.new((x, 0, z)) for x, z in outline])
    extruded = bmesh.ops.extrude_face_region(bm, geom=[face])["geom"]
    corners = [v for v in extruded if isinstance(v, bmesh.types.BMVert)]
    bmesh.ops.translate(bm, vec=(0, width, 0), verts=corners)
    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    return link("bracket", bm)


def cut_hole(target, name, center, axis, radius, depth):
    bm = bmesh.new()
    turn = Vector((0, 0, 1)).rotation_difference(Vector(axis)).to_matrix().to_4x4()
    bmesh.ops.create_cone(
        bm, cap_ends=True, segments=48, radius1=radius, radius2=radius, depth=depth,
        matrix=Matrix.Translation(center) @ turn,
    )  # fmt: skip
    cutter = link(name, bm)
    cutter.display_type = "WIRE"
    cutter.hide_render = True
    modifier = target.modifiers.new(name, "BOOLEAN")
    modifier.operation = "DIFFERENCE"
    modifier.solver = "EXACT"
    modifier.object = cutter


length, width, height, t = (args[k] for k in ("length", "width", "height", "thickness"))  # noqa: F821
radius = args["hole_radius"]  # noqa: F821

bracket = bracket_blank(length, width, height, t)
cut_hole(bracket, "base_hole", ((length + t) / 2, width / 2, t / 2), (0, 0, 1), radius, 3 * t)
cut_hole(bracket, "wall_hole", (t / 2, width / 2, (height + t) / 2), (1, 0, 0), radius, 3 * t)

evaluated = bracket.evaluated_get(bpy.context.evaluated_depsgraph_get())
bm = bmesh.new()
bm.from_mesh(evaluated.to_mesh())
bmesh.ops.transform(bm, matrix=bracket.matrix_world, verts=bm.verts)
bmesh.ops.triangulate(bm, faces=bm.faces)
bm.verts.index_update()
result = {
    "vertices": [list(v.co) for v in bm.verts],
    "faces": [[v.index for v in f.verts] for f in bm.faces],
    "open_edges": sum(1 for e in bm.edges if len(e.link_faces) != 2),
}
bm.free()
