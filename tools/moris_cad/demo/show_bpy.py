"""Runs inside Blender: show a Moris mesh next to the CAD model.

``args``: ``vertices`` and ``faces`` of the mesh, ``offset`` to place it beside the model, and
optional ``image`` and ``blend`` paths. An image also needs ``target`` and ``size``, the middle
and extent of what the camera should see.
"""

import bpy
from mathutils import Vector


def material(name, color):
    made = bpy.data.materials.new(name)
    made.diffuse_color = color
    made.use_nodes = True
    shader = next(n for n in made.node_tree.nodes if n.type == "BSDF_PRINCIPLED")
    shader.inputs["Base Color"].default_value = color
    shader.inputs["Roughness"].default_value = 0.6
    return made


def render(path, target, size):
    scene = bpy.context.scene
    target = Vector(target)
    camera = bpy.data.objects.new("demo_camera", bpy.data.cameras.new("demo_camera"))
    camera.data.type = "ORTHO"
    camera.data.ortho_scale = size
    camera.data.clip_end = 20 * size
    direction = Vector((1.0, -1.6, 1.1)).normalized()
    camera.location = target + direction * 5 * size
    camera.rotation_euler = direction.to_track_quat("Z", "Y").to_euler()
    sun = bpy.data.objects.new("demo_sun", bpy.data.lights.new("demo_sun", "SUN"))
    sun.data.energy = 1.8
    sun.rotation_euler = (0.6, 0.45, 0.2)
    for obj in (camera, sun):
        scene.collection.objects.link(obj)
    world = scene.world or bpy.data.worlds.new("demo_world")
    scene.world = world
    world.use_nodes = True
    background = next(n for n in world.node_tree.nodes if n.type == "BACKGROUND")
    background.inputs["Color"].default_value = (0.8, 0.85, 0.9, 1)
    background.inputs["Strength"].default_value = 0.5
    scene.camera = camera
    scene.render.engine = "CYCLES"  # the only engine that renders without a graphics card
    scene.cycles.samples = 24
    scene.view_settings.view_transform = "Standard"
    scene.render.resolution_x, scene.render.resolution_y = 1400, 800
    scene.render.filepath = path
    bpy.ops.render.render(write_still=True)


collection = bpy.data.collections.new("Moris result")
bpy.context.scene.collection.children.link(collection)
mesh = bpy.data.meshes.new("moris_mesh")
mesh.from_pydata(args["vertices"], [], args["faces"])  # noqa: F821
mesh.update()
edges = mesh.copy()
extent = max(max(v) for v in zip(*args["vertices"])) or 1.0  # noqa: F821

surface = bpy.data.objects.new("moris_mesh", mesh)
mesh.materials.append(material("moris_surface", (0.12, 0.42, 0.75, 1)))
wire = bpy.data.objects.new("moris_mesh_edges", edges)
edges.materials.append(material("moris_edges", (0.02, 0.03, 0.05, 1)))
modifier = wire.modifiers.new("edges", "WIREFRAME")
modifier.thickness = 0.004 * extent
modifier.offset = 0
modifier.use_even_offset = False  # avoids long spikes at the thin slivers of a cut mesh
for obj in (surface, wire):
    obj.location = args["offset"]  # noqa: F821
    collection.objects.link(obj)

model = bpy.data.objects.get("bracket")
if model and not model.data.materials:
    model.data.materials.append(material("cad_model", (0.55, 0.57, 0.6, 1)))

if args.get("image"):  # noqa: F821
    render(args["image"], args["target"], args["size"])  # noqa: F821
if args.get("blend"):  # noqa: F821
    bpy.ops.wm.save_as_mainfile(filepath=args["blend"])  # noqa: F821
result = {"object": surface.name, "faces": len(mesh.polygons)}
