"""Blender steps: quad remesh of a rebuilt part, and a preview image. Needs ``bpy`` (GPL, optional)."""

from __future__ import annotations

from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector

from .exodus import ReconstructError
from .export import read_obj
from .inspect_part import deviation
from .simplify import to_manifold
from .surface import Surface, edge_report


def _object(name: str, vertices, faces) -> bpy.types.Object:
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(np.asarray(vertices).tolist(), [], [list(f) for f in np.asarray(faces).tolist()])
    mesh.update()
    item = bpy.data.objects.new(name, mesh)
    bpy.context.scene.collection.objects.link(item)
    bpy.ops.object.select_all(action="DESELECT")
    item.select_set(True)
    bpy.context.view_layer.objects.active = item
    return item


def quad_remesh(obj_file: str, output_file: str, target_faces: int = 2000, blend_file: str | None = None) -> dict:
    """Remesh a clean part with quads, write an OBJ with quads, and measure the difference.

    The quad file is for editing in Blender. The current Moris loader does not
    read quads, so keep using the triangle OBJ there. Check ``watertight`` in the
    result: Quadriflow does not promise a closed mesh, so several seeds are tried.
    """
    points, faces = read_obj(Path(obj_file))
    part = Surface(points, faces)
    if not len(faces) or edge_report(faces)["open_edges"]:
        raise ReconstructError(f"{obj_file} is not a closed triangle mesh")
    # Quadriflow needs evenly sized triangles, which the simplified part does not have.
    spacing = float(np.sqrt(part.areas().sum() / target_faces))
    even = to_manifold(part)[0].refine_to_length(spacing).to_mesh64()
    # Quadriflow works best near unit size, so scale the part there and back.
    middle, scale = points.mean(axis=0), float(np.ptp(points, axis=0).max())
    for attempt in range(6):
        bpy.ops.wm.read_factory_settings(use_empty=True)
        item = _object("quads", (np.asarray(even.vert_properties)[:, :3] - middle) / scale, even.tri_verts)
        state = bpy.ops.object.quadriflow_remesh(
            mode="FACES",
            target_faces=int(target_faces * (1 + 0.07 * attempt)),
            use_preserve_sharp=True,
            use_preserve_boundary=False,
            seed=attempt,
        )
        mesh = item.data
        if state != {"FINISHED"} or not len(mesh.polygons):
            raise ReconstructError("Blender could not remesh the part with quads")
        polygons = [list(p.vertices) for p in mesh.polygons]
        triangles = np.array([(p[0], b, c) for p in polygons for b, c in zip(p[1:], p[2:])])
        topology = edge_report(triangles)
        # Quadriflow sometimes leaves small holes; another seed usually does not.
        if not any(topology.values()):
            break
    vertices = np.empty(3 * len(mesh.vertices))
    mesh.vertices.foreach_get("co", vertices)
    vertices = vertices.reshape(-1, 3) * scale + middle
    for vertex, place in zip(mesh.vertices, vertices.tolist()):
        vertex.co = place
    mesh.update()
    with open(output_file, "w", encoding="ascii", newline="\n") as file:
        file.writelines(f"v {x:.9g} {y:.9g} {z:.9g}\n" for x, y, z in vertices.tolist())
        file.writelines("f " + " ".join(str(i + 1) for i in p) + "\n" for p in polygons)
    if blend_file:
        bpy.ops.wm.save_as_mainfile(filepath=str(Path(blend_file).resolve()))

    result = Surface(vertices, triangles)
    sizes = np.bincount([len(p) for p in polygons], minlength=5)
    return {
        "file": str(output_file),
        "quads": int(sizes[4]),
        "other_faces": int(len(polygons) - sizes[4]),
        "watertight": not any(topology.values()),
        "topology": topology,
        "attempts": attempt + 1,
        "volume_change": (result.volume() - part.volume()) / part.volume(),
        "max_deviation": deviation(part, result, 5000)["max"],
    }


def preview(obj_files: list[str], image_file: str, size: tuple[int, int] = (1600, 700), wire: bool = True) -> str:
    """Render parts side by side on the CPU, with their edges drawn."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    paint = []
    for name, colour in (("body", (0.35, 0.5, 0.7, 1)), ("wire", (0.02, 0.02, 0.03, 1))):
        material = bpy.data.materials.new(name)
        material.diffuse_color = colour
        material.use_nodes = True
        node = next(n for n in material.node_tree.nodes if n.type == "BSDF_PRINCIPLED")
        node.inputs["Base Color"].default_value = colour
        node.inputs["Roughness"].default_value = 0.7
        paint.append(material)
    shift, placed = 0.0, []
    for obj_file in obj_files:
        rows = [line.split() for line in Path(obj_file).read_text().splitlines()]
        points = np.array([[float(x) for x in r[1:4]] for r in rows if r[:1] == ["v"]])
        faces = [[int(i) - 1 for i in r[1:]] for r in rows if r[:1] == ["f"]]
        points = (points - points.min(axis=0)) / np.ptp(points, axis=0).max()
        points[:, 0] += shift
        shift = points[:, 0].max() + 0.25
        placed.append(points)
        mesh = bpy.data.meshes.new("part")
        mesh.from_pydata(points.tolist(), [], faces)
        mesh.update()
        for material in paint:
            mesh.materials.append(material)
        scene.collection.objects.link(bpy.data.objects.new("part", mesh))
        if wire:
            lines = bpy.data.objects.new("lines", mesh)
            scene.collection.objects.link(lines)
            modifier = lines.modifiers.new("wire", "WIREFRAME")
            modifier.thickness, modifier.material_offset = 0.004, 1
            modifier.use_even_offset = False  # or slivers grow spikes
    camera = bpy.data.objects.new("camera", bpy.data.cameras.new("camera"))
    toward = Vector((0.35, -1.0, 0.75)).normalized()
    turn = toward.to_track_quat("Z", "Y")
    # Frame the parts as the camera sees them.
    seen = np.concatenate(placed) @ np.array(turn.to_matrix())
    low, high = seen.min(axis=0), seen.max(axis=0)
    camera.data.type = "ORTHO"
    camera.data.ortho_scale = 1.08 * max(high[0] - low[0], (high[1] - low[1]) * size[0] / size[1])
    camera.location = turn @ Vector([*(0.5 * (low + high))[:2].tolist(), float(high[2]) + 5])
    camera.rotation_euler = turn.to_euler()
    sun = bpy.data.objects.new("sun", bpy.data.lights.new("sun", "SUN"))
    sun.data.energy, sun.rotation_euler = 3.0, (0.7, 0.35, 0.2)
    world = bpy.data.worlds.new("world")
    world.use_nodes = True
    next(n for n in world.node_tree.nodes if n.type == "BACKGROUND").inputs["Color"].default_value = (0.8, 0.8, 0.8, 1)
    scene.world = world
    for item in (camera, sun):
        scene.collection.objects.link(item)
    scene.camera = camera
    scene.render.engine = "CYCLES"
    scene.cycles.device, scene.cycles.samples = "CPU", 16
    scene.cycles.use_denoising = False
    scene.view_settings.view_transform = "Standard"
    scene.render.resolution_x, scene.render.resolution_y = size
    scene.render.filepath = str(Path(image_file).resolve())
    bpy.ops.render.render(write_still=True)
    return str(image_file)
