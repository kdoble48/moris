"""Show a grid in Blender: the box, the cells that the surface cuts, and the part."""

from __future__ import annotations

from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector

from .design import Design
from .grid import Grid, Refined
from .solids import Mesh, Plane, ellipsoid

COLLECTION = "MORIS_GRID"
MAX_FACES = 2_000_000
_COLORS = [(0.95, 0.45, 0.10), (0.10, 0.55, 0.85), (0.20, 0.70, 0.35), (0.65, 0.35, 0.80)]


def _collection():
    """An empty preview collection; a preview from before is removed, nothing else is touched."""
    old = bpy.data.collections.get(COLLECTION)
    if old:
        for item in list(old.objects):
            data = item.data
            bpy.data.objects.remove(item, do_unlink=True)
            if data.users == 0:
                bpy.data.meshes.remove(data)
        bpy.data.collections.remove(old)
    new = bpy.data.collections.new(COLLECTION)
    bpy.context.scene.collection.children.link(new)
    return new


def _material(name, color, alpha=1.0):
    material = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    material.diffuse_color = (*color, alpha)
    if not material.use_nodes:
        material.use_nodes = True
    shader = next(n for n in material.node_tree.nodes if n.type == "BSDF_PRINCIPLED")
    shader.inputs["Base Color"].default_value = (*color, 1.0)
    shader.inputs["Alpha"].default_value = alpha
    return material


def _add(collection, name, vertices, edges=(), faces=(), material=None):
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(np.asarray(vertices).tolist(), np.asarray(edges).tolist(), np.asarray(faces).tolist())
    if material:
        mesh.materials.append(material)
    item = bpy.data.objects.new(name, mesh)
    collection.objects.link(item)
    return item


def _cell_faces(mask, nodes):
    """Outer faces of a set of cells, as quads."""
    shape = np.array(mask.shape) + 1
    padded = np.pad(mask, 1)
    quads = []
    for axis in range(3):
        u, v = (axis + 1) % 3, (axis + 2) % 3
        for side in (0, 1):
            beside = np.roll(padded, 1 if side == 0 else -1, axis=axis)[1:-1, 1:-1, 1:-1]
            cells = np.argwhere(mask & ~beside)
            corners = []
            for du, dv in ((0, 0), (1, 0), (1, 1), (0, 1)):
                corner = cells.copy()
                corner[:, axis] += side
                corner[:, u] += du
                corner[:, v] += dv
                corners.append(np.ravel_multi_index(corner.T, shape))
            quad = np.stack(corners, axis=1)
            quads.append(quad if side else quad[:, ::-1])
    used, index = np.unique(np.concatenate(quads), return_inverse=True)
    i, j, k = np.unravel_index(used, shape)
    return np.stack([nodes[0][i], nodes[1][j], nodes[2][k]], axis=1), index.reshape(-1, 4)


def _wall_lines(grid: Grid):
    """Base grid lines on the three low sides of the box, plus the box itself."""
    vertices, edges = [], []

    def line(a, b):
        edges.append((len(vertices), len(vertices) + 1))
        vertices.extend((a, b))

    low = np.array(grid.origin)
    high = low + grid.size
    for axis in range(3):
        u, v = (axis + 1) % 3, (axis + 2) % 3
        for along, across in ((u, v), (v, u)):
            for step in range(grid.elements[across] + 1):
                a = low.copy()
                a[across] += step * grid.base_cell[across]
                b = a.copy()
                b[along] = high[along]
                line(a, b)
        for a_u in (low[u], high[u]):
            for a_v in (low[v], high[v]):
                a, b = low.copy(), low.copy()
                a[u] = b[u] = a_u
                a[v] = b[v] = a_v
                b[axis] = high[axis]
                line(a, b)
    return vertices, edges


def add_preview(design: Design, grid: Grid, refining=()) -> dict:
    """Add the preview to the open scene and return what it shows."""
    refined = Refined(grid, design.solids, refining)
    collection = _collection()
    vertices, edges = _wall_lines(grid)
    _add(collection, "grid lines", vertices, edges)
    shown = {}
    for level in refined.leaves:
        mask = refined.cut_any(level)
        shown[str(level)] = int(np.count_nonzero(mask))
        if not mask.any():
            continue
        linear = Grid(grid.origin, grid.size, grid.elements)
        points, faces = _cell_faces(mask, linear.nodes(level))
        if len(faces) > MAX_FACES:
            raise ValueError(f"{len(faces):,} faces are too many to preview; use a coarser grid")
        color = _COLORS[level % len(_COLORS)]
        material = _material(f"moris cut level {level}", color, 0.35)
        item = _add(collection, f"cut cells level {level}", points, faces=faces, material=material)
        item.show_wire = True
    for name, solid in design.solids.items():
        if isinstance(solid, Plane):
            continue
        mesh = solid if isinstance(solid, Mesh) else ellipsoid(solid.center, [2 * solid.radius] * 3)
        grey = _material("moris solid", (0.75, 0.75, 0.78))
        _add(collection, f"solid {name}", mesh.vertices, faces=mesh.faces, material=grey)
    return {"collection": COLLECTION, "cut_cells_by_level": shown}


def save_preview(design: Design, grid: Grid, blend, image=None, refining=()) -> dict:
    """Start an empty Blender file, add the preview, and save it, with a picture if asked."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    result = add_preview(design, grid, refining)
    if image:
        _render(grid, Path(image).resolve())
        result["image"] = str(image)
    bpy.ops.wm.save_as_mainfile(filepath=str(Path(blend).resolve()), check_existing=False)
    return result | {"blend": str(blend)}


def _render(grid, path):
    scene = bpy.context.scene
    collection = bpy.data.collections[COLLECTION]
    size = np.array(grid.size)
    middle, reach = np.array(grid.origin) + 0.5 * size, float(np.linalg.norm(size))
    # lines have no thickness for a renderer, so tubes stand in for them while rendering
    tube = 0.05 * float(grid.cell().min())
    dark = _material("moris grid line", (0.03, 0.03, 0.03))
    helpers = []
    for item in list(collection.objects):
        if item.name.startswith("solid "):
            continue
        copy = item.copy()
        copy.data = item.data.copy()
        copy.data.materials.clear()
        copy.data.materials.append(dark)
        collection.objects.link(copy)
        if item.name.startswith("grid lines"):
            bpy.context.view_layer.objects.active = copy
            copy.select_set(True)
            bpy.ops.object.convert(target="CURVE")
            copy.data.bevel_depth = 0.4 * tube
            copy.select_set(False)
        else:
            wire = copy.modifiers.new("wire", "WIREFRAME")
            wire.thickness = tube
        helpers.append(copy)

    camera = bpy.data.objects.new("preview camera", bpy.data.cameras.new("preview camera"))
    camera.data.type = "ORTHO"
    camera.data.ortho_scale = 1.35 * reach
    camera.data.clip_end = 10.0 * reach
    camera.data.clip_start = 1e-3 * reach
    direction = Vector((1.0, 1.3, 0.9)).normalized()
    camera.location = Vector(middle) + direction * 3.0 * reach
    camera.rotation_euler = direction.to_track_quat("Z", "Y").to_euler()
    scene.collection.objects.link(camera)
    scene.camera = camera
    world = scene.world or bpy.data.worlds.new("preview")
    scene.world = world
    if not world.use_nodes:
        world.use_nodes = True
    background = next(n for n in world.node_tree.nodes if n.type == "BACKGROUND")
    background.inputs["Color"].default_value = (1.0, 1.0, 1.0, 1.0)
    scene.render.engine = "CYCLES"
    scene.cycles.samples = 32
    scene.cycles.use_denoising = False
    scene.view_settings.view_transform = "Standard"
    scene.render.resolution_x, scene.render.resolution_y = 1400, 1000
    scene.render.filepath = str(path)
    scene.render.image_settings.file_format = "PNG"
    bpy.ops.render.render(write_still=True)
    for item in helpers:
        bpy.data.objects.remove(item, do_unlink=True)
