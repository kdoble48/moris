"""Build Blender objects from a results package. Runs inside Blender and needs only numpy.

Everything goes into one collection per result:

    <name>
      <name> blocks      one collection per element block, one object per step
      <name> side sets   hidden until asked for
      <name> view        camera, legend, step label

Each step has its own objects, because Moris cuts the mesh again in every optimization
iteration. Keyframes on the visibility of the objects play the steps.
"""

import contextlib
import json
import math

import bpy
import numpy as np
from bpy_extras import anim_utils
from mathutils import Matrix, Vector

from . import colormap, package

STATE = "moris_results"  # custom property of the result's collection
SCALED, VALID, COLOR = "moris_scaled", "moris_valid", "moris_color"
SHAPE_KEY = "Displacement"
_VIEWS = {  # direction from the model to the camera, and the up axis
    "iso": ((1.0, -1.5, 0.9), (0, 0, 1)),
    "top": ((0, 0, 1), (0, 1, 0)),
    "front": ((0, -1, 0), (0, 0, 1)),
    "right": ((1, 0, 0), (0, 0, 1)),
}


# --- meshes -----------------------------------------------------------------------------------


def _attribute(mesh, name: str, kind: str, domain: str, values: np.ndarray, slot: str = "value") -> str:
    """Write an attribute and return its name, which differs if Blender reserves the wanted one."""
    old = mesh.attributes.get(name)
    if old is not None and name.startswith("moris_"):
        mesh.attributes.remove(old)
    elif old is not None:
        name += "_field"
    attribute = mesh.attributes.new(name, kind, domain)
    attribute.data.foreach_set(slot, np.ascontiguousarray(values).ravel())
    return attribute.name


def _create_object(name: str, item: dict, step: dict, fields: dict, arrays: dict, offsets: np.ndarray | None):
    key = item["key"]
    coords, loops, sizes, edges = (arrays[f"{key}/{part}"] for part in ("coords", "loops", "sizes", "edges"))
    mesh = bpy.data.meshes.new(name)
    mesh.vertices.add(len(coords))
    mesh.vertices.foreach_set("co", coords.astype(np.float32).ravel())
    if len(sizes):
        mesh.loops.add(len(loops))
        mesh.loops.foreach_set("vertex_index", loops.astype(np.int32))
        mesh.polygons.add(len(sizes))
        mesh.polygons.foreach_set("loop_start", (np.cumsum(sizes) - sizes).astype(np.int32))
    elif len(edges):
        mesh.edges.add(len(edges))
        mesh.edges.foreach_set("vertices", edges.astype(np.int32).ravel())
    mesh.update(calc_edges=bool(len(sizes)))
    if len(sizes):
        mesh.shade_flat()

    _attribute(mesh, "exodus_node_id", "INT", "POINT", arrays[f"{key}/node_ids"].astype(np.int32))
    cells = "FACE" if len(sizes) else "EDGE"
    attribute_names = {}
    for field_key, info in fields.items():
        node = info["location"] == "node"
        names = step["nodal" if node else "elemental"]
        if info["name"] in names:
            values = arrays[f"{key}/{info['location']}{names.index(info['name'])}"].astype(np.float32)
            attribute_names[field_key] = _attribute(mesh, field_key, "FLOAT", "POINT" if node else cells, values)
    mesh["moris_fields"] = json.dumps(attribute_names)

    obj = bpy.data.objects.new(name, mesh)
    if offsets is not None:
        obj.shape_key_add(name="Basis")
        shape = obj.shape_key_add(name=SHAPE_KEY)
        shape.data.foreach_set("co", (coords + offsets).astype(np.float32).ravel())
        shape.slider_max = 10.0
        shape.value = 1.0
    return obj


def _offsets(item: dict, step: dict, components: list[str] | None, arrays: dict) -> np.ndarray | None:
    """Displacement of each vertex. Nodes without a value stay where they are."""
    if not components or not all(name in step["nodal"] for name in components):
        return None
    columns = [arrays[f"{item['key']}/node{step['nodal'].index(name)}"] for name in components]
    offsets = np.zeros((len(columns[0]), 3))
    offsets[:, :len(columns)] = np.nan_to_num(np.column_stack(columns), nan=0.0, posinf=0.0, neginf=0.0)
    return offsets


# --- materials --------------------------------------------------------------------------------


def _material(name: str, shaded: bool, color=None):
    """An emission material, so that rendered colors match the legend.

    ``color`` is one color; without it the material shows the current field. ``shaded``
    darkens faces that point away from a fixed light, by at most 35 %, to show the form.
    """
    material = bpy.data.materials.new(name)
    if material.node_tree is None:  # Blender before 5.0
        material.use_nodes = True
    nodes, links = material.node_tree.nodes, material.node_tree.links
    nodes.clear()
    output, emission = nodes.new("ShaderNodeOutputMaterial"), nodes.new("ShaderNodeEmission")
    links.new(emission.outputs["Emission"], output.inputs["Surface"])
    if color is not None:
        emission.inputs["Color"].default_value = (*color, 1.0)
        material.diffuse_color = (*color, 1.0)
    else:
        scaled, valid = nodes.new("ShaderNodeAttribute"), nodes.new("ShaderNodeAttribute")
        scaled.attribute_name, valid.attribute_name = SCALED, VALID
        ramp, all_valid, mix = nodes.new("ShaderNodeValToRGB"), nodes.new("ShaderNodeMath"), nodes.new("ShaderNodeMix")
        ramp.name = "moris_ramp"
        # A face with any missing node is gray, rather than a blend with a made-up value.
        all_valid.operation = "GREATER_THAN"
        all_valid.inputs[1].default_value = 0.9999
        mix.data_type = "RGBA"
        links.new(scaled.outputs["Fac"], ramp.inputs["Fac"])
        links.new(valid.outputs["Fac"], all_valid.inputs[0])
        links.new(all_valid.outputs["Value"], mix.inputs["Factor"])
        color_a, color_b = [socket for socket in mix.inputs if socket.type == "RGBA"]
        color_a.default_value = (*colormap.linear(colormap.MISSING_COLOR), 1.0)
        links.new(ramp.outputs["Color"], color_b)
        links.new(next(s for s in mix.outputs if s.type == "RGBA"), emission.inputs["Color"])
    if shaded:
        geometry, dot, fit = nodes.new("ShaderNodeNewGeometry"), nodes.new("ShaderNodeVectorMath"), nodes.new("ShaderNodeMapRange")
        dot.operation = "DOT_PRODUCT"
        dot.inputs[1].default_value = Vector((0.35, -0.55, 0.76)).normalized()
        fit.inputs["From Min"].default_value, fit.inputs["From Max"].default_value = -0.2, 0.9
        fit.inputs["To Min"].default_value, fit.inputs["To Max"].default_value = 0.65, 1.0
        links.new(geometry.outputs["Normal"], dot.inputs[0])
        links.new(dot.outputs["Value"], fit.inputs["Value"])
        links.new(fit.outputs["Result"], emission.inputs["Strength"])
    return material


def _set_ramp(material, name: str) -> None:
    ramp = material.node_tree.nodes["moris_ramp"].color_ramp
    colors = colormap.stops(name)
    while len(ramp.elements) > 1:
        ramp.elements.remove(ramp.elements[-1])
    for i, color in enumerate(colors):
        element = ramp.elements[0] if i == 0 else ramp.elements.new(i / (len(colors) - 1))
        element.position = i / (len(colors) - 1)
        element.color = (*color, 1.0)


def _line_nodes(name: str, radius: float):
    """Geometry nodes that draw loose edges as tubes. Without them, side sets of 2D meshes do not render."""
    tree = bpy.data.node_groups.new(name, "GeometryNodeTree")
    tree.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    nodes, links = tree.nodes, tree.links
    start, end = nodes.new("NodeGroupInput"), nodes.new("NodeGroupOutput")
    kinds = ("MeshToCurve", "CurvePrimitiveCircle", "CurveToMesh", "SetMaterial")
    curve, circle, tube, paint = (nodes.new(f"GeometryNode{kind}") for kind in kinds)
    paint.name = "moris_paint"  # tubes lose the material of the mesh, so _paint sets it here too
    circle.inputs["Resolution"].default_value = 8
    circle.inputs["Radius"].default_value = radius
    links.new(start.outputs[0], curve.inputs["Mesh"])
    links.new(curve.outputs["Curve"], tube.inputs["Curve"])
    links.new(circle.outputs["Curve"], tube.inputs["Profile Curve"])
    links.new(tube.outputs["Mesh"], paint.inputs["Geometry"])
    links.new(paint.outputs["Geometry"], end.inputs[0])
    return tree


def _paint(obj, material) -> None:
    obj.data.materials.clear()
    obj.data.materials.append(material)
    if "Lines" in obj.modifiers:
        obj.modifiers["Lines"].node_group.nodes["moris_paint"].inputs["Material"].default_value = material


# --- animation --------------------------------------------------------------------------------


def _show_during(obj, first: int, start: int, end: int | None) -> None:
    """Keyframe an object to be visible from frame ``start`` until just before ``end``."""
    keys = [(first, start > first), (start, False)] + ([(end, True)] if end is not None else [])
    for path in ("hide_viewport", "hide_render"):
        for frame, hidden in keys:
            setattr(obj, path, hidden)
            obj.keyframe_insert(path, frame=frame)
    action = obj.animation_data.action
    for curve in anim_utils.action_get_channelbag_for_slot(action, obj.animation_data.action_slot).fcurves:
        for point in curve.keyframe_points:
            point.interpolation = "CONSTANT"


# --- view and legend --------------------------------------------------------------------------


def _text(collection, camera, name: str, body: str, place, size: float, material, align="LEFT", vertical="CENTER"):
    curve = bpy.data.curves.new(name, "FONT")
    curve.body, curve.size, curve.align_x, curve.align_y = body, size, align, vertical
    curve.materials.append(material)
    obj = bpy.data.objects.new(name, curve)
    obj.parent, obj.location = camera, place
    collection.objects.link(obj)
    return obj


def _add_camera(collection, name: str, points: np.ndarray, view: str, aspect: float):
    direction, up = (Vector(v) for v in _VIEWS[view])
    direction.normalize()
    right = up.cross(direction).normalized()
    up = direction.cross(right)
    axes = np.array([right, up, direction])
    local = points @ axes.T
    low, high = local.min(axis=0), local.max(axis=0)
    size = float(np.linalg.norm(high - low)) or 1.0
    # The model takes the left 74 % of the picture and the legend the rest.
    width = max((high[0] - low[0]) / 0.68, (high[1] - low[1]) * aspect / 0.80, size * 1e-3)
    middle = (low + high) / 2
    middle[0] += 0.13 * width
    middle[2] = high[2] + size

    data = bpy.data.cameras.new(name)
    data.type, data.sensor_fit, data.ortho_scale = "ORTHO", "HORIZONTAL", width
    data.clip_start, data.clip_end = size * 1e-3, size * 4
    camera = bpy.data.objects.new(name, data)
    camera.matrix_world = Matrix.Translation(Vector(middle @ axes)) @ Matrix(axes.T.tolist()).to_4x4()
    collection.objects.link(camera)
    camera["moris_legend_depth"] = -size * 0.01
    return camera


def _add_legend(collection, state: dict, camera) -> None:
    """A color bar with ticks for a field, or color swatches with names."""
    width, depth = camera.data.ortho_scale, camera["moris_legend_depth"]
    height = width / state["aspect"]
    ink = bpy.data.materials[state["ink"]]
    left, bar_width = 0.29 * width, 0.022 * width
    text = 0.019 * width
    objects = []
    if state["field"]:
        bottom, top, cells = -0.3 * height, 0.3 * height, 128
        y = np.linspace(bottom, top, cells + 1)
        coords = np.array([(x, v, depth) for v in y for x in (left, left + bar_width)])
        faces = [(2 * i, 2 * i + 1, 2 * i + 3, 2 * i + 2) for i in range(cells)]
        mesh = bpy.data.meshes.new("Legend bar")
        mesh.from_pydata(coords.tolist(), [], faces)
        low, high = state["range"]
        scaled = np.repeat(np.linspace(0, 1, cells + 1) if high > low else np.full(cells + 1, 0.5), 2)
        _attribute(mesh, SCALED, "FLOAT", "POINT", scaled)
        _attribute(mesh, VALID, "FLOAT", "POINT", np.ones(len(scaled)))
        rgba = colormap.colors(scaled, np.ones(len(scaled), bool), state["colormap"])
        _attribute(mesh, COLOR, "FLOAT_COLOR", "POINT", rgba, "color")
        mesh.materials.append(bpy.data.materials[state["legend_material"]])
        bar = bpy.data.objects.new("Legend bar", mesh)
        bar.parent = camera
        collection.objects.link(bar)
        objects.append(bar)
        ticks = np.linspace(low, high, 5).tolist() if high > low else [low]
        places = np.linspace(bottom, top, 5) if high > low else [0.0]
        for label, place in zip(colormap.tick_labels(ticks), places):
            objects.append(_text(collection, camera, "Legend tick", label, (left + 1.5 * bar_width, place, depth), text, ink))
        objects.append(_text(collection, camera, "Legend title", state["field"], (left, top + 1.6 * text, depth), text * 1.1, ink))
    else:
        for i, (label, material) in enumerate(state["swatches"]):
            y = 0.3 * height - 1.8 * text * i
            mesh = bpy.data.meshes.new("Legend swatch")
            half = text / 2
            mesh.from_pydata([(left, y - half, depth), (left + text, y - half, depth),
                              (left + text, y + half, depth), (left, y + half, depth)], [], [(0, 1, 2, 3)])
            mesh.materials.append(bpy.data.materials[material])
            swatch = bpy.data.objects.new("Legend swatch", mesh)
            swatch.parent = camera
            collection.objects.link(swatch)
            objects += [swatch, _text(collection, camera, "Legend name", label, (left + 1.6 * text, y, depth), text, ink)]
    for obj in objects:
        obj["moris_legend"] = True


# --- public functions -------------------------------------------------------------------------


def _new_collection(name: str, parent):
    collection = bpy.data.collections.new(name)
    parent.children.link(collection)
    return collection


def build(header: dict, arrays: dict, *, field: str | None = None, value_range: tuple[float, float] | None = None,
          colors: str = "viridis", displacement_scale: float = 1.0, show: str = "blocks", view: str | None = None,
          frames_per_step: int = 10, aspect: float = 1.6, new_scene: bool = False):
    """Create the objects of a result and return their top collection.

    ``displacement_scale`` is built into the shape key, so its value slider multiplies on top.
    ``show`` is ``blocks`` or ``side_sets``. ``new_scene`` leaves the current scene untouched.
    """
    if show not in ("blocks", "side_sets"):
        raise ValueError("show must be 'blocks' or 'side_sets'")
    objects = [(i, item) for i, step in enumerate(header["steps"]) for item in step["objects"]]
    if not any(item["kind"] == "block" for _, item in objects):
        raise ValueError(f"{header['source']} has no elements that can be shown")
    if show == "side_sets" and not any(item["kind"] == "side_set" for _, item in objects):
        raise ValueError(f"{header['source']} has no side sets")
    # Some 2D results are stored with three coordinates, of which the last is always 0.
    solid_model = any(np.ptp(arrays[f"{item['key']}/coords"][:, 2]) > 0 for _, item in objects)
    view = view or ("iso" if solid_model else "top")
    if view not in _VIEWS:
        raise ValueError(f"unknown view {view!r}; choose from {', '.join(_VIEWS)}")
    if new_scene:
        scene = bpy.data.scenes.new(f"Moris {header['name']}")
        if bpy.context.window is not None:
            bpy.context.window.scene = scene
    else:
        scene = bpy.context.scene

    root = _new_collection(header["name"], scene.collection)
    groups = {"block": _new_collection(f"{root.name} blocks", root), "side_set": _new_collection(f"{root.name} side sets", root)}
    view_group = _new_collection(f"{root.name} view", root)
    first = scene.frame_start
    several = len(header["steps"]) > 1
    starts = [first + i * frames_per_step for i in range(len(header["steps"]))]

    solid, named = {}, {}
    points = []
    for i, item in objects:
        step, kind, name = header["steps"][i], item["kind"], item["name"]
        if (kind, name) not in named:
            named[kind, name] = _new_collection(name, groups[kind])
            color = colormap.linear(colormap.SOLID_COLORS[len([k for k in solid if k[0] == kind]) % len(colormap.SOLID_COLORS)])
            solid[kind, name] = _material(f"{root.name} {name}", solid_model, color).name
        offsets = _offsets(item, step, header["displacement"], arrays)
        if offsets is not None:
            offsets = offsets * displacement_scale
        label = f"{name} step {i}" if several else name
        obj = _create_object(label, item, step, header["fields"], arrays, offsets)
        obj["moris_kind"], obj["moris_name"], obj["moris_step"] = kind, name, i
        named[kind, name].objects.link(obj)
        if several:
            _show_during(obj, first, starts[i], starts[i + 1] if i + 1 < len(starts) else None)
        if kind == "block":
            coords = arrays[f"{item['key']}/coords"] + (0.0 if offsets is None else offsets)
            points += [coords.min(axis=0), coords.max(axis=0)]
    low, high = np.min(points, axis=0), np.max(points, axis=0)
    corners = np.array([[(low, high)[(c >> axis) & 1][axis] for axis in range(3)] for c in range(8)])
    camera = _add_camera(view_group, f"{root.name} camera", corners, view, aspect)

    for obj in _result_objects(root):
        if not len(obj.data.polygons):
            tubes = _line_nodes(f"{obj.name} lines", camera.data.ortho_scale * 0.003)
            obj.modifiers.new("Lines", "NODES").node_group = tubes

    ink = _material(f"{root.name} text", False, colormap.linear("222222"))
    state = {
        "fields": header["fields"], "aspect": aspect, "ink": ink.name, "camera": camera.name, "view": view_group.name,
        "material": _material(f"{root.name} field", solid_model).name,
        "legend_material": _material(f"{root.name} legend", False).name,
        "solid": [[kind, name, material] for (kind, name), material in solid.items()],
        "groups": {kind: group.name for kind, group in groups.items()}, "show": show, "frames": starts,
    }
    root[STATE] = json.dumps(state)
    set_field(root, field or header["default_field"], value_range, colors)
    set_show(root, show)

    width = camera.data.ortho_scale
    place = (-0.48 * width, -0.47 * width / aspect, camera["moris_legend_depth"])
    exaggerated = f"displacement ×{displacement_scale:g}" if header["displacement"] and displacement_scale != 1.0 else ""
    for i, step in enumerate(header["steps"]):
        parts = [] if step["iteration"] is None else [f"iteration {step['iteration']}"]
        parts += [f"time {step['time']:g}"] if several or step["time"] else []
        parts += [exaggerated] if exaggerated else []
        text = _text(view_group, camera, "Step label", ", ".join(parts), place, 0.019 * width, ink, vertical="BOTTOM")
        if several:
            _show_during(text, first, starts[i], starts[i + 1] if i + 1 < len(starts) else None)
    if several:
        last = starts[-1] + frames_per_step - 1
        scene.frame_end = last if new_scene else max(scene.frame_end, last)
    if new_scene or scene.camera is None:
        scene.camera = camera
    scene.frame_set(first)
    return root


def _state(root) -> dict:
    if STATE not in root:
        raise ValueError(f"collection {root.name!r} was not made by moris_cad.results")
    return json.loads(root[STATE])


def _result_objects(root) -> list:
    return [obj for obj in root.all_objects if "moris_kind" in obj]


def set_field(root, field: str | None, value_range: tuple[float, float] | None = None, colors: str = "viridis") -> None:
    """Color the result by a field. ``None`` gives each block and side set one solid color."""
    state = _state(root)
    if field is not None:
        if field not in state["fields"]:
            raise ValueError(f"no field {field!r}; choose from {', '.join(state['fields']) or '(none)'}")
        value_range = value_range or state["fields"][field]["range"]
        if value_range is None:
            raise ValueError(f"field {field!r} has no finite values")
        low, high = (float(value) for value in value_range)
        if not (math.isfinite(low) and math.isfinite(high) and low <= high):
            raise ValueError(f"the range {low}, {high} is not valid")
        value_range = (low, high)
        for name in (state["material"], state["legend_material"]):
            _set_ramp(bpy.data.materials[name], colors)
    solid = {(kind, name): material for kind, name, material in state["solid"]}
    for obj in _result_objects(root):
        mesh = obj.data
        if field is None:
            _paint(obj, bpy.data.materials[solid[obj["moris_kind"], obj["moris_name"]]])
            continue
        _paint(obj, bpy.data.materials[state["material"]])
        source = json.loads(mesh["moris_fields"]).get(field)
        if source is None:  # the field does not exist at this step
            domain, values = "POINT", np.full(len(mesh.vertices), np.nan, dtype=np.float32)
        else:
            attribute = mesh.attributes[source]
            domain, values = attribute.domain, np.empty(len(attribute.data), dtype=np.float32)
            attribute.data.foreach_get("value", values)
        scaled, valid = colormap.normalize(values.astype(float), *value_range)
        _attribute(mesh, SCALED, "FLOAT", domain, scaled.astype(np.float32))
        _attribute(mesh, VALID, "FLOAT", domain, valid.astype(np.float32))
        # Color attributes live on points or face corners, never on whole faces.
        rgba = colormap.colors(scaled, valid, colors)
        if domain == "FACE":
            sizes = np.empty(len(mesh.polygons), dtype=np.int32)
            mesh.polygons.foreach_get("loop_total", sizes)
            _attribute(mesh, COLOR, "FLOAT_COLOR", "CORNER", np.repeat(rgba, sizes, axis=0).astype(np.float32), "color")
        elif domain == "POINT":
            _attribute(mesh, COLOR, "FLOAT_COLOR", "POINT", rgba.astype(np.float32), "color")
        if COLOR in mesh.color_attributes:
            mesh.color_attributes.active_color = mesh.color_attributes[COLOR]
    state.update(field=field, range=value_range, colormap=colors)
    _refresh_legend(root, state)


def set_show(root, show: str) -> None:
    """Show either the ``blocks`` or the ``side_sets``. They share faces, so not both."""
    state = _state(root)
    for kind, group in state["groups"].items():
        hidden = (kind == "side_set") != (show == "side_sets")
        bpy.data.collections[group].hide_viewport = bpy.data.collections[group].hide_render = hidden
    state["show"] = show
    _refresh_legend(root, state)


def _refresh_legend(root, state: dict) -> None:
    for obj in [obj for obj in root.all_objects if "moris_legend" in obj]:
        # Removing the data removes the object that uses it.
        (bpy.data.meshes if obj.type == "MESH" else bpy.data.curves).remove(obj.data)
    wanted = "side_set" if state["show"] == "side_sets" else "block"
    state["swatches"] = [[name, material] for kind, name, material in state["solid"] if kind == wanted]
    root[STATE] = json.dumps(state)
    _add_legend(bpy.data.collections[state["view"]], state, bpy.data.objects[state["camera"]])


@contextlib.contextmanager
def _restored(scene):
    """Put back every scene setting that rendering changes."""
    targets = [(scene.render, ("engine", "resolution_x", "resolution_y", "resolution_percentage", "filepath")),
               (scene.render.image_settings, ("file_format", "color_mode")),
               (scene.view_settings, ("view_transform", "look", "exposure", "gamma")), (scene, ("camera", "world"))]
    saved = [(owner, name, getattr(owner, name)) for owner, names in targets for name in names]
    frame = scene.frame_current
    try:
        yield
    finally:
        for owner, name, value in saved:
            setattr(owner, name, value)
        scene.frame_set(frame)


def render(root, file: str, *, step: int = 0, width: int = 1280, samples: int = 16) -> str:
    """Save a PNG of one step, using Cycles on the CPU so that no display is needed."""
    state = _state(root)
    scene = next(scene for scene in bpy.data.scenes if root.name in scene.collection.children)
    if not 0 <= step < len(state["frames"]):
        raise ValueError(f"no step {step}; the result has steps 0 to {len(state['frames']) - 1}")
    with _restored(scene):
        scene.render.engine = "CYCLES"
        scene.cycles.device, scene.cycles.samples, scene.cycles.use_denoising = "CPU", samples, False
        scene.render.resolution_x, scene.render.resolution_y = width, round(width / state["aspect"])
        scene.render.resolution_percentage = 100
        scene.render.image_settings.file_format, scene.render.image_settings.color_mode = "PNG", "RGB"
        # The default view transform changes colors, and they would no longer match the legend.
        scene.view_settings.view_transform, scene.view_settings.look = "Standard", "None"
        scene.view_settings.exposure, scene.view_settings.gamma = 0.0, 1.0
        world = bpy.data.worlds.new("Moris background")
        if world.node_tree is None:
            world.use_nodes = True
        background = next(node for node in world.node_tree.nodes if node.type == "BACKGROUND")
        background.inputs["Color"].default_value = (*colormap.linear("f7f7f7"), 1.0)
        scene.world, scene.camera = world, bpy.data.objects[state["camera"]]
        scene.frame_set(state["frames"][step])
        scene.render.filepath = str(file)
        bpy.ops.render.render(write_still=True, scene=scene.name)
    bpy.data.worlds.remove(world)
    return str(file)


def show_package(file: str, *, blend: str | None = None, images: dict[int, str] | None = None, **options) -> dict:
    """Load a package, build it, optionally save pictures and a .blend file, and return plain data."""
    header, arrays = package.load(file)
    root = build(header, arrays, **options)
    for step, image in (images or {}).items():
        render(root, image, step=step)
    if blend:
        bpy.ops.wm.save_as_mainfile(filepath=str(blend), copy=True)
    state = _state(root)
    return {
        "collection": root.name, "field": state["field"], "range": state["range"],
        "objects": len(_result_objects(root)), "steps": len(header["steps"]),
        "images": list((images or {}).values()), "blend": blend, "warnings": header["warnings"],
    }
