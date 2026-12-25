"""Show a design in Blender as objects with live modifiers, and read edits back.

Every dimension becomes a custom property of the empty `MORIS_DIMENSIONS`. The
features become Boolean, Array and Mirror modifiers, plus small geometry node
groups where Blender has no such modifier. `sync` updates existing objects in
place, so materials and modifiers that the user added stay.

Imports `bpy`; run it inside Blender or with the `bpy` module.
"""

import json
import math

import bpy
import numpy as np
from mathutils import Matrix

from . import solids as so
from .expressions import LENGTH_UNITS
from .model import Model
from .plan import make_plan

HOLDER = "MORIS_DIMENSIONS"
COLLECTION = "MORIS"
HELPERS = "MORIS_helpers"
PREFIX = "moris: "


# -- small helpers ---------------------------------------------------------------------

def _collection(name):
    found = bpy.data.collections.get(name) or bpy.data.collections.new(name)
    if name not in bpy.context.scene.collection.children:
        bpy.context.scene.collection.children.link(found)
    return found


def _object(key, collection, data_type):
    """Our object for `key`. Found by its tag, so renaming it in Blender is safe."""
    for item in bpy.data.objects:
        if item.get("moris_key") == key and item.type == data_type:
            break
    else:
        data = bpy.data.meshes.new(key) if data_type == "MESH" else None
        item = bpy.data.objects.new(key, data)
        item["moris_key"] = key
    if item.name not in collection.objects:
        for other in list(item.users_collection):
            other.objects.unlink(item)
        collection.objects.link(item)
    return item


def _modifier(item, name, type):
    found = item.modifiers.get(name)
    if found and found.type != type:
        item.modifiers.remove(found)
        found = None
    return found or item.modifiers.new(name, type)


def _scaled(matrix, factor):
    """The matrix in Blender units: only the translation changes."""
    result = np.array(matrix, float)
    result[:3, 3] *= factor
    return result


def _node_group(name, build):
    """A geometry node group that is made once and shared by every modifier that needs it."""
    group = bpy.data.node_groups.get(name)
    if group is None:
        group = bpy.data.node_groups.new(name, "GeometryNodeTree")
        group.is_modifier = True
        group.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
        group.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
        build(group, group.nodes.new("NodeGroupInput"), group.nodes.new("NodeGroupOutput"))
    return group


def _merge_group():
    """Joins overlapping copies into one closed surface."""
    def build(group, start, end):
        node = group.nodes.new("GeometryNodeMeshBoolean")
        node.operation = "UNION"
        node.solver = "EXACT"
        node.inputs["Self Intersection"].default_value = True
        group.links.new(start.outputs[0], node.inputs["Mesh 2"])
        group.links.new(node.outputs["Mesh"], end.inputs[0])
    return _node_group("moris_merge_copies", build)


# -- features as modifiers --------------------------------------------------------------------

def _apply_step(item, name, step, frame, scale, owner, objects, helpers):
    """Create or update the modifiers of one feature. Returns their names in order."""
    label = PREFIX + name
    inverse = np.linalg.inv(frame)

    if step.type == "boolean":
        names = []
        for tool in step.tools:
            names.append(f"{label} {tool}" if len(step.tools) > 1 else label)
            modifier = _modifier(item, names[-1], "BOOLEAN")
            modifier.operation = {"difference": "DIFFERENCE", "union": "UNION",
                                  "intersection": "INTERSECT"}[step.op]
            modifier.solver = "EXACT"
            modifier.object = objects[owner[tool].key]
        return names

    if step.type == "pattern":
        modifier = _modifier(item, label, "ARRAY")
        modifier.fit_type = "FIXED_COUNT"
        modifier.count = step.count
        modifier.use_relative_offset = False
        modifier.use_merge_vertices = False
        straight = np.allclose(step.matrix[:3, :3], np.eye(3), atol=1e-12)
        modifier.use_constant_offset = straight
        modifier.use_object_offset = not straight
        if straight:
            modifier.constant_offset_displace = frame[:3, :3].T @ step.matrix[:3, 3] * scale
        else:
            helper = _object(f"{item['moris_key']}/{name}", helpers, "EMPTY")
            helper.matrix_world = Matrix(_scaled(step.matrix @ frame, scale))
            modifier.offset_object = helper
    elif step.type == "mirror" and step.keep:
        modifier = _modifier(item, label, "MIRROR")
        normal = np.linalg.eigh(step.matrix[:3, :3])[1][:, 0]       # eigenvalue -1 comes first
        plane = np.eye(4)
        plane[:3, :3] = np.roll(so.frame(normal), 1, axis=1)        # normal becomes local x
        plane[:3, 3] = step.matrix[:3, 3] / 2                       # the foot point of the origin
        helper = _object(f"{item['moris_key']}/{name}", helpers, "EMPTY")
        helper.matrix_world = Matrix(_scaled(plane, scale))
        modifier.mirror_object = helper
        modifier.use_axis = (True, False, False)
        modifier.use_mirror_merge = False
    else:
        modifier = _modifier(item, label, "NODES")
        group_name = f"moris_move {item['moris_key']}/{name}"

        def build(group, start, end):
            node = group.nodes.new("GeometryNodeTransform")
            group.links.new(start.outputs[0], node.inputs["Geometry"])
            flip = group.nodes.new("GeometryNodeFlipFaces")
            group.links.new(node.outputs[0], flip.inputs["Mesh"])
            group.links.new(flip.outputs[0], end.inputs[0])

        group = _node_group(group_name, build)
        node = next(n for n in group.nodes if n.bl_idname == "GeometryNodeTransform")
        local = inverse @ step.matrix @ frame
        size = np.cbrt(np.linalg.det(local[:3, :3]))                # negative for a mirror
        node.inputs["Translation"].default_value = local[:3, 3] * scale
        node.inputs["Rotation"].default_value = Matrix(local[:3, :3] / size).to_euler()
        node.inputs["Scale"].default_value = (size, size, size)
        # A negative scale turns the surface inside out, so turn it back.
        flip = next(n for n in group.nodes if n.bl_idname == "GeometryNodeFlipFaces")
        flip.inputs["Selection"].default_value = bool(size < 0)
        modifier.node_group = group
        return [label]

    merge = _modifier(item, f"{label} merge", "NODES")
    merge.node_group = _merge_group()
    return [label, f"{label} merge"]


def _set_mesh(item, solid, segments, scale):
    vertices, faces = so.polygons(solid, segments)
    mesh = item.data
    materials = list(mesh.materials)
    mesh.clear_geometry()
    mesh.from_pydata((vertices * scale).tolist(), [], faces)
    mesh.update()
    for material in materials:
        if material and material.name not in mesh.materials:
            mesh.materials.append(material)


# -- writing the model into Blender --------------------------------------------------------------

def _write_dimensions(model, holder):
    # The full design, so that `read` needs no file.
    holder["moris_design"] = json.dumps(model.design)
    table = model.parameters.table
    for name in [key for key in holder.keys() if key not in table and key.startswith("dim ")]:
        del holder[name]
    for name, entry in table.items():
        key = f"dim {name}"
        kind = model.parameters.kind(name)
        value = int(entry["value"]) if kind == "count" else float(entry["value"])
        holder[key] = value
        limits = {side: entry[side] for side in ("min", "max") if entry.get(side) is not None}
        if kind == "count":
            limits = {"min": 1} | {side: int(bound) for side, bound in limits.items()}
        note = f"= {entry['expr']} (computed)" if entry.get("expr") else ""
        unit = {"length": model.design["units"], "angle": "rad"}.get(kind, "")
        holder.id_properties_ui(key).update(
            description=" ".join(filter(None, [kind, unit and f"in {unit}", note])), **limits)


def sync(model):
    """Create or update the Blender objects of a model. Returns a JSON-ready report.

    Raises before touching the scene if the history does not evaluate.
    """
    history = model.evaluate()
    stacks, owner = make_plan(model.features, history, model.result)
    scale = LENGTH_UNITS[model.design["units"]] / bpy.context.scene.unit_settings.scale_length
    visible, helpers = _collection(COLLECTION), _collection(HELPERS)

    holder = _object(HOLDER, helpers, "EMPTY")
    _write_dimensions(model, holder)

    final = owner[model.result].key
    objects, moved_by_hand = {}, []
    for key in stacks:
        item = objects[key] = _object(key, visible if key == final else helpers, "MESH")
        item.hide_render = key != final
        item.display_type = "TEXTURED" if key == final else "WIRE"

    for key, stack in stacks.items():
        item, solid = objects[key], history.bodies[stack.base]
        placed = Matrix(_scaled(solid.matrix, scale))
        last = item.get("moris_placed")
        now = [value for row in item.matrix_basis for value in row]
        if last is not None and not np.allclose(now, list(last), rtol=1e-5, atol=1e-6):
            moved_by_hand.append(item.name)
        item.matrix_basis = placed
        item["moris_placed"] = [value for row in item.matrix_basis for value in row]
        _set_mesh(item, solid, model.segments, scale)

        # Tags for the scene exporter (feature 2). Only a bare primitive is one.
        item["moris_id"] = key
        item["moris_kind"] = "mesh" if stack.modifiers or solid.kind == "extrude" else solid.kind
        if solid.material:
            item["moris_material"] = solid.material

        names = []
        for name in stack.modifiers:
            names += _apply_step(item, name, history.steps[name], solid.matrix, scale,
                                 owner, objects, helpers)
        for modifier in list(item.modifiers):
            if modifier.name.startswith(PREFIX) and modifier.name not in names:
                item.modifiers.remove(modifier)
        for index, name in enumerate(names):
            item.modifiers.move(item.modifiers.find(name), index)

    _remove_stale(set(stacks) | {HOLDER}, {f"{key}/{name}" for key, stack in stacks.items()
                                           for name in stack.modifiers})
    bpy.context.view_layer.update()
    warnings = [f"'{name}' was moved by hand and has been put back; change its dimensions instead"
                for name in moved_by_hand]
    return {"object": objects[final].name, "objects": [item.name for item in objects.values()],
            "warnings": warnings}


def _remove_stale(keys, helper_keys):
    for item in list(bpy.data.objects):
        key = item.get("moris_key")
        if key is not None and key not in keys and key not in helper_keys:
            mesh = item.data
            bpy.data.objects.remove(item)
            if mesh and not mesh.users:
                bpy.data.meshes.remove(mesh)
    for group in list(bpy.data.node_groups):
        if group.name.startswith("moris_move ") and not group.users:
            bpy.data.node_groups.remove(group)


# -- reading edits back -----------------------------------------------------------------------------

def holder():
    """The empty that carries the dimensions, or None."""
    return next((o for o in bpy.data.objects if o.get("moris_key") == HOLDER), None)


def read(folder="."):
    """The model in this Blender file, with dimensions edited in the properties panel.

    Returns `(model, changed)`. Edits to computed dimensions are ignored.
    """
    item = holder()
    if item is None:
        raise ValueError("this Blender file has no Moris design history")
    model = Model(json.loads(item["moris_design"]), folder)
    changed = []
    for name, entry in model.parameters.table.items():
        value = item.get(f"dim {name}")
        if value is None or entry.get("expr") is not None:
            continue
        if not math.isclose(value, entry["value"], rel_tol=1e-9, abs_tol=0.0):
            entry["value"] = value
            changed.append(name)
    return model, changed


def refresh(folder="."):
    """Rebuild after dimensions were edited in Blender. A bad edit is undone and raised."""
    model, changed = read(folder)
    try:
        report = sync(model)
    except ValueError:
        _write_dimensions(Model(json.loads(holder()["moris_design"]), folder), holder())
        raise
    return model, {**report, "changed": changed}


def volume(name):
    """Volume in Blender units of an object with its modifiers applied."""
    import bmesh

    graph = bpy.context.evaluated_depsgraph_get()
    item = bpy.data.objects[name].evaluated_get(graph)
    mesh = bmesh.new()
    mesh.from_mesh(item.to_mesh())
    mesh.transform(item.matrix_world)
    open_edges = sum(not edge.is_manifold for edge in mesh.edges)
    result = mesh.calc_volume(signed=True)
    mesh.free()
    item.to_mesh_clear()
    if open_edges:
        raise ValueError(f"'{name}' has {open_edges} open edges")
    return result


# -- live updates -----------------------------------------------------------------------------------------

_busy = False


@bpy.app.handlers.persistent
def _on_change(scene, graph):
    global _busy
    if _busy or holder() is None or not read()[1]:
        return
    _busy = True
    try:
        refresh()
    except ValueError as error:
        print(f"Moris: {error}")
    finally:
        _busy = False


def enable_live_updates():
    """Rebuild whenever a dimension is edited in the properties panel."""
    if _on_change not in bpy.app.handlers.depsgraph_update_post:
        bpy.app.handlers.depsgraph_update_post.append(_on_change)


def disable_live_updates():
    if _on_change in bpy.app.handlers.depsgraph_update_post:
        bpy.app.handlers.depsgraph_update_post.remove(_on_change)
