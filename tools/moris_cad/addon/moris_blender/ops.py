"""What the buttons do."""

from __future__ import annotations

import re
import tempfile
from pathlib import Path

import bpy

from . import nodes, read, starter
from .setup import SetupError


def run_folder(part) -> Path:
    """Next to the .blend file, or in the temporary folder if it was never saved."""
    base = Path(bpy.data.filepath).parent / "moris" if bpy.data.filepath else Path(tempfile.gettempdir()) / "moris"
    return base / (re.sub(r"[^\w-]+", "_", part.name).strip("_") or "part")


def read_part(context, part):
    """Read a part that may be hidden. Blender does not compute hidden objects."""
    hidden, off = part.hide_get(), part.hide_viewport
    part.hide_viewport = False
    part.hide_set(False)
    try:
        return read.read(part, context.scene, context.evaluated_depsgraph_get())
    finally:
        part.hide_set(hidden)
        part.hide_viewport = off


class MORIS_OT_add_nodes(bpy.types.Operator):
    bl_idname = "moris.add_nodes"
    bl_label = "Add Moris Nodes"
    bl_description = "Give this part a node tree with a support, a force, a material and a grid to start from"
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return context.active_object is not None and context.active_object.type == "MESH"

    def execute(self, context):
        starter.add_setup(context.active_object, read.scene_to_mm(context.scene))
        return {"FINISHED"}


class MORIS_OT_add_example(bpy.types.Operator):
    bl_idname = "moris.add_example"
    bl_label = "Add Example Bracket"
    bl_description = "Add a bolted bracket that is made of nodes: change its dimensions in the modifier"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        starter.add_bracket(context, read.scene_to_mm(context.scene))
        return {"FINISHED"}


class MORIS_OT_use_mm(bpy.types.Operator):
    bl_idname = "moris.use_mm"
    bl_label = "Work in mm"
    bl_description = "One Blender unit becomes one mm. Objects keep their numbers, so a cube of 2 m becomes one of 2 mm"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        settings = context.scene.unit_settings
        settings.system, settings.scale_length, settings.length_unit = "METRIC", 0.001, "MILLIMETERS"
        return {"FINISHED"}


class MORIS_OT_mark_faces(bpy.types.Operator):
    bl_idname = "moris.mark_faces"
    bl_label = "Mark Faces"
    bl_description = "Mark the selected faces for the node Moris Pick Marked"
    bl_options = {"REGISTER", "UNDO"}

    name: bpy.props.StringProperty(name="Name", default="support", description="The name to give to Moris Pick Marked")
    clear: bpy.props.BoolProperty(name="Clear", default=False, options={"SKIP_SAVE"})

    @classmethod
    def poll(cls, context):
        return context.active_object is not None and context.active_object.mode == "EDIT" and context.active_object.type == "MESH"

    def execute(self, context):
        import bmesh

        mesh = context.active_object.data
        edited = bmesh.from_edit_mesh(mesh)
        key = f"moris_mark_{self.name}"
        layer = edited.faces.layers.bool.get(key) or edited.faces.layers.bool.new(key)
        for face in edited.faces:
            face[layer] = False if self.clear else face.select
        bmesh.update_edit_mesh(mesh)
        count = sum(face[layer] for face in edited.faces)
        self.report({"INFO"}, f"{count} faces are marked as {self.name}")
        return {"FINISHED"}


class MORIS_OT_write(bpy.types.Operator):
    bl_idname = "moris.write"
    bl_label = "Write Design File"
    bl_description = "Write design.json and part.obj, the input of all moris_cad tools, or say what is missing in the nodes"

    @classmethod
    def poll(cls, context):
        return read.is_set_up(context.active_object)

    def execute(self, context):
        part = context.active_object
        try:
            path = read_part(context, part).write(run_folder(part))
        except SetupError as error:
            self.report({"ERROR"}, str(error))
            return {"CANCELLED"}
        self.report({"INFO"}, f"Written to {path.parent}")
        return {"FINISHED"}


class MORIS_OT_add_group(bpy.types.Operator):
    """Behind the entries of the menu Add > Moris in the node editor."""

    bl_idname = "moris.add_group"
    bl_label = "Add Moris Node"
    bl_options = {"REGISTER", "UNDO"}

    name: bpy.props.StringProperty()

    @classmethod
    def description(cls, context, properties):
        return nodes.GROUPS[properties.name][0]

    def execute(self, context):
        tree = nodes.ensure(self.name)
        return bpy.ops.node.add_node("INVOKE_DEFAULT", type="GeometryNodeGroup", use_transform=True, settings=[
            {"name": "node_tree", "value": f"bpy.data.node_groups[{tree.name!r}]"}])


CLASSES = (MORIS_OT_add_nodes, MORIS_OT_add_example, MORIS_OT_use_mm, MORIS_OT_mark_faces, MORIS_OT_write, MORIS_OT_add_group)
