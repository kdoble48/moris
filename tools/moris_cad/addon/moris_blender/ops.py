"""What the buttons do."""

from __future__ import annotations

import re
import tempfile
from pathlib import Path
from typing import NamedTuple

import bpy

from . import deck, nodes, read, result, run, starter
from .deck import preferences
from .setup import SetupError

CURRENT: run.Run | None = None  # the last run, for the panel


def part_of(obj):
    """The part that ``obj`` is, or is the result of."""
    return obj.get(result.PART) if obj is not None and result.PART in obj else obj


def run_folder(part) -> Path:
    """Next to the .blend file, or in the temporary folder if it was never saved."""
    base = Path(bpy.data.filepath).parent / "moris" if bpy.data.filepath else Path(tempfile.gettempdir()) / "moris"
    return base / (re.sub(r"[^\w-]+", "_", part.name).strip("_") or "part")


def read_part(context, part):
    """Read a part that may be hidden behind its result. Blender does not compute hidden objects."""
    hidden, off = part.hide_get(), part.hide_viewport
    part.hide_viewport = False
    part.hide_set(False)
    try:
        return read.read(part, context.scene, context.evaluated_depsgraph_get())
    finally:
        part.hide_set(hidden)
        part.hide_viewport = off


def redraw(context) -> None:
    for window in context.window_manager.windows:
        for area in window.screen.areas:
            if area.type == "VIEW_3D":
                area.tag_redraw()


class MORIS_OT_add_nodes(bpy.types.Operator):
    bl_idname = "moris.add_nodes"
    bl_label = "Add Moris Nodes"
    bl_description = "Give this part one node for each step: geometry, supports, loads, material and grid"
    bl_options = {"REGISTER", "UNDO"}

    @classmethod
    def poll(cls, context):
        return context.active_object is not None and context.active_object.type == "MESH"

    def execute(self, context):
        part = context.active_object
        tree = starter.add_setup(part, read.scene_to_mm(context.scene)).node_group
        deck.add(tree)
        deck.follow(tree)
        return {"FINISHED"}


class MORIS_OT_add_example(bpy.types.Operator):
    bl_idname = "moris.add_example"
    bl_label = "Add Example Bracket"
    bl_description = "Add a bolted bracket that is made of nodes: change its dimensions in the modifier"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        part = starter.add_bracket(context, read.scene_to_mm(context.scene))
        tree = part.modifiers[starter.MODIFIER].node_group
        deck.add(tree)
        deck.follow(tree)
        return {"FINISHED"}


class MORIS_OT_use_mm(bpy.types.Operator):
    bl_idname = "moris.use_mm"
    bl_label = "Work in mm"
    bl_description = "One Blender unit becomes one mm. Objects keep their numbers, so a cube of 2 m becomes one of 2 mm"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        settings = context.scene.unit_settings
        settings.system, settings.scale_length, settings.length_unit = "METRIC", 0.001, "MILLIMETERS"
        deck.follow_all()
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
        return read.is_set_up(part_of(context.active_object))

    def execute(self, context):
        part = part_of(context.active_object)
        try:
            path = read_part(context, part).write(run_folder(part))
        except SetupError as error:
            self.report({"ERROR"}, str(error))
            return {"CANCELLED"}
        self.report({"INFO"}, f"Written to {path.parent}")
        return {"FINISHED"}


class MORIS_OT_run(bpy.types.Operator):
    bl_idname = "moris.run"
    bl_label = "Solve This Part"

    optimize: bpy.props.BoolProperty(name="Optimize", default=False, options={"SKIP_SAVE"})

    @classmethod
    def poll(cls, context):
        return (CURRENT is None or not CURRENT.busy) and read.is_set_up(part_of(context.active_object))

    @classmethod
    def description(cls, context, properties):
        if properties.optimize:
            return "Look for the stiffest shape with the material that the node Moris Optimize leaves, and show every design"
        return "Solve only this part in Moris, with what its nodes say, and show stress and movement"

    def execute(self, context):
        global CURRENT
        part = part_of(context.active_object)
        settings = preferences(context)
        tools = settings.tools()
        if tools is None:
            self.report({"ERROR"}, "Set the Moris folder in the add-on's preferences.")
            return {"CANCELLED"}
        folder = run_folder(part)
        try:
            setup = read_part(context, part)
            if self.optimize and not setup.optimizes:
                raise SetupError("Add a Moris Optimize node, which says how much material may stay.")
            setup.write(folder)
        except SetupError as error:
            self.report({"ERROR"}, str(error))
            return {"CANCELLED"}
        _SEEN[part.name] = Seen(setup.fingerprint(), result.describe_setup(setup), read.scene_to_mm(context.scene))
        CURRENT = run.Run(folder)
        CURRENT.start(bpy.path.abspath(settings.python), tools, settings.worker_options() + ["--optimize"] * self.optimize)
        # Names, because an undo during the run invalidates references to objects.
        bpy.app.timers.register(_Follow(CURRENT, part.name, read.placement(part), context.scene.name, setup.fingerprint()), first_interval=0.2)
        return {"FINISHED"}


class _Follow:
    """Listens to a run, shows the designs of an optimization as they come, and the result once it is done."""

    def __init__(self, current: run.Run, part: str, placement, scene: str, setup: str):
        self.current, self.part, self.placement, self.scene, self.setup = current, part, placement, scene, setup
        self.shown = 0  # designs
        self.has_part = False

    def __call__(self) -> float | None:
        self.current.update()
        redraw(bpy.context)
        part, scene = bpy.data.objects.get(self.part), bpy.data.scenes.get(self.scene)
        if part is None or scene is None:
            return 0.25 if self.current.busy else None
        mm = 1.0 / read.scene_to_mm(scene)
        if self.current.part and not self.has_part:
            self.has_part = True
            self.show_result(part, self.current.part, mm)
        for design in self.current.designs[self.shown:]:
            obj = result.add_design(part, self.placement, self.current.folder, design, self.current.seconds, mm)
            self.shown += 1
            if self.shown == 1:
                show_only(obj, part)
        if self.current.busy:
            return 0.25
        if self.current.done:
            self.show_result(part, self.current.done, mm)
            result.end_designs(part, self.current.done, mm)
        return None

    def show_result(self, part, report: dict, mm: float) -> None:
        shown = result.show(part, self.placement, self.current.folder, report, mm)
        result.find(part, result.RESULT)[result.SETUP] = self.setup
        show_only(shown, part)


class Seen(NamedTuple):
    """What a part was when the panel last read it."""

    fingerprint: str  # empty if the part could not be read
    lines: tuple[str, ...]  # what a run would solve, or why the part could not be read
    scale: float  # mm per unit of the scene, which can change without the part


_SEEN: dict[str, Seen] = {}  # by the name of the part
_CHANGED: set[str] = set()  # parts that may have another one now


@bpy.app.handlers.persistent
def note_changes(_scene, depsgraph) -> None:
    _CHANGED.update(update.id.name for update in depsgraph.updates if update.is_updated_geometry or update.is_updated_transform)


@bpy.app.handlers.persistent
def forget_parts(*_) -> None:
    """Another file may have other parts with the same names."""
    _SEEN.clear()


def look(context, part) -> Seen | None:
    """Read the part if it has changed. Blender does not compute a hidden part, and one in edit mode is not finished, so
    those count as last seen. None if the part was never seen."""
    scale, last = read.scene_to_mm(context.scene), _SEEN.get(part.name)
    if (part.name in _CHANGED or last is None or last.scale != scale) and part.visible_get() and part.mode != "EDIT":
        _CHANGED.discard(part.name)
        try:
            setup = read.read(part, context.scene, context.evaluated_depsgraph_get())
            _SEEN[part.name] = Seen(setup.fingerprint(), result.describe_setup(setup), scale)
        except SetupError as error:
            _SEEN[part.name] = Seen("", (str(error),), scale)
    return _SEEN.get(part.name)


def is_outdated(context, part, shown) -> bool:
    """Whether the part has changed since its result ``shown``."""
    seen = look(context, part)
    if result.SETUP not in shown or seen is None:
        return False
    # The part is hidden behind its result, so another scale of the scene is noticed without reading it again.
    return seen.scale != read.scene_to_mm(context.scene) or seen.fingerprint != shown[result.SETUP]


def show_only(shown, part) -> None:
    """Show the part or one of its results, and hide the others."""
    layer = bpy.context.view_layer
    layer.update()  # A result that was just added is not in the list of objects before this.
    family = [part, *(obj for obj in bpy.data.objects if obj.get(result.PART) == part)]
    for obj in family:
        if obj.name in layer.objects:
            obj.hide_set(obj != shown)
            obj.hide_render = obj != shown
    if shown.name in layer.objects and (layer.objects.active is None or layer.objects.active.mode == "OBJECT"):
        for obj in layer.objects:
            obj.select_set(obj == shown)
        layer.objects.active = shown


class MORIS_OT_stop(bpy.types.Operator):
    bl_idname = "moris.stop"
    bl_label = "Stop"
    bl_description = "Stop Moris and keep the last result"

    def execute(self, context):
        if CURRENT is not None:
            CURRENT.stop()
        return {"FINISHED"}


class MORIS_OT_show(bpy.types.Operator):
    bl_idname = "moris.show"
    bl_label = "Show"
    bl_description = "Show this and hide the others"
    bl_options = {"REGISTER", "UNDO"}

    role: bpy.props.StringProperty(description="part, result, designs or optimized")

    def execute(self, context):
        part = part_of(context.active_object)
        shown = part if self.role == "part" else result.find(part, self.role)
        if shown is None:
            self.report({"INFO"}, "Solve the part first")
            return {"CANCELLED"}
        show_only(shown, part)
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


CLASSES = (MORIS_OT_add_nodes, MORIS_OT_add_example, MORIS_OT_use_mm, MORIS_OT_mark_faces, MORIS_OT_write, MORIS_OT_run, MORIS_OT_stop,
           MORIS_OT_show, MORIS_OT_add_group)
