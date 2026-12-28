"""Animates a result with one of the `packages`. Moris does not have to run again."""

from __future__ import annotations

import json
import math
import os
import shutil
import sys
import tempfile
from pathlib import Path

import bpy
from bpy_extras import anim_utils
from mathutils import Euler, Quaternion

from . import clip, designs, ops, outcome, result, run
from .packages import PACKAGES, Package

_PACKAGE, _BEFORE = "moris_package", "moris_before"  # on the tree: what is animated, and the settings to put back


def result_of(obj):
    """The result that ``obj`` is, or that of the part ``obj``."""
    part = ops.part_of(obj)
    return next((o for o in bpy.data.objects if part is not None and o.get(result.PART) == part and result.MODIFIER in o.modifiers), None)


def _tree(shown):
    return shown.modifiers[result.MODIFIER].node_group


def _socket(shown, package: Package):
    tree = _tree(shown)
    block = outcome.blocks_of(tree).get(package.block) if tree is not None else None
    return block.inputs.get(package.moves) if block is not None else None


def _curve(shown, package: Package):
    """The keyframes of the package as (all curves of the tree, its own one), or None."""
    socket = _socket(shown, package)
    data = socket.id_data.animation_data if socket is not None else None
    if data is None or data.action is None or data.action_slot is None:
        return None
    channels = anim_utils.action_get_channelbag_for_slot(data.action, data.action_slot)
    curve = channels.fcurves.find(socket.path_from_id("default_value")) if channels is not None else None
    return (channels.fcurves, curve) if curve is not None else None


def package_of(shown) -> str | None:
    """The package that ``shown`` is animated with."""
    tree = _tree(shown) if shown is not None else None
    key = tree.get(_PACKAGE) if tree is not None else None
    return key if key in PACKAGES and _curve(shown, PACKAGES[key]) is not None else None


def frames(scene) -> tuple[int, int]:
    """The frames that Blender plays."""
    if scene.use_preview_range:
        return scene.frame_preview_start, scene.frame_preview_end
    return scene.frame_start, scene.frame_end


def _plain(value):
    return value if isinstance(value, (bool, int, float, str)) else None


def add(shown, scene, key: str) -> None:
    """Animate over the frames of the scene, in loops without a jump. No setting of the scene changes.

    The nodes of the package are put into the column if they are not there, and selected.
    """
    remove(shown)
    package, modifier, tree = PACKAGES[key], shown.modifiers[result.MODIFIER], _tree(shown)
    if package.reads and package.reads not in outcome.blocks_of(tree):
        raise ValueError(f"It needs the block {package.reads}, which was removed from this result")
    outcome.refresh(tree)
    if key == "DESIGNS":
        designs.load(shown, result.get_input(modifier, "Units per mm"))
    if package.block in outcome.OPTIONAL and outcome.insert(tree, package.block) is None:
        raise ValueError("The nodes of this result were changed, so there is no place for the block")
    socket = _socket(shown, package)
    if socket is None or socket.is_linked:
        raise ValueError(f"The block {package.block} is missing, or something is linked to {package.moves}")
    # A setting is missing if the user has removed its block.
    settings, before = {name: value for name, value in package.settings(shown).items() if result.has_input(modifier, name)}, {}
    for name, value in settings.items():
        if _plain(value) is not None:
            before[name] = (_plain(result.get_input(modifier, name)), value)
        result.set_input(modifier, name, value)
    tree[_BEFORE], tree[_PACKAGE] = json.dumps(before), key
    if key == "DESIGNS":
        outcome.explain(tree, package.block, designs.table(shown))

    first, last = frames(scene)
    length = last - first + 1
    loops = max(1, round(length / (package.seconds(shown) * scene.render.fps / scene.render.fps_base)))
    period = length / loops
    for loop in range(loops):
        for at, value in package.keys(shown):  # the last key of a loop is the first one of the next
            socket.default_value = int(value) if socket.type == "INT" else value
            socket.keyframe_insert("default_value", frame=first + (loop + at) * period)
    _, curve = _curve(shown, package)
    for point in curve.keyframe_points:
        point.interpolation = "CONSTANT" if package.steps else "LINEAR"
    for node in tree.nodes:
        node.select = False
    socket.node.select, tree.nodes.active = True, socket.node


def remove(shown) -> None:
    """Take the nodes and the keyframes of the animation away, and put the settings back. Other keyframes stay."""
    key = package_of(shown)
    if key is None:
        return
    package, modifier, tree = PACKAGES[key], shown.modifiers[result.MODIFIER], _tree(shown)
    curves, curve = _curve(shown, package)
    curves.remove(curve)
    if package.block in outcome.OPTIONAL:
        outcome.take_out(tree, package.block)
    else:
        result.set_input(modifier, package.moves, 1.0)
    for name, (old, new) in json.loads(tree.get(_BEFORE, "{}")).items():
        if name == "Title":
            result.set_input(modifier, name, result.title(result.report_of(shown)))
        elif result.has_input(modifier, name):
            now = result.get_input(modifier, name)
            # What the user has changed in the meantime stays.
            if math.isclose(now, new, rel_tol=1e-5) if isinstance(new, float) else now == new:
                result.set_input(modifier, name, old)
    del tree[_BEFORE], tree[_PACKAGE]


# --- the clip ----------------------------------------------------------------------------------------------------


class Clip(run.Run):
    """A clip that is being saved, by a second Blender without a window. See `clip` for why."""

    def __init__(self, shown, scene, path: Path, rotation: Quaternion, orthographic: bool):
        super().__init__(Path(tempfile.mkdtemp(prefix="moris_clip_", dir=bpy.app.tempdir)))
        self.name, self.package, self.path = shown.name, package_of(shown), path
        # Only the result and what it needs, as it is now. The file of the user may be large, and is not saved by this.
        bpy.data.libraries.write(str(self.folder / "result.blend"), {shown}, path_remap="ABSOLUTE")
        job = clip.describe(shown, scene, *frames(scene), rotation, orthographic, self.package)
        (self.folder / "job.json").write_text(json.dumps(job), encoding="utf-8")

    def start(self) -> None:
        package = Path(__file__).parent
        code = (f"import sys, importlib; sys.dont_write_bytecode = True; sys.path.insert(0, {str(package.parent)!r}); "
                f"importlib.import_module({package.name + '.clip'!r}).main({str(self.folder)!r})")
        blender = bpy.app.binary_path  # empty if Blender is a module of Python
        self.launch([blender, "--background", "--factory-startup", "--python-expr", code] if blender else [sys.executable, "-c", code],
                    dict(os.environ), package, "Blender")  # not in its folder, which could then not be removed


    def update(self) -> None:
        super().update()
        if self.busy or not self.folder.is_dir():
            return
        if self.done:
            try:
                shutil.copyfile(self.folder / "clip.mp4", self.path)
            except OSError as error:  # another program can have the old one open
                self.error = f"Cannot write {self.path.name}: {error.strerror}"
        shutil.rmtree(self.folder, ignore_errors=True)


CLIP: Clip | None = None  # the last one, for the panel


def is_saving() -> bool:
    return CLIP is not None and CLIP.busy


def _follow() -> float | None:
    CLIP.update()
    ops.redraw(bpy.context)
    return 0.5 if CLIP.busy else None


# --- the buttons -------------------------------------------------------------------------------------------------


class _OnResult:
    """The buttons work on the result of the active part, or on the active result."""

    @classmethod
    def poll(cls, context):
        return context.mode == "OBJECT" and result.report_of(result_of(context.active_object)) is not None


class MORIS_OT_animate(_OnResult, bpy.types.Operator):
    bl_idname = "moris.animate"
    bl_label = "Animate Result"
    bl_options = {"REGISTER", "UNDO"}

    package: bpy.props.EnumProperty(name="Animation", items=[(key, entry.label, entry.about) for key, entry in PACKAGES.items()])

    @classmethod
    def description(cls, context, properties):
        return PACKAGES[properties.package].about + ". Sets up its nodes and keyframes over the frames of the scene, and plays it"

    def execute(self, context):
        shown = result_of(context.active_object)
        part, modifier = shown[result.PART], shown.modifiers[result.MODIFIER]
        if result.use_blocks(modifier, part.name if part is not None else shown.name, with_load=self.package == "LOAD") and part is not None:
            written = ops.run_folder(part) / "case" / "part.xml"
            if written.is_file():
                outcome.show_deck(modifier.node_group, part.name, written.read_text(encoding="utf-8"))
        package = PACKAGES[self.package]
        if not package.offered(shown):
            self.report({"ERROR"}, f"{package.label} {package.needs}.")
            return {"CANCELLED"}
        first, last = frames(context.scene)
        if last - first < 11:
            self.report({"ERROR"}, "The scene has fewer than 12 frames. Set a later End in the timeline.")
            return {"CANCELLED"}
        try:
            add(shown, context.scene, self.package)
        except (ValueError, OSError, KeyError) as error:
            self.report({"ERROR"}, f"{package.label}: {error}")
            return {"CANCELLED"}
        if part is not None:
            ops.show_only(shown, part)
        context.scene.frame_set(first)
        if context.screen is not None and not bpy.app.background and not context.screen.is_animation_playing:
            bpy.ops.screen.animation_play()
        return {"FINISHED"}


class MORIS_OT_animate_remove(_OnResult, bpy.types.Operator):
    bl_idname = "moris.animate_remove"
    bl_label = "Remove Animation"
    bl_description = "Take the keyframes and the nodes of the animation away, and show the result as it was"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        if context.screen is not None and context.screen.is_animation_playing:
            bpy.ops.screen.animation_cancel(restore_frame=False)
        remove(result_of(context.active_object))
        return {"FINISHED"}


class MORIS_OT_save_clip(_OnResult, bpy.types.Operator):
    bl_idname = "moris.save_clip"
    bl_label = "Save Clip"
    bl_description = ("Save the animation as an MP4 next to the files of the run, seen from the direction of the 3D view. "
                      "A second Blender renders it, so you can go on working")

    def execute(self, context):
        global CLIP
        shown = result_of(context.active_object)
        if package_of(shown) is None:
            self.report({"ERROR"}, "Animate the result first.")
            return {"CANCELLED"}
        if is_saving():
            self.report({"ERROR"}, "Another clip is being saved.")
            return {"CANCELLED"}
        if context.screen is not None and context.screen.is_animation_playing:
            bpy.ops.screen.animation_cancel(restore_frame=False)
        view = context.region_data
        rotation, flat = (view.view_rotation.copy(), not view.is_perspective) if view is not None else (Euler((0.9, 0.0, 0.5)).to_quaternion(), True)
        folder = ops.run_folder(shown[result.PART] or shown)
        folder.mkdir(parents=True, exist_ok=True)
        CLIP = Clip(shown, context.scene, folder / f"{bpy.path.clean_name(shown.name)}_{package_of(shown).lower()}.mp4", rotation, flat)
        CLIP.start()
        # Persistent, because the clip goes on if another file is opened.
        bpy.app.timers.register(_follow, first_interval=0.5, persistent=True)
        return {"FINISHED"}


class MORIS_OT_stop_clip(bpy.types.Operator):
    bl_idname = "moris.stop_clip"
    bl_label = "Stop"
    bl_description = "Do not save the clip. An earlier one stays as it is"

    @classmethod
    def poll(cls, context):
        return is_saving()

    def execute(self, context):
        CLIP.stop()
        return {"FINISHED"}


def draw(layout, context, shown) -> None:
    """The part of the panel that belongs to the animation."""
    if is_saving():
        row = layout.row()
        row.label(text=f"Saving clip of {CLIP.name}: {CLIP.stage}", icon="RENDER_ANIMATION")
        row.operator("moris.stop_clip", icon="CANCEL")
        return
    box = layout.box()
    box.label(text=f"Animate {shown.name}", icon="ANIM")
    now, column = package_of(shown), box.column(align=True)
    for key, package in PACKAGES.items():
        row, offered = column.row(align=True), package.offered(shown)
        row.enabled = offered
        words = package.label if offered else f"{package.label} ({package.needs})"
        row.operator("moris.animate", text=words, icon=package.icon, depress=key == now).package = key
    if now is None:
        return
    first, last = frames(context.scene)
    box.label(text=f"{PACKAGES[now].label}, frames {first} to {last}")
    playing = context.screen.is_animation_playing
    row = box.row(align=True)
    row.scale_y = 1.3
    row.operator("screen.animation_play", text="Pause" if playing else "Play", icon="PAUSE" if playing else "PLAY")
    if not is_saving():
        row.operator("moris.save_clip", icon="RENDER_ANIMATION")
    box.operator("moris.animate_remove", icon="X")
    if CLIP is not None and CLIP.name == shown.name and CLIP.package == now and not CLIP.busy:
        if CLIP.error:
            box.label(text=f"No clip. {CLIP.error}", icon="ERROR")
        elif CLIP.path.is_file():
            box.operator("wm.path_open", text=f"Open {CLIP.path.name}", icon="FILE_MOVIE").filepath = str(CLIP.path)


CLASSES = (MORIS_OT_animate, MORIS_OT_animate_remove, MORIS_OT_save_clip, MORIS_OT_stop_clip)
