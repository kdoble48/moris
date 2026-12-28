"""Animates a result: the load builds up from zero, and movement and stress grow with it. Moris does not have to run again,
because the analysis is linear: at half the load, everything is half as large."""

from __future__ import annotations

import json
import math
import os
import shutil
import sys
import tempfile
from pathlib import Path

import bpy
import numpy as np
from bpy_extras import anim_utils
from mathutils import Euler, Quaternion

from . import clip, ops, outcome, result, run

SHARE, SAYS = "Share of Load", "Name the Load"
SECONDS = 3.0  # about how long one loop takes
_BEFORE = "moris_exaggerate_before"  # on the tree, to put it back


def result_of(obj):
    """The result that ``obj`` is, or that of the part ``obj``."""
    part = ops.part_of(obj)
    return next((o for o in bpy.data.objects if part is not None and o.get(result.PART) == part and result.MODIFIER in o.modifiers), None)


def _socket(shown):
    tree = shown.modifiers[result.MODIFIER].node_group
    return outcome.block_with(tree, SHARE) if tree is not None else None


def _curve(shown):
    """The keyframes of the load as (all curves of the tree, the one of the load), or None."""
    socket = _socket(shown)
    data = socket.id_data.animation_data if socket is not None else None
    if data is None or data.action is None or data.action_slot is None:
        return None
    channels = anim_utils.action_get_channelbag_for_slot(data.action, data.action_slot)
    curve = channels.fcurves.find(socket.path_from_id("default_value")) if channels is not None else None
    return (channels.fcurves, curve) if curve is not None else None


def is_animated(shown) -> bool:
    return shown is not None and _curve(shown) is not None


def frames(scene) -> tuple[int, int]:
    """The frames that Blender plays."""
    if scene.use_preview_range:
        return scene.frame_preview_start, scene.frame_preview_end
    return scene.frame_start, scene.frame_end


def fitting_exaggeration(size: float, movement: float) -> float:
    """1, 2, 5, 10, 20 and so on, so that the part moves by up to 6 % of its size. Both are in mm."""
    if movement <= 0:
        return 1.0
    wanted = max(0.06 * size / movement, 1.0)
    power = 10.0 ** math.floor(math.log10(wanted))
    return max(step * power for step in (1, 2, 5) if step * power <= wanted)


def add(shown, scene) -> None:
    """Let the load go up and down over the frames of the scene, in loops without a jump. No setting of the scene changes."""
    remove(shown)
    modifier = shown.modifiers[result.MODIFIER]
    socket = _socket(shown)
    first, last = frames(scene)
    length = last - first + 1
    loops = max(1, round(length / (SECONDS * scene.render.fps / scene.render.fps_base)))
    period = length / loops
    # Up, a short stay at the full load, and down. The last key of a loop is the first one of the next.
    for loop in range(loops):
        for at, share in ((0.0, 0.0), (0.6, 1.0), (0.75, 1.0), (1.0, 0.0)):
            socket.default_value = share
            socket.keyframe_insert("default_value", frame=first + (loop + at) * period)
    _, curve = _curve(shown)
    for key in curve.keyframe_points:
        key.interpolation = "LINEAR"
    result.set_input(modifier, SAYS, True)
    if result.has_input(modifier, "Exaggerate") and result.get_input(modifier, "Exaggerate") == 0.0:  # else the part would stand still
        points = np.empty(3 * len(shown.data.vertices), np.float32)
        shown.data.vertices.foreach_get("co", points)
        size = float(np.linalg.norm(np.ptp(points.reshape(-1, 3), axis=0))) / result.get_input(modifier, "Units per mm")
        chosen = fitting_exaggeration(size, result.report_of(shown)["largest_displacement_mm"])
        result.set_input(modifier, "Exaggerate", chosen)
        modifier.node_group[_BEFORE] = chosen


def remove(shown) -> None:
    """Back to the full load. Other keyframes of the user stay."""
    found = _curve(shown)
    if found is None:
        return
    curves, curve = found
    curves.remove(curve)
    modifier = shown.modifiers[result.MODIFIER]
    result.set_input(modifier, SHARE, 1.0)
    result.set_input(modifier, SAYS, False)
    chosen = modifier.node_group.get(_BEFORE)
    if chosen is not None:
        if result.has_input(modifier, "Exaggerate") and result.get_input(modifier, "Exaggerate") == chosen:
            result.set_input(modifier, "Exaggerate", 0.0)
        del modifier.node_group[_BEFORE]


# --- the clip ----------------------------------------------------------------------------------------------------


class Clip(run.Run):
    """A clip that is being saved, by a second Blender without a window. See `clip` for why."""

    def __init__(self, shown, scene, path: Path, rotation: Quaternion, orthographic: bool):
        super().__init__(Path(tempfile.mkdtemp(prefix="moris_clip_", dir=bpy.app.tempdir)))
        self.name, self.path = shown.name, path
        # Only the result and what it needs, as it is now. The file of the user may be large, and is not saved by this.
        bpy.data.libraries.write(str(self.folder / "result.blend"), {shown}, path_remap="ABSOLUTE")
        job = clip.describe(shown, scene, *frames(scene), rotation, orthographic)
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
    bl_description = "Build the load up from zero to full and back, over the frames of the scene. Movement and stress colors grow with it"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        shown = result_of(context.active_object)
        part, modifier = shown[result.PART], shown.modifiers[result.MODIFIER]
        if result.use_blocks(modifier, part.name if part is not None else shown.name, with_load=True) and part is not None:
            written = ops.run_folder(part) / "case" / "part.xml"
            if written.is_file():
                outcome.show_deck(modifier.node_group, part.name, written.read_text(encoding="utf-8"))
        if _socket(shown) is None:
            self.report({"ERROR"}, "The block Load of this result is missing, or something is linked to its share of the load.")
            return {"CANCELLED"}
        first, last = frames(context.scene)
        if last - first < 11:
            self.report({"ERROR"}, "The scene has fewer than 12 frames. Set a later End in the timeline.")
            return {"CANCELLED"}
        add(shown, context.scene)
        if part is not None:
            ops.show_only(shown, part)
        context.scene.frame_set(first)
        if context.screen is not None and not bpy.app.background and not context.screen.is_animation_playing:
            bpy.ops.screen.animation_play()
        return {"FINISHED"}


class MORIS_OT_animate_remove(_OnResult, bpy.types.Operator):
    bl_idname = "moris.animate_remove"
    bl_label = "Remove Animation"
    bl_description = "Show the result at the full load again"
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
        if not is_animated(shown):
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
        CLIP = Clip(shown, context.scene, folder / f"{bpy.path.clean_name(shown.name)}.mp4", rotation, flat)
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
    if not is_animated(shown):
        layout.operator("moris.animate", text=f"Animate {shown.name}", icon="PLAY")
        return
    box = layout.box()
    box.label(text=f"Animation of {shown.name}", icon="ANIM")
    first, last = frames(context.scene)
    box.label(text=f"Load from 0 to 100%, frames {first} to {last}")
    playing = context.screen.is_animation_playing
    row = box.row(align=True)
    row.scale_y = 1.3
    row.operator("screen.animation_play", text="Pause" if playing else "Play", icon="PAUSE" if playing else "PLAY")
    if not is_saving():
        row.operator("moris.save_clip", icon="RENDER_ANIMATION")
    box.operator("moris.animate_remove", icon="X")
    if CLIP is not None and CLIP.name == shown.name and not CLIP.busy:
        if CLIP.error:
            box.label(text=f"No clip. {CLIP.error}", icon="ERROR")
        elif CLIP.path.is_file():
            box.operator("wm.path_open", text=f"Open {CLIP.path.name}", icon="FILE_MOVIE").filepath = str(CLIP.path)


CLASSES = (MORIS_OT_animate, MORIS_OT_animate_remove, MORIS_OT_save_clip, MORIS_OT_stop_clip)
