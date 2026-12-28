"""Animates a result: the load builds up from zero, and movement and stress grow with it. Moris does not have to run again,
because the analysis is linear: at half the load, everything is half as large."""

from __future__ import annotations

import math
from pathlib import Path

import bpy
import numpy as np
from bpy_extras import anim_utils
from mathutils import Euler, Quaternion

from . import ops, outcome, result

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

_SCENE = "Moris clip"
_OURS = "moris_clip"  # on that scene


class Clip:
    """A clip that is being saved. It is rendered from a scene of its own, so nothing in the user's scene changes."""

    def __init__(self, shown, scene, path: Path, rotation: Quaternion, orthographic: bool):
        self.name, self.path, self.written, self.done = shown.name, path, 0, False
        self.display = ""  # how Blender showed renders before
        first, last = frames(scene)
        self.total = last - first + 1
        clip = bpy.data.scenes.new(_SCENE)
        self.scene, clip[_OURS] = clip.name, True
        clip.collection.objects.link(shown)
        clip.frame_start, clip.frame_end, clip.frame_current = first, last, first
        clip.render.fps, clip.render.fps_base = scene.render.fps, scene.render.fps_base
        # Square, because the legend stays readable on a phone.
        clip.render.resolution_x, clip.render.resolution_y, clip.render.resolution_percentage = 1080, 1080, 100
        for key in ("view_transform", "look", "exposure", "gamma"):
            setattr(clip.view_settings, key, getattr(scene.view_settings, key))
        clip.eevee.taa_render_samples = 16  # smooth enough, and four times as fast as 64
        clip.render.image_settings.media_type = "VIDEO"
        video = clip.render.ffmpeg
        video.format, video.codec, video.constant_rate_factor, video.audio_codec = "MPEG4", "H264", "HIGH", "NONE"
        clip.render.filepath = str(path)
        clip.world = bpy.data.worlds.new(_SCENE)
        clip.world.color = (0.4, 0.4, 0.4)
        light = bpy.data.objects.new(_SCENE, bpy.data.lights.new(_SCENE, "SUN"))
        light.data.energy, light.rotation_mode = 3.0, "QUATERNION"
        light.rotation_quaternion = rotation @ Euler((-0.5, -0.4, 0.0)).to_quaternion()
        camera = bpy.data.objects.new(_SCENE, bpy.data.cameras.new(_SCENE))
        camera.data.type = "ORTHO" if orthographic else "PERSP"
        camera.rotation_mode, camera.rotation_quaternion = "QUATERNION", rotation
        for obj in (light, camera):
            clip.collection.objects.link(obj)
        clip.camera = camera
        self._aim(shown, camera, rotation)

    @staticmethod
    def _aim(shown, camera, rotation: Quaternion) -> None:
        """Get the part into the picture at rest and at the full load, above the legend."""
        modifier = shown.modifiers[result.MODIFIER]
        mesh = shown.data
        points, moves = (np.empty(3 * len(mesh.vertices), np.float32) for _ in range(2))
        mesh.vertices.foreach_get("co", points)
        mesh.attributes["displacement"].data.foreach_get("vector", moves)
        points, moves = points.reshape(-1, 3), moves.reshape(-1, 3)
        exaggerate = result.get_input(modifier, "Exaggerate") if result.has_input(modifier, "Exaggerate") else 0.0
        moves = moves * exaggerate * result.get_input(modifier, "Units per mm")
        placed = np.array(shown.matrix_world)
        turn = np.array(rotation.to_matrix())  # its columns are right, up and back of the camera
        seen = (np.concatenate((points, points + moves)) @ placed[:3, :3].T + placed[:3, 3]) @ turn
        low, high = seen.min(axis=0), seen.max(axis=0)
        size = float(np.linalg.norm(high - low))
        border = 0.04 * size
        low, high = low - border, high + border
        across, up, deep = high - low
        # The legend takes the lower left quarter of the square picture, so the part gets the upper half.
        room = 0.5 if result.get_input(modifier, "Color Bar") else 1.0
        side = max(across, up / room)
        middle = (low + high) / 2
        middle[1] -= side * (1.0 - room) / 2
        if camera.data.type == "ORTHO":
            camera.data.ortho_scale, distance = side, 2.0 * size
        else:  # far enough for the side of the part that is nearest to the camera
            distance = side / 2 / math.tan(camera.data.angle / 2) + deep / 2
        camera.location = turn @ (middle + np.array((0.0, 0.0, distance)))
        camera.data.clip_start, camera.data.clip_end = 0.001 * size, distance + 10.0 * size

    def close(self) -> None:
        """Take the scene and all that was made for it away again."""
        clip = bpy.data.scenes.get(self.scene)
        if clip is None or _OURS not in clip:  # another file is open
            return
        made = [obj for obj in clip.collection.objects if obj.name.startswith(_SCENE)]
        world = clip.world
        bpy.data.scenes.remove(clip)
        for obj in made:
            data = obj.data
            bpy.data.objects.remove(obj)
            (bpy.data.cameras if isinstance(data, bpy.types.Camera) else bpy.data.lights).remove(data)
        bpy.data.worlds.remove(world)


CLIP: Clip | None = None  # the last one, for the panel


def is_saving() -> bool:
    return CLIP is not None and not CLIP.done


def _count(scene, *_) -> None:
    if is_saving() and scene.name == CLIP.scene:
        CLIP.written += 1


def _finish() -> None:
    bpy.context.preferences.view.render_display_type = CLIP.display
    if _count in bpy.app.handlers.render_write:  # it is gone if another file was opened
        bpy.app.handlers.render_write.remove(_count)
    CLIP.close()
    CLIP.done = True
    ops.redraw(bpy.context)


# --- the buttons -------------------------------------------------------------------------------------------------


class _OnResult:
    """The buttons work on the result of the active part, or on the active result."""

    @classmethod
    def poll(cls, context):
        return context.mode == "OBJECT" and not is_saving() and result.report_of(result_of(context.active_object)) is not None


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
    bl_description = "Save the animation as an MP4 next to the files of the run, seen from the direction of the 3D view. Esc stops it"

    def execute(self, context):
        global CLIP
        shown = result_of(context.active_object)
        if not is_animated(shown):
            self.report({"ERROR"}, "Animate the result first.")
            return {"CANCELLED"}
        if bpy.app.is_job_running("RENDER"):
            self.report({"ERROR"}, "Blender is rendering already.")
            return {"CANCELLED"}
        if context.screen is not None and context.screen.is_animation_playing:
            bpy.ops.screen.animation_cancel(restore_frame=False)
        view = context.region_data
        rotation, flat = (view.view_rotation.copy(), not view.is_perspective) if view is not None else (Euler((0.9, 0.0, 0.5)).to_quaternion(), True)
        folder = ops.run_folder(shown[result.PART] or shown)
        folder.mkdir(parents=True, exist_ok=True)
        CLIP = Clip(shown, context.scene, folder / f"{bpy.path.clean_name(shown.name)}.mp4", rotation, flat)
        settings = context.preferences.view
        CLIP.display, settings.render_display_type = settings.render_display_type, "NONE"  # no window of its own
        bpy.app.handlers.render_write.append(_count)
        if bpy.app.background:
            bpy.ops.render.render(animation=True, scene=CLIP.scene)
            _finish()
            return {"FINISHED"}
        bpy.ops.render.render("INVOKE_DEFAULT", animation=True, scene=CLIP.scene)
        _watch()
        return {"FINISHED"}


def _watch() -> None:
    """Follow the clip. Persistent, because opening another file ends the render, and this has to notice."""
    bpy.app.timers.register(_follow, first_interval=0.5, persistent=True)


def _follow() -> float | None:
    ops.redraw(bpy.context)
    if bpy.app.is_job_running("RENDER"):
        return 0.5
    _finish()
    return None


def draw(layout, context, shown) -> None:
    """The part of the panel that belongs to the animation."""
    if is_saving():
        layout.label(text=f"Saving clip: frame {CLIP.written} of {CLIP.total}", icon="RENDER_ANIMATION")
        return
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
    row.operator("moris.save_clip", icon="RENDER_ANIMATION")
    box.operator("moris.animate_remove", icon="X")
    if CLIP is not None and CLIP.name == shown.name:
        if CLIP.written < CLIP.total:
            box.label(text="The clip was stopped", icon="ERROR")
        elif CLIP.path.is_file():
            box.operator("wm.path_open", text=f"Open {CLIP.path.name}", icon="FILE_MOVIE").filepath = str(CLIP.path)


CLASSES = (MORIS_OT_animate, MORIS_OT_animate_remove, MORIS_OT_save_clip)
