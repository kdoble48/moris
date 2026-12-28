"""Renders a clip of a result, in a Blender of its own.

A render next to an open window crashed Blender now and then: both drew text at the same time. Here, a crash ends the clip and
nothing else. `animate` starts this in a second Blender without a window, and follows what it prints.
"""

from __future__ import annotations

import json
import math
import os
import threading
from pathlib import Path

import bpy
import numpy as np
from mathutils import Euler, Quaternion

from . import result

_LOOK = ("view_transform", "look", "exposure", "gamma")


def describe(shown, scene, first: int, last: int, rotation: Quaternion, orthographic: bool) -> dict:
    """All that the clip needs to know, next to the result itself."""
    return {"result": shown.name, "first": first, "last": last, "fps": scene.render.fps, "fps_base": scene.render.fps_base,
            "look": {key: getattr(scene.view_settings, key) for key in _LOOK}, "rotation": list(rotation), "orthographic": orthographic}


def set_up(clip, shown, job: dict, path: Path) -> None:
    """Fill the empty scene ``clip``."""
    rotation = Quaternion(job["rotation"])
    clip.collection.objects.link(shown)
    clip.frame_start, clip.frame_end, clip.frame_current = job["first"], job["last"], job["first"]
    clip.render.fps, clip.render.fps_base = job["fps"], job["fps_base"]
    # Square, because the legend stays readable on a phone.
    clip.render.resolution_x, clip.render.resolution_y, clip.render.resolution_percentage = 1080, 1080, 100
    for key, value in job["look"].items():
        setattr(clip.view_settings, key, value)
    clip.eevee.taa_render_samples = 16  # smooth enough, and four times as fast as 64
    clip.render.image_settings.media_type = "VIDEO"
    video = clip.render.ffmpeg
    video.format, video.codec, video.constant_rate_factor, video.audio_codec = "MPEG4", "H264", "HIGH", "NONE"
    clip.render.filepath = str(path)
    clip.world = bpy.data.worlds.new("Clip")
    clip.world.color = (0.4, 0.4, 0.4)
    light = bpy.data.objects.new("Clip light", bpy.data.lights.new("Clip light", "SUN"))
    light.data.energy, light.rotation_mode = 3.0, "QUATERNION"
    light.rotation_quaternion = rotation @ Euler((-0.5, -0.4, 0.0)).to_quaternion()
    camera = bpy.data.objects.new("Clip camera", bpy.data.cameras.new("Clip camera"))
    camera.data.type = "ORTHO" if job["orthographic"] else "PERSP"
    camera.rotation_mode, camera.rotation_quaternion = "QUATERNION", rotation
    for obj in (light, camera):
        clip.collection.objects.link(obj)
    clip.camera = camera
    clip.view_layers[0].update()  # which places the part
    _aim(shown, camera, rotation)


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


def _say(**message) -> None:
    print("\n" + json.dumps(message), flush=True)  # on a line of its own, because Blender prints too


def _end_with_parent() -> None:
    # The input closes when the clip is stopped, and when the other Blender ends. Not sys.stdin: Python crashes at its end if a
    # thread still reads from that.
    while os.read(0, 1):
        pass
    os._exit(1)


def main(folder: str) -> None:
    """Render the clip that ``folder`` describes to ``clip.mp4`` in there."""
    threading.Thread(target=_end_with_parent, daemon=True).start()
    path = Path(folder)
    try:
        job = json.loads((path / "job.json").read_text(encoding="utf-8"))
        bpy.ops.wm.read_factory_settings(use_empty=True)
        with bpy.data.libraries.load(str(path / "result.blend")) as (_, wanted):
            wanted.objects = [job["result"]]
        scene, total, written = bpy.context.scene, job["last"] - job["first"] + 1, []
        set_up(scene, wanted.objects[0], job, path / "clip.mp4")

        def count(*_) -> None:
            written.append(True)
            _say(stage=f"Frame {len(written)} of {total}")

        bpy.app.handlers.render_write.append(count)
        bpy.ops.render.render(animation=True)
        if len(written) < total:
            raise RuntimeError(f"Blender wrote {len(written)} of {total} frames")
        _say(done={"frames": total})
    except (RuntimeError, OSError, ValueError, LookupError, AttributeError) as error:
        _say(error=f"{type(error).__name__}: {error}")
