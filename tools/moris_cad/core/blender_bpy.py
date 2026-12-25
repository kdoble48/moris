"""The part of the ``bpy`` backend that needs Blender. Import it only through ``blender``."""

import bpy


def reset_scene() -> None:
    bpy.ops.wm.read_factory_settings(use_empty=True)


def execute(code: str) -> None:
    exec(code, {"bpy": bpy})
