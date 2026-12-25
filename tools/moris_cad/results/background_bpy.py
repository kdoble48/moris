"""Read a job from standard input, run it in an empty background Blender, print the result as JSON."""

import json
import sys

import bpy

from .scene_bpy import show_package


def main() -> None:
    job = json.load(sys.stdin)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    images = {int(step): file for step, file in job["images"].items()}
    result = show_package(job["package"], blend=job["blend"], images=images, **job["options"])
    print("\n" + json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
