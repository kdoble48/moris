"""Command line: `python -m moris_cad.export part.blend out_dir`. Needs `bpy`."""

import argparse
import contextlib
import json
import os
import sys

from . import ExportError


@contextlib.contextmanager
def _stdout_to_stderr():
    """Blender prints to the C-level stdout, which must carry only the JSON report."""
    sys.stdout.flush()
    saved = os.dup(1)
    os.dup2(2, 1)
    try:
        yield
    finally:
        sys.stdout.flush()
        os.dup2(saved, 1)
        os.close(saved)


def main() -> int:
    parser = argparse.ArgumentParser(prog="python -m moris_cad.export", description=__doc__)
    parser.add_argument("blend_file")
    parser.add_argument("out_dir")
    parser.add_argument("--object", action="append", dest="objects", help="repeat for several")
    parser.add_argument("--units", help="m, cm, mm, um, in or ft (default: m)")
    parser.add_argument("--name")
    parser.add_argument("--repair", action="store_true", help="fix simple mesh defects")
    args = parser.parse_args()
    try:
        with _stdout_to_stderr():
            import bpy

            from .extract_bpy import export_scene

            # Scripts inside a .blend file stay off, because the file may not be trusted.
            bpy.ops.wm.open_mainfile(filepath=os.path.abspath(args.blend_file), use_scripts=False)
            report = export_scene(args.out_dir, args.objects, args.units, args.name, args.repair)
    except (ExportError, RuntimeError, ImportError) as error:
        print(error, file=sys.stderr)
        print(json.dumps({"status": "failed", "error": str(error)}))
        return 1
    print(json.dumps({"status": "ok"} | report, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
