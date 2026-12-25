"""Functions that an agent can call. None of them import `bpy` in this process."""

import json
import os
import subprocess
import sys
from pathlib import Path

from .checks import check_mesh
from .obj import read_obj

TOOLS_FOLDER = Path(__file__).resolve().parents[2]


def export_blend_file(
    blend_file: str,
    out_dir: str,
    objects: list[str] | None = None,
    units: str | None = None,
    repair: bool = False,
) -> dict:
    """Export a saved .blend file to design.json and OBJ files, in a separate process.

    Uses the collection MORIS, or the saved selection, unless `objects` names some.
    Returns status "ok" with solids and notes, or "failed" with an error to act on.
    """
    command = [sys.executable, "-m", "moris_cad.export"]
    command += [f"--object={name}" for name in objects or []]
    command += [f"--units={units}"] if units else []
    command += ["--repair"] if repair else []
    command += ["--", str(blend_file), str(out_dir)]
    path = os.pathsep.join(filter(None, [str(TOOLS_FOLDER), os.environ.get("PYTHONPATH")]))
    try:
        done = subprocess.run(
            command, capture_output=True, text=True, timeout=600, env=os.environ | {"PYTHONPATH": path}
        )
    except subprocess.TimeoutExpired:
        return {"status": "failed", "error": "the export took longer than 10 minutes"}
    try:
        return json.loads(done.stdout)
    except json.JSONDecodeError:
        return {"status": "failed", "error": done.stderr[-2000:] or f"exit code {done.returncode}"}


def export_code_for_blender(
    out_dir: str,
    objects: list[str] | None = None,
    units: str | None = None,
    repair: bool = False,
) -> dict:
    """Return Python that exports the scene open in a running Blender.

    Pass `code` to the `execute_blender_code` tool of a Blender MCP server on this
    computer. It prints a JSON report and also leaves it in the variable `result`.
    """
    arguments = {"out_dir": str(Path(out_dir).resolve()), "objects": objects, "units": units, "repair": repair}
    code = f"""import json, sys
if {str(TOOLS_FOLDER)!r} not in sys.path:
    sys.path.insert(0, {str(TOOLS_FOLDER)!r})
from moris_cad.export import ExportError
from moris_cad.export.extract_bpy import export_scene
try:
    result = {{"status": "ok", **export_scene(**{arguments!r})}}
except ExportError as error:
    result = {{"status": "failed", "error": str(error)}}
print(json.dumps(result))
"""
    return {"code": code}


def check_obj_file(obj_file: str) -> dict:
    """Check a triangle OBJ for holes, bad normals and crossings before Moris reads it."""
    return check_mesh(*read_obj(obj_file)).as_dict()


TOOLS = {
    "export_blend_file": export_blend_file,
    "export_code_for_blender": export_code_for_blender,
    "check_obj_file": check_obj_file,
}
