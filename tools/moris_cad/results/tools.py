"""Functions an agent can call. They take and return paths and plain data, and never import bpy."""

import json
import subprocess
import sys
from pathlib import Path

TOOLS_ROOT = Path(__file__).resolve().parents[2]
_RENDER_TIMEOUT = 1800  # seconds


def results_summary(path: str) -> dict:
    """Describe a Moris result: steps, blocks, side sets, and each field with its minimum and maximum.

    path: an Exodus file, or the file name given to Moris, which selects all optimization
    iterations (``<path>.e-s.NNNN``).
    """
    from . import package

    header, _ = package.build(path)
    return package.summary(header)


def results_render(path: str, output_dir: str, field: str | None = None, displacement_scale: float = 1.0,
                   show: str = "blocks", step: int = -1) -> dict:
    """Render one step of a Moris result to a PNG with a legend, and save a .blend file with all steps.

    Runs a separate background Blender (the ``bpy`` package), so an open Blender is not affected.
    field: a name from results_summary; by default the first field that is not only numbering.
    show: ``blocks`` or ``side_sets``. step: zero-based, negative counts from the end.
    """
    from . import package

    header, arrays = package.build(path)
    count = len(header["steps"])
    if not -count <= step < count:
        raise ValueError(f"no step {step}; the result has {count} steps")
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    stem = output / header["name"]
    packed, image, blend = (Path(f"{stem}{suffix}") for suffix in (".npz", ".png", ".blend"))
    package.save(packed, header, arrays)
    options = {"field": field, "displacement_scale": displacement_scale, "show": show}
    result = run_background(str(packed), {step % count: str(image)}, str(blend), options)
    return {**result, "package": str(packed)}


def results_blender_code(path: str, output_dir: str, field: str | None = None, displacement_scale: float = 1.0) -> dict:
    """Prepare a Moris result for an open Blender, and return the Python code to run there.

    Pass ``code`` to the ``execute_blender_code`` tool of a Blender MCP server on the same
    computer. The result opens in a new scene, so the model in the current scene is not changed.
    """
    from . import package

    header, arrays = package.build(path)
    output = Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    packed = output / f"{header['name']}.npz"
    package.save(packed, header, arrays)
    options = {"field": field, "displacement_scale": displacement_scale, "new_scene": True}
    return {"package": str(packed), "code": blender_code(str(packed), options)}


def blender_code(packed: str, options: dict) -> str:
    """Python that builds a package in any Blender on this computer. It sets ``result`` and prints JSON."""
    return "\n".join([
        "import json, sys",
        f"if {str(TOOLS_ROOT)!r} not in sys.path:",
        f"    sys.path.insert(0, {str(TOOLS_ROOT)!r})",
        "from moris_cad.results import scene_bpy",
        f"result = scene_bpy.show_package({packed!r}, **{options!r})",
        "print(json.dumps(result))",
    ]) + "\n"


def run_background(packed: str, images: dict[int, str], blend: str | None, options: dict) -> dict:
    """Build and render a package in a separate process, and return what ``show_package`` returns."""
    job = json.dumps({"package": packed, "images": images, "blend": blend, "options": options})
    process = subprocess.run([sys.executable, "-m", "moris_cad.results.background_bpy"], input=job, text=True,
                             capture_output=True, timeout=_RENDER_TIMEOUT, cwd=TOOLS_ROOT)
    lines = process.stdout.strip().splitlines()
    if process.returncode != 0 or not lines:
        reason = process.stderr.strip().splitlines()
        raise RuntimeError(f"Blender failed: {reason[-1] if reason else 'no output'}")
    return json.loads(lines[-1])


TOOLS = {
    "results_summary": results_summary,
    "results_render": results_render,
    "results_blender_code": results_blender_code,
}
