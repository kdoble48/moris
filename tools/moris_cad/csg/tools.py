"""Agent-callable tools of the CSG area. Discovered by ``moris_cad.mcp_server`` through ``TOOLS``."""

from __future__ import annotations

from .compiler import compile_design
from .design import Design
from .emit import to_json, write_outputs


def csg_compile(design_path: str, out_dir: str, strategy: str = "auto", void_phase: str = "last") -> dict:
    """Compile the ``csg`` tree of a design file to Moris GEN parameters.

    ``strategy`` is ``auto``, ``phase_table`` (one geometry per solid, table of 2^n entries) or
    ``field_tree`` (combined fields, one geometry per material). Writes ``csg_moris.json``,
    ``csg_gen_parameters.cpp`` and, when possible, ``csg_meshgen_geometries.xml`` into ``out_dir``.
    Returns the chosen strategy with its reason, the geometry order, phase names, warnings and paths.
    """
    design = Design.load(design_path)
    compiled = compile_design(design, strategy, void_phase)
    paths = write_outputs(compiled, design, out_dir)
    summary = to_json(compiled)
    for key in ("gen", "phase_table"):
        summary.pop(key)
    return {**summary, "paths": paths}


def csg_validate(design_path: str, samples: int = 20000, seed: int = 0) -> dict:
    """Check both compiled forms of a design against ``manifold3d`` at random points and by volume.

    Returns the number of sampled points away from surfaces, the mismatch counts per strategy and the
    volumes. Needs the optional ``manifold3d`` package.
    """
    from .validate import validate_design

    return validate_design(Design.load(design_path), samples=samples, seed=seed)


def csg_from_blender(design_path: str, object_name: str) -> dict:
    """Read the Boolean modifier stack of a Blender object into a design file.

    Writes one OBJ per solid next to the design file and sets ``solids`` and ``csg``; other keys are
    kept. Runs in the current Python's ``bpy`` (Blender itself, or the ``bpy`` module).
    """
    from .modifiers_bpy import update_design

    return update_design(design_path, object_name)


TOOLS = {"csg_from_blender": csg_from_blender, "csg_compile": csg_compile, "csg_validate": csg_validate}
