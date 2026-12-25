"""Tools for the MCP server. Large data stays in files; results are short summaries."""

from __future__ import annotations

from .exodus import read_exodus
from .pipeline import Options, reconstruct


def list_result_blocks(result_file: str) -> dict:
    """List the element blocks and side sets of an Exodus result, to choose the solid ones."""
    mesh = read_exodus(result_file)
    return {
        "dimension": mesh.dimension,
        "blocks": [{"name": b.name, "type": b.elem_type, "elements": len(b.connectivity)} for b in mesh.blocks],
        "side_sets": [{"name": n, "sides": len(rows)} for n, rows in mesh.side_sets.items()],
    }


def reconstruct_part(
    result_file: str,
    output_dir: str,
    blocks: list[str] | None = None,
    design_file: str | None = None,
    units: str | None = None,
    hold_side_sets: list[str] | None = None,
    field_name: str | None = None,
    threshold: float = 0.5,
    fit_shapes: bool = True,
    min_thickness: float | None = None,
    max_volume_change: float = 0.02,
    thickness: float | None = None,
) -> dict:
    """Turn the solid blocks of an optimization result into a clean, checked part.

    Writes STL, OBJ, 3MF, a design file and a full report. ``blocks`` are names
    or wildcards, such as ``["HMR_dummy_*_p1"]``. Marked regions of
    ``design_file`` and the named side sets stay flat (or round) and in place.
    A 2D result needs a ``thickness`` and becomes a plate.
    ``ok`` is false if a limit was missed; ``checks`` says which one.
    """
    options = Options(
        blocks=blocks,
        units=units,
        hold_side_sets=hold_side_sets or [],
        field_name=field_name,
        threshold=threshold,
        fit_shapes=fit_shapes,
        min_thickness=min_thickness,
        max_volume_change=max_volume_change,
        thickness=thickness,
    )
    report = reconstruct(result_file, output_dir, design_file, options)
    # Face lists can be long, and they are in the report file.
    report["shapes"] = [{k: v for k, v in shape.items() if k != "face_ids"} for shape in report["shapes"]]
    report["piece_count"] = len(report["pieces"])
    report["pieces"] = report["pieces"][:10]
    del report["options"]
    return report


def quad_remesh_part(obj_file: str, output_file: str, target_faces: int = 2000, blend_file: str | None = None) -> dict:
    """Remesh a clean part with quads in Blender, for further modeling. Needs the ``bpy`` package."""
    from .quad_bpy import quad_remesh

    return quad_remesh(obj_file, output_file, target_faces, blend_file)


TOOLS = {
    "list_result_blocks": list_result_blocks,
    "reconstruct_part": reconstruct_part,
    "quad_remesh_part": quad_remesh_part,
}
