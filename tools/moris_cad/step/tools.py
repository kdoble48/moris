"""STEP tools for an agent. Large data stays in files; results are short JSON."""

from __future__ import annotations

from . import export, importer


def step_inspect(step_path: str, units: str = "m") -> dict:
    """List the bodies of a STEP file with their volume, holes, faces and matching primitive.

    Nothing is written. Lengths in the result are in `units` (m, cm, mm, in or ft).
    """
    return importer.inspect_step(step_path, units)


def step_import(
    step_path: str,
    out_dir: str,
    grid_size: float | None = None,
    units: str = "m",
    analytic: bool = False,
    overwrite: bool = False,
) -> dict:
    """Convert a STEP file to design.json plus one OBJ and one face map per body.

    `grid_size` is the background element size in `units`; it sets how finely curves are divided.
    With `analytic`, bodies that are plain primitives are stored as primitives instead of meshes.
    An existing design.json in `out_dir` is only replaced with `overwrite`.
    """
    return importer.import_step(step_path, out_dir, grid_size, units, analytic=analytic, overwrite=overwrite)


def step_select_faces(
    faces_path: str,
    face_ids: list[int] | None = None,
    surface: str | None = None,
    radius: float | None = None,
    normal: list[float] | None = None,
    near: list[float] | None = None,
) -> dict:
    """Turn original CAD faces into a `face_ids` selector for a region of the design file.

    `faces_path` is a `.faces.json` file from step_import. Filters combine, for example
    surface="cylinder" with radius=0.004 selects the walls of every hole or shaft of that radius.
    near is a point and keeps only the closest of the faces that match.
    """
    return importer.select_faces(faces_path, face_ids, surface, radius, normal, near)


def step_export(design_path: str, step_path: str) -> dict:
    """Write a design made only of primitives (no meshes) as a STEP file."""
    return export.export_step(design_path, step_path)


TOOLS = {
    "step_inspect": step_inspect,
    "step_import": step_import,
    "step_select_faces": step_select_faces,
    "step_export": step_export,
}
