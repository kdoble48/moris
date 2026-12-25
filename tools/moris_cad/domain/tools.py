"""Functions an agent can call. Large data stays in files; results are plain JSON."""

from __future__ import annotations

from pathlib import Path

from .design import Design
from .estimate import load_model
from .grid import Grid
from .meshgen_xml import phases, write_xml
from .propose import GridTooLarge, check, propose, refining_solids


def propose_grid(
    design_file: str,
    memory_gb: float = 8.0,
    cell: float | None = None,
    order: int | None = None,
    save: bool = False,
    memory_model: str | None = None,
) -> dict:
    """Propose the Moris background grid for a design, with reasons and a memory estimate.

    ``cell`` and ``order`` override the measured choice. ``save`` writes the grid into the design
    file. If the grid needs more than ``memory_gb``, the status is ``refused``, nothing is saved,
    and ``suggestion`` holds a coarser grid.
    """
    design = Design.load(design_file)
    try:
        result = propose(design, memory_gb, cell, order, model=load_model(memory_model))
    except GridTooLarge as error:
        return {"status": "refused", "message": str(error), "suggestion": error.suggestion}
    if save:
        design.data["domain"] = dict(design.data.get("domain") or {}) | result["domain"]
        design.save(design_file)
    return result


def check_grid(design_file: str, memory_gb: float = 8.0, memory_model: str | None = None) -> dict:
    """Check the grid already in a design file: size, thin walls, grid planes on faces, lost geometry."""
    return check(Design.load(design_file), memory_gb=memory_gb, model=load_model(memory_model))


def write_meshgen_xml(
    design_file: str, xml_file: str, memory_gb: float = 8.0, memory_model: str | None = None
) -> dict:
    """Write the input for ``moris --meshgen`` from the grid in the design file, or from a proposal
    if it has none. A grid over ``memory_gb`` is refused and nothing is written.
    ``phase_names`` lists the material of each phase number, with void last."""
    design = Design.load(design_file)
    if design.data.get("domain"):
        result = check(design, memory_gb=memory_gb, model=load_model(memory_model))
    else:
        result = propose_grid(design_file, memory_gb, memory_model=memory_model)
    if result["status"] == "refused":
        return result
    files = write_xml(design, Grid.from_domain(result["domain"]), xml_file)
    return result | {"files": [str(file) for file in files], "phase_names": phases(design)[1]}


def preview_grid(design_file: str, blend_file: str, image_file: str | None = None) -> dict:
    """Save a Blender file, and optionally a picture, with the grid and the cells the surface cuts.

    Uses the grid in the design file, or a proposal if it has none. Needs the ``bpy`` package.
    """
    from .preview_bpy import save_preview

    design = Design.load(design_file)
    domain = design.data.get("domain") or propose(design)["domain"]
    Path(blend_file).parent.mkdir(parents=True, exist_ok=True)
    return save_preview(design, Grid.from_domain(domain), blend_file, image_file, refining_solids(design))


TOOLS = {
    "propose_grid": propose_grid,
    "check_grid": check_grid,
    "write_meshgen_xml": write_meshgen_xml,
    "preview_grid": preview_grid,
}
