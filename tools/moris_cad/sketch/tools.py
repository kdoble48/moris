"""Sketch functions an agent can call. Discovered by the Moris MCP server.

Every function takes file paths and returns plain data. A sketch that cannot be
solved is a normal answer here, not a crash: `ok` is false and `error` says why.
"""

import functools
from collections.abc import Callable
from pathlib import Path

from .design import add_solid, rebuild
from .errors import ConflictError, SketchError
from .files import write_svg
from .model import Sketch
from .profile import build_profile
from .solver import solve


def _explained(function: Callable[..., dict]) -> Callable[..., dict]:
    @functools.wraps(function)
    def wrapper(*args, **kwargs) -> dict:
        try:
            return {"ok": True, **function(*args, **kwargs)}
        except ConflictError as error:
            return {"ok": False, "error": str(error), "conflict": error.constraints}
        except (SketchError, OSError) as error:
            return {"ok": False, "error": str(error)}

    return wrapper


@_explained
def sketch_check(
    sketch_path: str,
    parameters: dict[str, float] | None = None,
    solved_path: str | None = None,
    picture_path: str | None = None,
) -> dict:
    """Solve a 2D sketch and say whether it is under-, fully or over-constrained.

    `parameters` tries other values for named dimensions. `solved_path` saves the
    solved sketch and `picture_path` saves an SVG picture of it.
    """
    solution = solve(Sketch.load(sketch_path), parameters)
    result = {"report": solution.report.to_dict(), "points": solution.sketch.points}
    profile = None
    try:
        profile = build_profile(solution.sketch)
        result["area"] = profile.area
    except SketchError as error:
        result["outline_error"] = str(error)
    if solved_path:
        solution.sketch.save(solved_path)
    if picture_path:
        write_svg(picture_path, solution.sketch, profile)
    return result


def _recipe(design_path: str, sketch_path: str, operation: str, **options) -> dict:
    folder = Path(design_path).resolve().parent
    try:
        file = Path(sketch_path).resolve().relative_to(folder, walk_up=True).as_posix()
    except ValueError as error:
        raise SketchError("The sketch and the design must be on the same drive.") from error
    given = {name: value for name, value in options.items() if value is not None}
    return {"file": file, "operation": operation, **given}


@_explained
def sketch_extrude(
    design_path: str,
    solid_id: str,
    sketch_path: str,
    height: float | dict,
    symmetric: bool = False,
    placement: dict | None = None,
    tolerance: float | None = None,
    material: str | None = None,
) -> dict:
    """Extrude a sketch into a watertight solid and add it to a design file.

    `height` is a number or {"$param": "name"}. `placement` has `origin`, `x_axis`
    and `normal`. `tolerance` is the largest gap between an arc and its chords.
    """
    recipe = _recipe(
        design_path, sketch_path, "extrude", height=height, symmetric=symmetric or None,
        placement=placement, tolerance=tolerance,
    )
    return add_solid(design_path, solid_id, recipe, material)


@_explained
def sketch_revolve(
    design_path: str,
    solid_id: str,
    sketch_path: str,
    axis: str,
    angle: float | dict = 360.0,
    placement: dict | None = None,
    tolerance: float | None = None,
    material: str | None = None,
) -> dict:
    """Revolve a sketch around one of its lines and add the solid to a design file.

    `axis` is the id of a line in the sketch, usually a construction line.
    `angle` is in degrees.
    """
    recipe = _recipe(
        design_path, sketch_path, "revolve", axis=axis, angle=angle, placement=placement,
        tolerance=tolerance,
    )
    return add_solid(design_path, solid_id, recipe, material)


@_explained
def sketch_outline(
    design_path: str,
    solid_id: str,
    sketch_path: str,
    tolerance: float | None = None,
    material: str | None = None,
) -> dict:
    """Write a sketch as a 2D outline for Moris and add it to a 2D design file."""
    recipe = _recipe(design_path, sketch_path, "outline", tolerance=tolerance)
    return add_solid(design_path, solid_id, recipe, material)


@_explained
def sketch_rebuild(design_path: str, parameters: dict[str, float] | None = None) -> dict:
    """Change dimensions in a design and remake every solid that came from a sketch."""
    return {"solids": rebuild(design_path, parameters)}


TOOLS = {
    "sketch_check": sketch_check,
    "sketch_extrude": sketch_extrude,
    "sketch_revolve": sketch_revolve,
    "sketch_outline": sketch_outline,
    "sketch_rebuild": sketch_rebuild,
}
