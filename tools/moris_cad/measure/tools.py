"""Functions that an agent can call. Each one takes file paths and plain values, and returns JSON data."""

import json
from pathlib import Path

from . import measure, moris_mesh
from .checks import run_checks as _run_checks
from .design import Design, DesignError
from .solids import Shapes


def _shapes(design_path, parameters=None):
    return Shapes(Design.load(design_path, parameters))


def measure_properties(design_path: str, solid: str | dict | None = None, parameters: dict | None = None) -> dict:
    """Measure volume, surface area, bounding box, mass, center of mass and inertia tensor.

    `solid` is a solid id or a Boolean tree such as {"op": "difference", "args": ["body", "hole"]}.
    Without it the final shape is measured. `parameters` tries other values for named parameters.
    Mass needs {"materials": {"steel": {"density": 7850}}} (kg/m^3) in the design file.
    """
    return measure.properties(_shapes(design_path, parameters), solid)


def measure_distance(
    design_path: str, first: str | list | dict, second: str | list | dict, parameters: dict | None = None
) -> dict:
    """Measure the shortest distance between two things, and the closest point on each.

    Each thing is a point [x, y, z], a solid id, a Boolean tree, {"region": id}, or a face patch
    {"solid": id, "selector": {"type": "plane", "point": [...], "normal": [...], "tol": 1e-4}}.
    """
    return measure.distance(_shapes(design_path, parameters), first, second)


def measure_angle(design_path: str, first: list | dict, second: list | dict, parameters: dict | None = None) -> dict:
    """Measure the angle in degrees between two flat face patches or direction vectors."""
    return measure.angle(_shapes(design_path, parameters), first, second)


def measure_radius(design_path: str, target: str | dict, parameters: dict | None = None) -> dict:
    """Measure the radius, center and axis of round faces, or of a cylinder, capsule or sphere by its id."""
    return measure.radius(_shapes(design_path, parameters), target)


def measure_wall_thickness(
    design_path: str,
    solid: str | dict | None = None,
    gaps: bool = False,
    below: float | None = None,
    samples: int = 20000,
    parameters: dict | None = None,
) -> dict:
    """Find the thinnest walls, or with `gaps` the narrowest slots and holes. `below` lists only thinner ones."""
    return measure.wall_thickness(_shapes(design_path, parameters), solid, samples, gaps=gaps, below=below)


def measure_interference(
    design_path: str, first: str | dict, second: str | dict, parameters: dict | None = None
) -> dict:
    """Measure the volume in which two solids or Boolean trees overlap, and where it is."""
    return measure.interference(_shapes(design_path, parameters), first, second)


def check_design(design_path: str, rules: list[dict] | None = None, parameters: dict | None = None) -> dict:
    """Check design rules and return pass, fail or error for each, with a location.

    Without `rules`, the "checks" in the design file are used. Rule types: min_thickness and
    min_clearance and max_mass (each with "value"), and fits_in_box (with "size").
    """
    return _run_checks(_shapes(design_path, parameters), rules)


def compare_with_mesh(
    design_path: str,
    mesh_path: str,
    blocks: list[str] | None = None,
    tolerance: float = 0.02,
    parameters: dict | None = None,
) -> dict:
    """Compare a design with the Exodus mesh that Moris made, and list walls and gaps that vanished.

    `blocks` names the solid blocks and may use wildcards, such as "*_p1". `tolerance` is the
    allowed relative difference in volume.
    """
    return moris_mesh.compare(_shapes(design_path, parameters), mesh_path, blocks, tolerance)


def annotations_of(result):
    """All annotations of a result, including those of each check."""
    found = list(result.get("annotations", []))
    for check in result.get("checks", []):
        if check["status"] != "pass":
            found += check["annotations"]
    return found


def annotation_script(result_path: str, script_path: str, scale: float = 1.0) -> dict:
    """Write a Python script that draws a saved result as dimensions in Blender.

    `result_path` is a JSON file with the result of another tool here. Run the script's text with
    the Blender MCP. It stores what it drew in `result`. `scale` converts design to Blender units.
    """
    annotations = annotations_of(json.loads(Path(result_path).read_text(encoding="utf-8")))
    if not annotations:
        raise DesignError(f"{result_path} has nothing to draw")
    source = Path(__file__).with_name("annotate_bpy.py").read_text(encoding="utf-8")
    # repr of the JSON text is a safe Python literal, whatever the labels contain
    call = f"\n\nimport json\n\nresult = draw(json.loads({json.dumps(annotations)!r}), scale={float(scale)!r})\n"
    Path(script_path).write_text(source + call, encoding="utf-8")
    return {"script": str(script_path), "annotations": len(annotations)}


TOOLS = {
    function.__name__: function
    for function in (
        measure_properties,
        measure_distance,
        measure_angle,
        measure_radius,
        measure_wall_thickness,
        measure_interference,
        check_design,
        compare_with_mesh,
        annotation_script,
    )
}
