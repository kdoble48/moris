"""Keep sketch-based solids inside a `design.json`.

A solid made from a sketch is an ordinary `mesh` solid with one extra key,
`sketch`, that says how it was made. Other tools can ignore that key. `rebuild`
uses it to remake every such solid after a dimension changes.
"""

import json
import os
from pathlib import Path
from typing import Any

from .errors import SketchError
from .files import write_json, write_mesh_obj, write_outline_obj
from .model import Sketch
from .profile import build_profile
from .solid import Placement, extrude, revolve
from .solver import solve

SCHEMA = "moris-cad/1"
OPERATIONS = ("extrude", "revolve", "outline")


def load_design(path: str | Path) -> dict[str, Any]:
    try:
        design = json.loads(Path(path).read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise SketchError(f"{path} is not valid JSON: {error}.") from error
    if not isinstance(design, dict) or design.get("schema") != SCHEMA:
        raise SketchError(f'{path} must have "schema": "{SCHEMA}".')
    return design


def _number(value: Any, parameters: dict[str, Any], what: str) -> float:
    if isinstance(value, dict) and set(value) == {"$param"}:
        name = value["$param"]
        if name not in parameters:
            raise SketchError(f"The {what} uses the dimension '{name}', which does not exist.")
        entry = parameters[name]
        value = entry.get("value") if isinstance(entry, dict) else entry
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise SketchError(f'The {what} must be a number or {{"$param": name}}.')
    return float(value)


def make_solid(
    recipe: dict[str, Any], folder: Path, solid_id: str, parameters: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Solve a sketch, build what `recipe` asks for, and write it into `folder`.

    `recipe` has `file` (the sketch), `operation`, and the options of that
    operation: `height` and `symmetric` for extrude; `axis` (a line in the sketch)
    and `angle` for revolve; `placement` and `tolerance` for all solids. Entries in
    `parameters` override dimensions of the same name in the sketch.
    """
    operation = recipe.get("operation")
    if operation not in OPERATIONS:
        raise SketchError(f"The operation must be one of {', '.join(OPERATIONS)}.")
    if not solid_id or Path(solid_id).name != solid_id or solid_id in (".", ".."):
        raise SketchError(f"'{solid_id}' cannot be used as a solid id, because it names a file.")
    sketch = Sketch.load(folder / recipe["file"])
    parameters = parameters or {}
    shared = {n: _number({"$param": n}, parameters, "sketch") for n in sketch.parameters
              if n in parameters}
    solution = solve(sketch, shared)
    solved = solution.sketch
    known = {**solved.parameters, **parameters}
    tolerance = recipe.get("tolerance")
    profile = build_profile(solved, tolerance)

    result: dict[str, Any] = {
        "id": solid_id,
        "file": f"{solid_id}.obj",
        "faces_file": f"{solid_id}.faces.json",
        "report": solution.report.to_dict(),
        "area": profile.area,
        "units": solved.units,
    }
    if operation == "outline":
        faces = write_outline_obj(folder / result["file"], profile)
        result["mesh_area"] = profile.polygon_area
        result["dimension"] = 2
    else:
        placement = Placement(**recipe.get("placement", {}))
        if operation == "extrude":
            height = _number(recipe.get("height"), known, "extrude height")
            mesh = extrude(profile, height, placement, bool(recipe.get("symmetric", False)))
        else:
            axis = solved.entities.get(recipe.get("axis", ""))
            if axis is None or axis.kind != "line":
                raise SketchError("The revolve axis must be the id of a line in the sketch.")
            start, end = (solved.points[name] for name in axis.points)
            angle = _number(recipe.get("angle", 360.0), known, "revolve angle")
            direction = (end[0] - start[0], end[1] - start[1])
            mesh = revolve(profile, start, direction, angle, placement, tolerance)
        write_mesh_obj(folder / result["file"], mesh)
        faces = mesh.faces
        result |= {
            "dimension": 3,
            "triangles": len(mesh.triangles),
            "volume": mesh.exact_volume,
            "mesh_volume": mesh.volume,
        }
    write_json(folder / result["faces_file"], faces)
    result["parameters"] = solved.parameters
    return result


def _csg_uses(node: Any) -> tuple[set[str], bool]:
    """Return the solids a `csg` tree uses, and whether it only joins them."""
    if isinstance(node, str):
        return {node}, True
    if not isinstance(node, dict) or not isinstance(node.get("args"), list):
        return set(), False
    parts = [_csg_uses(arg) for arg in node["args"]]
    joins = node.get("op") == "union" and all(only_joins for _, only_joins in parts)
    return set().union(*(used for used, _ in parts)), joins


def _join_part(design: dict[str, Any], solid_id: str, is_new: bool) -> bool:
    """Make a solid that was just added part of `csg`, and say whether `csg` uses it.

    A design without `csg` means all solids joined. While the part is that, a new
    solid joins it. Any other `csg` was chosen by someone, so it stays as it is.
    """
    ids = [solid["id"] for solid in design["solids"]]
    csg = design.get("csg")
    if csg:
        used, only_joins = _csg_uses(csg)
        joins_all = only_joins and used == set(ids) - {solid_id}
        if not (is_new and joins_all):
            return solid_id in used
    design["csg"] = ids[0] if len(ids) == 1 else {"op": "union", "args": ids}
    return True


def add_solid(
    design_path: str | Path, solid_id: str, recipe: dict[str, Any], material: str | None = None
) -> dict[str, Any]:
    """Build a solid from a sketch and add it to a design, creating the file if needed.

    `recipe["file"]` is relative to the design file. An existing solid with this id
    is replaced only if it also came from a sketch.

    If the part is all solids joined, the new solid joins it too. Any other `csg` is
    left alone; then `in_csg` in the result is false and `warning` says so.
    """
    path = Path(design_path)
    dimension = 2 if recipe.get("operation") == "outline" else 3
    sketch = Sketch.load(path.parent / recipe["file"])
    if path.exists():
        design = load_design(path)
    else:
        design = {
            "schema": SCHEMA,
            "name": sketch.name,
            "units": sketch.units,
            "dimension": dimension,
            "parameters": {},
            "solids": [],
            "regions": [],
        }
    if design.get("units", "m") != sketch.units:
        raise SketchError(
            f"The design uses {design.get('units', 'm')} but the sketch uses {sketch.units}."
        )
    if design.get("dimension", 3) != dimension:
        raise SketchError(
            f"The design is {design.get('dimension', 3)}D, but this would add a {dimension}D shape."
        )
    solids = design.setdefault("solids", [])
    old = next((solid for solid in solids if solid.get("id") == solid_id), None)
    if old is not None and "sketch" not in old:
        raise SketchError(f"The design already has a solid '{solid_id}' that is not a sketch.")

    parameters = design.setdefault("parameters", {})
    result = make_solid(recipe, path.parent, solid_id, parameters)
    for name, entry in result.pop("parameters").items():
        parameters.setdefault(name, entry if isinstance(entry, dict) else {"value": entry})
    entry = {"id": solid_id, "kind": "mesh", "file": result["file"]}
    if material:
        entry["material"] = material
    entry["sketch"] = {**recipe, "faces": result["faces_file"]}
    if old is None:
        solids.append(entry)
    else:
        old.update(entry)
    result["in_csg"] = _join_part(design, solid_id, is_new=old is None)
    if not result["in_csg"]:
        result["warning"] = (
            f"Solid '{solid_id}' was saved but is not part of the shape, because the design's "
            "'csg' does not use it. Add it to 'csg' to join it or cut it out."
        )
    write_json(path, design)
    return result


def rebuild(design_path: str | Path, parameters: dict[str, float] | None = None) -> list[dict]:
    """Remake every sketch-based solid, optionally after changing dimensions.

    Nothing is changed if any solid fails, so a design is never left half updated.
    """
    path = Path(design_path)
    design = load_design(path)
    known = design.setdefault("parameters", {})
    for name, value in (parameters or {}).items():
        if name not in known:
            raise SketchError(f"There is no dimension named '{name}' in the design.")
        entry = known[name] if isinstance(known[name], dict) else {}
        known[name] = {**entry, "value": _number(value, {}, f"dimension '{name}'")}
    recipes = [solid for solid in design.get("solids", []) if "sketch" in solid]

    results, staged = [], []
    try:
        for solid in recipes:
            # Build beside the real files, then swap everything in at the end.
            draft = f"{solid['id']}.new"
            staged.append((draft, solid["id"]))
            result = make_solid(solid["sketch"], path.parent, draft, known)
            result.pop("parameters")
            result |= {"id": solid["id"], "file": solid["file"]}
            result["faces_file"] = solid["sketch"].get("faces", f"{solid['id']}.faces.json")
            results.append(result)
        for (draft, _), result in zip(staged, results):
            os.replace(path.parent / f"{draft}.obj", path.parent / result["file"])
            os.replace(path.parent / f"{draft}.faces.json", path.parent / result["faces_file"])
    except SketchError as error:
        raise type(error)(
            f"Solid '{staged[-1][1]}': {error}",
            *([error.constraints] if hasattr(error, "constraints") else []),
        ) from error
    finally:
        for draft, _ in staged:
            (path.parent / f"{draft}.obj").unlink(missing_ok=True)
            (path.parent / f"{draft}.faces.json").unlink(missing_ok=True)
    write_json(path, design)
    return results
