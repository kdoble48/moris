"""Load, validate, edit and save ``design.json``.

``Design.data`` is the parsed file and the only thing that is saved, so keys this
module does not know about survive a round trip. The typed views (``solids``,
``regions``, ``domain`` and so on) are read-only copies in which every ``$param``
reference has been replaced by its value.
"""

from __future__ import annotations

import copy
import json
import math
import os
import tempfile
from collections.abc import Iterator
from dataclasses import dataclass, field
from functools import cache
from pathlib import Path
from typing import Any

from jsonschema import Draft202012Validator
from jsonschema.exceptions import best_match

SCHEMA_ID = "moris-cad/1"

UNIT_IN_METERS = {"m": 1.0, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "in": 0.0254, "ft": 0.3048}

# Parameters without which a primitive has no definite shape. A missing `center` means
# the origin and a missing `axis` means +z, so neither is listed.
REQUIRED_PARAMS = {
    "box": ("size",),
    "cylinder": ("radius", "height"),
    "capsule": ("radius", "height"),
    "cone": ("radius", "height"),
    "torus": ("major_radius", "minor_radius"),
    "sphere": ("radius",),
    "ellipsoid": ("size",),
    "plane": (),
}


class DesignError(ValueError):
    """A design file is not usable. ``problems`` has one readable line per fault."""

    def __init__(self, problems: list[str], source: str = "design"):
        self.problems = problems
        super().__init__(f"{source} is not valid:\n" + "\n".join(f"  - {p}" for p in problems))


@dataclass(frozen=True)
class Parameter:
    name: str
    value: float
    min: float | None = None
    max: float | None = None
    design_variable: bool = False


@dataclass(frozen=True)
class Solid:
    id: str
    kind: str
    file: str | None = None
    material: str | None = None
    params: dict[str, Any] = field(default_factory=dict)


@dataclass(frozen=True)
class Region:
    id: str
    kind: str
    solid: str
    selector: dict[str, Any]
    value: Any = None


@dataclass(frozen=True)
class Domain:
    origin: list[float]
    size: list[float]
    elements: list[int]
    initial_refinement: int = 0
    interface_refinement: int = 0


@dataclass
class Design:
    data: dict[str, Any]
    path: Path | None = None

    @property
    def name(self) -> str:
        return self.data["name"]

    @property
    def units(self) -> str:
        return self.data["units"]

    @property
    def unit_in_meters(self) -> float:
        return UNIT_IN_METERS[self.units]

    @property
    def dimension(self) -> int:
        return self.data["dimension"]

    @property
    def folder(self) -> Path:
        """Folder that relative paths in the design refer to."""
        return self.path.parent if self.path else Path.cwd()

    @property
    def parameters(self) -> dict[str, Parameter]:
        return {
            name: Parameter(
                name, p["value"], p.get("min"), p.get("max"), p.get("design_variable", False)
            )
            for name, p in self.data.get("parameters", {}).items()
        }

    def resolve(self, node: Any) -> Any:
        """Return a copy of ``node`` with each ``{"$param": name}`` replaced by its value."""
        if isinstance(node, dict):
            if set(node) == {"$param"}:
                name = node["$param"]
                try:
                    return self.data.get("parameters", {})[name]["value"]
                except KeyError:
                    raise DesignError([f"parameter '{name}' is not defined"]) from None
            return {key: self.resolve(value) for key, value in node.items()}
        if isinstance(node, list):
            return [self.resolve(value) for value in node]
        return node

    def resolved(self) -> dict[str, Any]:
        """The whole design as plain data, without parameter references."""
        return self.resolve(self.data)

    @property
    def solids(self) -> list[Solid]:
        return [
            Solid(
                s["id"], s["kind"], s.get("file"), s.get("material"), self.resolve(s.get("params", {}))
            )
            for s in self.data["solids"]
        ]

    def solid(self, solid_id: str) -> Solid:
        for solid in self.solids:
            if solid.id == solid_id:
                return solid
        raise KeyError(f"no solid '{solid_id}' in design '{self.name}'")

    @property
    def csg(self) -> str | dict[str, Any]:
        """The Boolean tree. Without one, the design is the union of all its solids."""
        if "csg" in self.data:
            return copy.deepcopy(self.data["csg"])
        ids = [s["id"] for s in self.data["solids"]]
        return ids[0] if len(ids) == 1 else {"op": "union", "args": ids}

    @property
    def regions(self) -> list[Region]:
        return [
            Region(
                r["id"], r["kind"], r["solid"], self.resolve(r["selector"]), self.resolve(r.get("value"))
            )
            for r in self.data.get("regions", [])
        ]

    @property
    def domain(self) -> Domain | None:
        if "domain" not in self.data:
            return None
        d = self.resolve(self.data["domain"])
        return Domain(
            d["origin"],
            d["size"],
            d["elements"],
            d.get("initial_refinement", 0),
            d.get("interface_refinement", 0),
        )

    def mesh_path(self, solid: str | Solid) -> Path:
        """Location of a mesh solid's file, resolved against the design's folder."""
        solid = self.solid(solid) if isinstance(solid, str) else solid
        if solid.file is None:
            raise ValueError(f"solid '{solid.id}' is a {solid.kind} and has no mesh file")
        return self.folder / solid.file

    def set_parameter(self, name: str, value: float) -> None:
        """Change a parameter. The design is left alone if the result would be invalid."""
        if name not in self.data.get("parameters", {}):
            raise KeyError(f"no parameter '{name}' in design '{self.name}'")
        changed = copy.deepcopy(self.data)
        changed["parameters"][name]["value"] = value
        validate_design(changed)
        self.data = changed

    def validate(self, check_files: bool = False) -> None:
        validate_design(self.data, self.folder if check_files else None)

    def save(self, path: str | os.PathLike | None = None) -> Path:
        return save_design(self, path)


@cache
def _schema_text() -> str:
    return Path(__file__).with_name("schema.json").read_text(encoding="utf-8")


def load_schema() -> dict[str, Any]:
    """The JSON Schema of the design file."""
    return json.loads(_schema_text())


@cache
def _validator() -> Draft202012Validator:
    return Draft202012Validator(load_schema())


def _where(path: Any) -> str:
    text = ""
    for part in path:
        text += f"[{part}]" if isinstance(part, int) else f".{part}" if text else str(part)
    return text


def _param_refs(node: Any, path: tuple = ()) -> Iterator[tuple[tuple, str]]:
    if isinstance(node, dict):
        if set(node) == {"$param"}:
            yield path, node["$param"]
            return
        for key, value in node.items():
            yield from _param_refs(value, (*path, key))
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from _param_refs(value, (*path, index))


def _non_finite(node: Any, path: tuple = ()) -> Iterator[tuple]:
    if isinstance(node, float) and not math.isfinite(node):
        yield path
    elif isinstance(node, dict):
        for key, value in node.items():
            yield from _non_finite(value, (*path, key))
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from _non_finite(value, (*path, index))


def _csg_leaves(node: str | dict[str, Any]) -> Iterator[str]:
    if isinstance(node, str):
        yield node
    else:
        for arg in node["args"]:
            yield from _csg_leaves(arg)


def _duplicates(ids: list[str]) -> list[str]:
    return sorted({i for i in ids if ids.count(i) > 1})


def find_problems(data: Any, folder: str | os.PathLike | None = None) -> list[str]:
    """List everything wrong with a design. An empty list means it is valid.

    Mesh files are only looked for when ``folder``, the folder of the design file, is given.
    """
    problems = [
        f"{_where(path)}: numbers must be finite" for path in _non_finite(data)
    ]
    for error in sorted(_validator().iter_errors(data), key=lambda e: _where(e.absolute_path)):
        # For "one of these forms" errors, report the form that came closest.
        error = best_match([error])
        where = _where(error.absolute_path)
        problems.append(f"{where}: {error.message}" if where else error.message)
    if problems:
        return problems  # the checks below rely on the structure being right

    parameters = data.get("parameters", {})
    for name, p in parameters.items():
        low, high = p.get("min", -math.inf), p.get("max", math.inf)
        if low > high:
            problems.append(f"parameters.{name}: min {low} is greater than max {high}")
        elif not low <= p["value"] <= high:
            problems.append(f"parameters.{name}: value {p['value']} is outside {low} to {high}")
        if p.get("design_variable") and not ("min" in p and "max" in p):
            problems.append(f"parameters.{name}: a design variable needs both min and max")
    for path, name in _param_refs(data):
        if name not in parameters:
            problems.append(f"{_where(path)}: parameter '{name}' is not defined")
    if problems:
        return problems

    dimension = data["dimension"]
    plain = Design(data).resolved()
    solid_ids = [s["id"] for s in plain["solids"]]
    for solid_id in _duplicates(solid_ids):
        problems.append(f"solids: id '{solid_id}' is used more than once")
    for index, solid in enumerate(plain["solids"]):
        where = f"solids[{index}] ('{solid['id']}')"
        params = solid.get("params", {})
        for key in REQUIRED_PARAMS.get(solid["kind"], ()):
            if key not in params:
                problems.append(f"{where}: a {solid['kind']} needs '{key}'")
        for key in ("center", "axis", "size"):
            if key in params and len(params[key]) != dimension:
                problems.append(f"{where}: '{key}' needs {dimension} numbers")
        if "axis" in params and not any(params["axis"]):
            problems.append(f"{where}: 'axis' must not be zero")
        lengths = [(k, params[k]) for k in ("radius", "height", "major_radius", "minor_radius") if k in params]
        lengths += [("size", value) for value in params.get("size", [])]
        for key, value in lengths:
            if value <= 0:  # only reachable through a parameter
                problems.append(f"{where}: '{key}' must be positive, not {value}")
        if folder is not None and solid["kind"] == "mesh" and not (Path(folder) / solid["file"]).is_file():
            problems.append(f"{where}: mesh file '{solid['file']}' does not exist")

    if "csg" in plain:
        for solid_id in sorted(set(_csg_leaves(plain["csg"])) - set(solid_ids)):
            problems.append(f"csg: solid '{solid_id}' is not defined")

    regions = plain.get("regions", [])
    for region_id in _duplicates([r["id"] for r in regions]):
        problems.append(f"regions: id '{region_id}' is used more than once")
    for index, region in enumerate(regions):
        where = f"regions[{index}] ('{region['id']}')"
        if region["solid"] not in solid_ids:
            problems.append(f"{where}: solid '{region['solid']}' is not defined")
        for key in ("point", "normal"):
            if key in region["selector"] and len(region["selector"][key]) != dimension:
                problems.append(f"{where}: selector '{key}' needs {dimension} numbers")

    if "domain" in plain:
        for key in ("origin", "size", "elements"):
            if len(plain["domain"][key]) != dimension:
                problems.append(f"domain.{key}: needs {dimension} numbers")
        if any(value <= 0 for value in plain["domain"]["size"]):
            problems.append("domain.size: must be positive")
    return problems


def validate_design(
    data: Any, folder: str | os.PathLike | None = None, source: str = "design"
) -> None:
    """Raise :class:`DesignError` with every problem found. See :func:`find_problems`."""
    problems = find_problems(data, folder)
    if problems:
        raise DesignError(problems, source)


def load_design(path: str | os.PathLike, check_files: bool = False) -> Design:
    path = Path(path)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, UnicodeDecodeError) as error:
        raise DesignError([f"not JSON: {error}"], str(path)) from error
    validate_design(data, path.parent if check_files else None, str(path))
    return Design(data, path)


def save_design(design: Design | dict[str, Any], path: str | os.PathLike | None = None) -> Path:
    """Validate and write a design. An existing file is replaced only once the new one is complete."""
    design = design if isinstance(design, Design) else Design(design)
    path = Path(path) if path is not None else design.path
    if path is None:
        raise ValueError("this design was not loaded from a file, so save needs a path")
    validate_design(design.data, source=str(path))
    text = json.dumps(design.data, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    write_text_atomic(path, text)
    design.path = path
    return path


def write_text_atomic(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    handle, temporary = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            stream.write(text)
        # mkstemp makes the file private; give it the usual permissions instead.
        umask = os.umask(0)
        os.umask(umask)
        os.chmod(temporary, 0o666 & ~umask)
        os.replace(temporary, path)
    except BaseException:
        os.unlink(temporary)
        raise
