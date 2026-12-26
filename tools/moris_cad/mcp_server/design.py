"""Checks a `design.json` file against the moris-cad/1 contract."""

import json
import math
from collections import Counter
from pathlib import Path

from .workspace import Workspace, WorkspaceError

SCHEMA = "moris-cad/1"
MAX_DESIGN_BYTES = 20 * 1024**2
MAX_CSG_DEPTH = 200
MAX_MESSAGES = 50

# Parameters that each kind needs, and what sort of value each one is.
SOLID_PARAMS = {
    "mesh": {},
    "box": {"size": "sizes"},
    "cylinder": {"radius": "length", "height": "length"},
    "capsule": {"radius": "length", "height": "length"},
    "cone": {"radius": "length", "height": "length"},
    "torus": {"major_radius": "length", "minor_radius": "length"},
    "sphere": {"radius": "length"},
    "ellipsoid": {"size": "sizes"},
    "plane": {},
}
# Without these, a solid is at the origin and points along +z.
PLACEMENT = {"center": "vector", "axis": "direction"}
SELECTOR_KEYS = {
    "plane": {"point": "vector", "normal": "direction"},
    "box": {},
    "sphere": {},
    "face_ids": {},
}
REGION_KINDS = {"fixed", "force", "traction"}
CSG_OPS = ("difference", "intersection", "union")


def _is_number(value) -> bool:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:  # an integer too large for a float
        return False


class _Mesh:
    """What the checks need from an OBJ file."""

    def __init__(self, faces: int, low: list[float], high: list[float]):
        self.faces, self.low, self.high = faces, low, high


class _Checker:
    def __init__(self, design: dict, folder: Path, workspace: Workspace):
        self.design, self.folder, self.workspace = design, folder, workspace
        self.errors: list[dict] = []
        self.warnings: list[dict] = []
        self.meshes: dict[str, _Mesh] = {}
        self.parameters: dict[str, float] = {}
        self.dimension = 3

    def error(self, where: str, message: str) -> None:
        self.errors.append({"path": where, "message": message})

    def warn(self, where: str, message: str) -> None:
        self.warnings.append({"path": where, "message": message})

    def objects(self, key: str) -> list[tuple[str, dict]]:
        """The entries of a list of objects, each with its location."""
        value = self.design.get(key, [])
        if not isinstance(value, list):
            self.error(key, "must be a list")
            return []
        entries = []
        for index, item in enumerate(value):
            if isinstance(item, dict):
                entries.append((f"{key}[{index}]", item))
            else:
                self.error(f"{key}[{index}]", "must be an object")
        return entries

    def unique_ids(self, entries: list[tuple[str, dict]]) -> set[str]:
        ids = set()
        for where, item in entries:
            name = item.get("id")
            if not isinstance(name, str) or not name:
                self.error(f"{where}.id", "must be a non-empty string")
            elif name in ids:
                self.error(f"{where}.id", f"{name!r} is used more than once")
            else:
                ids.add(name)
        return ids

    def number(self, where: str, value) -> float | None:
        """A number, or the value of the parameter that `{"$param": name}` names."""
        if isinstance(value, dict) and set(value) == {"$param"}:
            name = value["$param"]
            if not isinstance(name, str) or name not in self.parameters:
                self.error(where, f"refers to an unknown or invalid parameter {name!r}")
                return None
            return self.parameters[name]
        if not _is_number(value):
            self.error(where, "must be a finite number")
            return None
        return float(value)

    def quantity(self, where: str, value, meaning: str) -> list[float] | None:
        """Check a value whose meaning is length, vector, sizes or direction."""
        if meaning == "length":
            number = self.number(where, value)
            if number is None:
                return None
            if number <= 0:
                self.error(where, "must be greater than zero")
                return None
            return [number]

        if not isinstance(value, list) or len(value) != self.dimension:
            self.error(where, f"must be a list of {self.dimension} numbers")
            return None
        numbers = [self.number(f"{where}[{i}]", item) for i, item in enumerate(value)]
        if None in numbers:
            return None
        if meaning == "sizes" and min(numbers) <= 0:
            self.error(where, "every size must be greater than zero")
            return None
        if meaning == "direction" and not any(numbers):
            self.error(where, "must not be the zero vector")
            return None
        return numbers

    def run(self) -> None:
        self.check_header()
        self.check_parameters()
        solids = self.objects("solids")
        ids = self.unique_ids(solids)
        if not solids and "solids" not in {entry["path"] for entry in self.errors}:
            self.error("solids", "the design has no solids")
        for where, solid in solids:
            self.check_solid(where, solid)
        self.check_csg(ids)
        self.check_regions(ids)
        self.check_domain()

    def check_header(self) -> None:
        if self.design.get("schema") != SCHEMA:
            self.error("schema", f"must be {SCHEMA!r}")
        dimension = self.design.get("dimension")
        if isinstance(dimension, int) and dimension in (2, 3):
            self.dimension = dimension
        else:
            self.error("dimension", "must be 2 or 3")
        if not isinstance(self.design.get("units"), str):
            self.error("units", "must be a string such as 'm' or 'mm'")

    def check_parameters(self) -> None:
        parameters = self.design.get("parameters", {})
        if not isinstance(parameters, dict):
            self.error("parameters", "must be an object")
            return
        for name, entry in parameters.items():
            where = f"parameters.{name}"
            if not isinstance(entry, dict) or not _is_number(entry.get("value")):
                self.error(where, "must be an object with a numeric 'value'")
                continue
            value = self.parameters[name] = float(entry["value"])
            bounds = {}
            for key in ("min", "max"):
                if key in entry:
                    if _is_number(entry[key]):
                        bounds[key] = entry[key]
                    else:
                        self.error(f"{where}.{key}", "must be a finite number")
            if value < bounds.get("min", value) or value > bounds.get("max", value):
                self.error(where, f"the value {value:g} is outside its bounds")
            if entry.get("design_variable") and len(bounds) < 2:
                self.error(where, "a design variable needs both 'min' and 'max'")

    def check_solid(self, where: str, solid: dict) -> None:
        kind = solid.get("kind")
        if not isinstance(kind, str) or kind not in SOLID_PARAMS:
            self.error(f"{where}.kind", f"must be one of {', '.join(SOLID_PARAMS)}")
            return
        if kind == "mesh":
            mesh = self.read_mesh(f"{where}.file", solid.get("file"))
            if mesh and isinstance(solid.get("id"), str):
                self.meshes[solid["id"]] = mesh
            return
        params = solid.get("params", {})
        if not isinstance(params, dict):
            self.error(f"{where}.params", "must be an object")
            return
        for name in SOLID_PARAMS[kind]:
            if name not in params:
                self.error(f"{where}.params", f"a {kind} needs {name!r}")
        for name, meaning in (PLACEMENT | SOLID_PARAMS[kind]).items():
            if name in params:
                self.quantity(f"{where}.params.{name}", params[name], meaning)

    def read_mesh(self, where: str, name) -> _Mesh | None:
        if not isinstance(name, str) or not name:
            self.error(where, "a mesh needs a file name")
            return None
        try:
            path = self.workspace.file(str(self.folder / name))
        except WorkspaceError:
            self.error(where, f"{name!r} is not a file inside the workspace")
            return None
        if path.suffix != ".obj":
            self.error(where, "Moris mesh generation reads only .obj files")
            return None
        try:
            return self.parse_obj(where, path)
        except (ValueError, UnicodeDecodeError) as error:
            self.error(where, f"{name}: {error}")
            return None

    def parse_obj(self, where: str, path: Path) -> _Mesh:
        """Read the plain `v x y z` / `f i j k` form that the Moris loader expects."""
        size = self.dimension
        low, high = [math.inf] * size, [-math.inf] * size
        vertices, faces = 0, 0
        largest = 0
        edges: Counter = Counter()
        with path.open(encoding="utf-8") as lines:
            for number, line in enumerate(lines, 1):
                words = line.split()
                if not words or words[0] not in ("v", "f"):
                    continue
                if len(words) != size + 1:
                    raise ValueError(f"line {number}: expected {size} values after {words[0]!r}")
                if words[0] == "v":
                    point = [float(word) for word in words[1:]]
                    if not all(map(math.isfinite, point)):
                        raise ValueError(f"line {number}: a coordinate is not finite")
                    low = list(map(min, low, point))
                    high = list(map(max, high, point))
                    vertices += 1
                else:
                    if not all(word.isdigit() and int(word) > 0 for word in words[1:]):
                        raise ValueError(f"line {number}: the Moris loader needs plain positive indices, such as 'f 1 2 3'")
                    corners = [int(word) for word in words[1:]]
                    largest = max(largest, *corners)
                    faces += 1
                    if size == 3:
                        a, b, c = corners
                        edges.update(((a, b), (b, c), (c, a)))
                    else:
                        edges.update(corners)
        if not vertices or not faces:
            raise ValueError("has no vertices or no faces")
        if largest > vertices:
            raise ValueError(f"a face uses vertex {largest}, but there are only {vertices}")

        if size == 3:
            closed = all(count == 1 and edges.get((b, a)) == 1 for (a, b), count in edges.items())
        else:
            closed = all(count == 2 for count in edges.values())
        if not closed:
            self.warn(where, "the mesh is not closed or its faces are not oriented consistently, so inside and outside are unreliable")
        return _Mesh(faces, low, high)

    def check_csg(self, ids: set[str]) -> None:
        if "csg" not in self.design:
            if len(ids) > 1:
                self.warn("csg", "there are several solids but no 'csg' that combines them")
            return
        used = set()
        stack = [("csg", self.design["csg"], 0)]
        while stack:
            where, node, depth = stack.pop()
            if isinstance(node, str):
                if node in ids:
                    used.add(node)
                else:
                    self.error(where, f"unknown solid {node!r}")
            elif depth > MAX_CSG_DEPTH:
                self.error("csg", f"is nested more than {MAX_CSG_DEPTH} levels deep")
                return
            elif not isinstance(node, dict) or node.get("op") not in CSG_OPS:
                self.error(where, f"must be a solid id or an object whose 'op' is one of {', '.join(CSG_OPS)}")
            elif not isinstance(node.get("args"), list) or not node["args"]:
                self.error(f"{where}.args", "must be a non-empty list")
            else:
                if len(node["args"]) == 1:
                    self.warn(f"{where}.args", f"a {node['op']} with one argument changes nothing")
                stack.extend((f"{where}.args[{i}]", arg, depth + 1) for i, arg in enumerate(node["args"]))
        for name in sorted(ids - used):
            self.warn("csg", f"the solid {name!r} is not used")

    def check_regions(self, ids: set[str]) -> None:
        regions = self.objects("regions")
        self.unique_ids(regions)
        for where, region in regions:
            kind, solid = region.get("kind"), region.get("solid")
            if not isinstance(kind, str) or not kind:
                self.error(f"{where}.kind", "must be a non-empty string")
            elif kind not in REGION_KINDS:
                self.warn(f"{where}.kind", f"{kind!r} is not a kind this check knows")
            if kind in ("force", "traction"):
                self.quantity(f"{where}.value", region.get("value"), "vector")
            if not isinstance(solid, str) or solid not in ids:
                self.error(f"{where}.solid", f"unknown solid {solid!r}")
            self.check_selector(f"{where}.selector", region.get("selector"), solid)
        kinds = {region.get("kind") for _, region in regions if isinstance(region.get("kind"), str)}
        if kinds & {"force", "traction"} and "fixed" not in kinds:
            self.warn("regions", "there is a load but nothing is fixed")

    def check_selector(self, where: str, selector, solid) -> None:
        kind = selector.get("type") if isinstance(selector, dict) else None
        if not isinstance(kind, str) or kind not in SELECTOR_KEYS:
            self.error(where, f"must be an object whose 'type' is one of {', '.join(SELECTOR_KEYS)}")
            return
        for name, meaning in SELECTOR_KEYS[kind].items():
            self.quantity(f"{where}.{name}", selector.get(name), meaning)
        if kind != "face_ids":
            return
        faces = selector.get("ids")
        if not isinstance(faces, list) or not faces or any(type(face) is not int or face < 0 for face in faces):
            self.error(f"{where}.ids", "must be a non-empty list of zero-based face numbers")
        elif isinstance(solid, str) and solid in self.meshes and max(faces) >= self.meshes[solid].faces:
            self.error(f"{where}.ids", f"face {max(faces)} does not exist; {solid!r} has {self.meshes[solid].faces} faces")

    def check_domain(self) -> None:
        domain = self.design.get("domain")
        if domain is None:
            self.warn("domain", "is missing, so a background grid still has to be chosen")
            return
        if not isinstance(domain, dict):
            self.error("domain", "must be an object")
            return
        origin = self.quantity("domain.origin", domain.get("origin"), "vector")
        size = self.quantity("domain.size", domain.get("size"), "sizes")
        elements = domain.get("elements")
        if not isinstance(elements, list) or len(elements) != self.dimension or any(type(n) is not int or n < 1 for n in elements):
            self.error("domain.elements", f"must be a list of {self.dimension} positive whole numbers")
        for name in ("initial_refinement", "interface_refinement"):
            level = domain.get(name, 0)
            if type(level) is not int or level < 0:
                self.error(f"domain.{name}", "must be a whole number, zero or greater")
        if origin and size:
            for name, mesh in self.meshes.items():
                if any(low < start or high > start + length for low, high, start, length in zip(mesh.low, mesh.high, origin, size)):
                    self.warn("domain", f"the mesh {name!r} reaches outside the background grid")

    def summary(self) -> dict:
        solids = self.design.get("solids")
        return {
            "name": self.design.get("name"),
            "units": self.design.get("units"),
            "dimension": self.design.get("dimension"),
            "solids": len(solids) if isinstance(solids, list) else 0,
            "meshes": {name: {"faces": m.faces, "min": m.low, "max": m.high} for name, m in self.meshes.items()},
            "design_variables": sorted(
                name for name in self.parameters if self.design["parameters"][name].get("design_variable")
            ),
        }


def validate_design(path: Path, workspace: Workspace) -> dict:
    """Check the design at `path`, which must already be inside the workspace."""

    def rejected(message: str) -> dict:
        return {"valid": False, "errors": [{"path": "", "message": message}], "warnings": [], "summary": {}}

    if path.stat().st_size > MAX_DESIGN_BYTES:
        return rejected(f"the file is larger than {MAX_DESIGN_BYTES} bytes")
    try:
        design = json.loads(path.read_text(encoding="utf-8"))
    except (ValueError, RecursionError) as error:
        return rejected(f"not valid JSON: {error}")
    if not isinstance(design, dict):
        return rejected("must hold a JSON object")

    checker = _Checker(design, path.parent, workspace)
    checker.run()
    return {
        "valid": not checker.errors,
        "error_count": len(checker.errors),
        "errors": checker.errors[:MAX_MESSAGES],
        "warnings": checker.warnings[:MAX_MESSAGES],
        "summary": checker.summary(),
    }
