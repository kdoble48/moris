"""Turns solids and the CSG tree into Moris level-set geometries and a phase table.

Moris numbers phases by the signs of all level sets: geometry 0 is the most significant bit and a bit is 1
where that level set is positive, which is outside. A box therefore becomes one plane per face, which keeps
its edges sharp, and the phase table says which sign combinations are material.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, field
from itertools import product
from pathlib import Path

from .design import Design, vector
from .errors import CaseError
from .model import Case, Enum, Vec

VOID, SOLID, REMOVED = 0, 1, 2
MAX_GEOMETRIES = 14
SURFACE_MESH = "SURFACE_MESH"

Point = tuple[float, ...]


@dataclass(frozen=True)
class LevelSet:
    """One Moris geometry. ``value`` evaluates the same field in Python, or is None for a mesh."""

    name: str
    field_type: str
    parameters: dict[str, object]
    value: Callable[[Point], float] | None
    code: str | None = None


@dataclass(frozen=True)
class Mesh:
    """A triangle mesh as it is in the OBJ file."""

    vertices: list[Point]
    triangles: list[tuple[int, int, int]]

    def corners(self, index: int) -> tuple[Point, Point, Point]:
        """The corner points of one triangle."""
        return tuple(self.vertices[vertex] for vertex in self.triangles[index])

    def edges(self) -> dict[tuple[int, int], list[int]]:
        """The triangles at every edge."""
        found: dict[tuple[int, int], list[int]] = {}
        for index, (a, b, c) in enumerate(self.triangles):
            for edge in ((a, b), (b, c), (c, a)):
                found.setdefault((min(edge), max(edge)), []).append(index)
        return found


@dataclass
class Geometry:
    """All level sets, and for each solid which sign of which level set is inside it."""

    level_sets: list[LevelSet] = field(default_factory=list)
    # Solid id -> (level set index, whether the solid is on its negative side).
    halves: dict[str, list[tuple[int, bool]]] = field(default_factory=dict)
    # Whether meshes keep their sharp edges: the surface itself is cut, not its signed distance between grid nodes.
    crisp_edges: bool = False
    # Solid id -> its mesh, for the meshes that keep their sharp edges.
    crisp_meshes: dict[str, Mesh] = field(default_factory=dict)
    # Whether Moris can make a side set for every named face of a mesh.
    named_faces: bool = False
    # Solid id -> name of the face that a triangle belongs to, by triangle index.
    face_names: dict[str, dict[int, str]] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    files: dict[str, str] = field(default_factory=dict)
    contents: dict[str, str] = field(default_factory=dict)
    sources: list[str] = field(default_factory=list)

    def inside(self, node: str | dict, positive: tuple[bool, ...]) -> bool:
        """Evaluate a CSG node for one combination of level-set signs."""
        if isinstance(node, str):
            return all(positive[index] != negative_side for index, negative_side in self.halves[node])
        results = [self.inside(argument, positive) for argument in node["args"]]
        if node["op"] == "union":
            return any(results)
        if node["op"] == "intersection":
            return all(results)
        return results[0] and not any(results[1:])

    def solid_at(self, node: str | dict, point: Point) -> bool:
        """Whether ``point`` is in the material. Needs a level set that Python can evaluate."""
        return self.inside(node, tuple(level_set.value(point) > 0 for level_set in self.level_sets))


def build_geometry(design: Design, crisp_edges: bool = False, named_faces: bool = False) -> Geometry:
    """Create the level sets for every solid the CSG tree uses. ``crisp_edges`` keeps the sharp edges of meshes, and
    ``named_faces`` lets regions on them have side sets of their own."""
    geometry = Geometry(crisp_edges=crisp_edges, named_faces=named_faces)
    solids = design.solids
    for solid_id in _used_solids(design.csg, solids):
        solid = solids[solid_id]
        make = _SOLIDS.get(solid["kind"])
        if make is None:
            raise CaseError(f"solid {solid_id!r}: kind {solid['kind']!r} is not supported")
        geometry.halves[solid_id] = [_add(geometry, level_set) for level_set in make(design, solid, geometry)
                                     if not _covers_domain(design, level_set)]
    if len(geometry.level_sets) > MAX_GEOMETRIES:
        raise CaseError(f"the design needs {len(geometry.level_sets)} level sets, and the phase table grows as 2^n; "
                        f"the limit is {MAX_GEOMETRIES}. Merge solids into one mesh.")
    return geometry


def name_faces(geometry: Geometry) -> None:
    """Write the face names that the regions gave to triangles into the meshes, as groups, and switch them on in Moris."""
    for level_set in geometry.level_sets:
        names = geometry.face_names.get(level_set.name)
        if level_set.field_type != SURFACE_MESH or not names:
            continue
        name = f"{identifier(level_set.name)}.obj"
        lines, index, current = [], 0, None
        for line in Path(geometry.files.pop(name)).read_text(encoding="utf-8", errors="replace").splitlines():
            words = line.split()
            if words[:1] == ["g"]:
                continue
            if words[:1] == ["f"]:
                if names.get(index) != current:
                    current = names.get(index)
                    lines.append(f"g {current}" if current else "g")
                index += 1
            lines.append(line)
        # Not under the name of the mesh, because the case can be built in the folder that holds it.
        name = f"{identifier(level_set.name)}_named_faces.obj"
        geometry.contents[name] = "\n".join(lines) + "\n"
        level_set.parameters["file_path"] = f"./{name}"
        level_set.parameters["named_faces"] = True


def phase_table(geometry: Geometry, csg: str | dict) -> list[int]:
    """Phase of every sign combination, in the order Moris indexes them."""
    return [SOLID if geometry.inside(csg, signs) else VOID
            for signs in product((False, True), repeat=len(geometry.level_sets))]


def _used_solids(node: str | dict, solids: dict[str, dict]) -> list[str]:
    if isinstance(node, str):
        if node not in solids:
            raise CaseError(f"csg refers to unknown solid {node!r}")
        return [node]
    if node.get("op") not in ("union", "intersection", "difference") or not node.get("args"):
        raise CaseError("a csg node needs op union, intersection or difference, and args")
    found = [solid for argument in node["args"] for solid in _used_solids(argument, solids)]
    return list(dict.fromkeys(found))


def add_geometries(case: Case, geometry: Geometry, refinement: int) -> None:
    """Write the level sets and their functions into ``case``."""
    for level_set in geometry.level_sets:
        parameters = dict(level_set.parameters)
        if refinement:
            parameters.update(number_of_refinements=Vec("uint", (refinement,)), refinement_mesh_index=Vec("uint", (0,)))
        if level_set.field_type == SURFACE_MESH:
            # Not a field, so it has a parameter list of its own, without a type and a name.
            case.add("GEN", "GEOMETRIES", **parameters)
        else:
            case.add("GEN", "GEOMETRIES", type=Enum("gen::Field_Type", level_set.field_type), name=level_set.name,
                     **parameters)
        if level_set.code:
            case.functions.append(level_set.code)
    case.files.update(geometry.files)
    case.contents.update(geometry.contents)
    case.sources.extend(geometry.sources)


# ----------------------------------------------------------------------------------------------------------------
# Solids


def _add(geometry: Geometry, level_set: LevelSet) -> tuple[int, bool]:
    """Index and inside sign of ``level_set``, reusing a plane that is already there from either side.

    Two level sets with the same zero contour would make Moris intersect every edge twice at one point.
    """
    for index, other in enumerate(geometry.level_sets):
        if level_set.field_type in ("PLANE", "LINE") and other.field_type == level_set.field_type:
            side = _same_plane(level_set.parameters, other.parameters)
            if side:
                return index, side > 0
    geometry.level_sets.append(level_set)
    return len(geometry.level_sets) - 1, True


def _plane_data(parameters: dict) -> tuple[Point, Point]:
    axes = [axis for axis in "xyz" if f"center_{axis}" in parameters]
    return tuple(parameters[f"center_{a}"] for a in axes), tuple(parameters[f"normal_{a}"] for a in axes)


def _same_plane(first: dict, second: dict) -> int:
    """1 for the same plane, -1 for the same plane facing the other way, 0 otherwise."""
    (center_a, normal_a), (center_b, normal_b) = _plane_data(first), _plane_data(second)
    cosine = sum(a * b for a, b in zip(normal_a, normal_b))
    gap = sum(n * (a - b) for n, a, b in zip(normal_a, center_a, center_b))
    scale = 1.0 + max(map(abs, center_a + center_b))
    if abs(abs(cosine) - 1.0) > 1e-12 or abs(gap) > 1e-9 * scale:
        return 0
    return 1 if cosine > 0 else -1


def _covers_domain(design: Design, level_set: LevelSet) -> bool:
    """Whether a plane keeps the whole domain, so that it cuts nothing."""
    if level_set.field_type not in ("PLANE", "LINE"):
        return False
    domain = design.domain
    corners = product(*zip(domain.origin, domain.upper))
    return max(level_set.value(corner) for corner in corners) <= 1e-9 * max(domain.size)


def plane(name: str, center: Point, normal: Point) -> LevelSet:
    """The half space behind ``normal``."""
    axes = "xyz"[: len(center)]
    parameters = {f"center_{a}": value for a, value in zip(axes, center)}
    parameters.update({f"normal_{a}": value for a, value in zip(axes, normal)})
    return LevelSet(name, "PLANE" if len(center) == 3 else "LINE", parameters,
                    lambda x: sum(n * (a - c) for n, a, c in zip(normal, x, center)))


def _params(solid: dict, *names: str) -> list:
    params = solid.get("params") or {}
    if "rotation" in params:
        raise CaseError(f"solid {solid['id']!r}: rotation is not supported; export it as a mesh")
    missing = [name for name in names if name not in params]
    if missing:
        raise CaseError(f"solid {solid['id']!r} ({solid['kind']}) needs {', '.join(missing)}")
    return [params[name] for name in names]


def _center(design: Design, solid: dict) -> Point:
    return vector(_params(solid, "center")[0], design.dimension, f"{solid['id']}.center")


def _length(solid: dict, name: str) -> float:
    value = float(_params(solid, name)[0])
    if value <= 0:
        raise CaseError(f"solid {solid['id']!r}: {name} must be positive")
    return value


def _axis(solid: dict) -> Point:
    return unit(vector((solid.get("params") or {}).get("axis", [0, 0, 1]), 3, f"{solid['id']}.axis"))


def unit(direction: Point) -> Point:
    """``direction`` scaled to length one."""
    length = math.hypot(*direction)
    if length == 0:
        raise CaseError("a direction must not be zero")
    return tuple(value / length for value in direction)


def _box(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    center = _center(design, solid)
    size = vector(_params(solid, "size")[0], design.dimension, f"{solid['id']}.size")
    if min(size) <= 0:
        raise CaseError(f"solid {solid['id']!r}: size must be positive")
    faces = []
    for axis, sign in product(range(design.dimension), (-1.0, 1.0)):
        point = tuple(c + (sign * size[axis] / 2 if i == axis else 0.0) for i, c in enumerate(center))
        normal = tuple(sign if i == axis else 0.0 for i in range(design.dimension))
        faces.append(plane(f"{solid['id']}_{'xyz'[axis]}{'-' if sign < 0 else '+'}", point, normal))
    return faces


def _plane_solid(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    axis = (solid.get("params") or {}).get("axis", [0, 0, 1] if design.dimension == 3 else [0, 1])
    normal = unit(vector(axis, design.dimension, f"{solid['id']}.axis"))
    return [plane(solid["id"], _center(design, solid), normal)]


def _sphere(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    center, radius = _center(design, solid), _length(solid, "radius")
    parameters = {f"center_{a}": value for a, value in zip("xyz", center)}
    return [LevelSet(solid["id"], "SPHERE" if design.dimension == 3 else "CIRCLE", {**parameters, "radius": radius},
                     lambda x: math.dist(x, center) - radius)]


def _ellipsoid(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    center = _center(design, solid)
    size = vector(_params(solid, "size")[0], design.dimension, f"{solid['id']}.size")
    if min(size) <= 0:
        raise CaseError(f"solid {solid['id']!r}: size must be positive")
    parameters = {f"center_{a}": value for a, value in zip("xyz", center)}
    parameters.update({f"semidiameter_{a}": value / 2 for a, value in zip("xyz", size)}, exponent=2.0)
    return [LevelSet(solid["id"], "SUPERELLIPSOID" if design.dimension == 3 else "SUPERELLIPSE", parameters,
                     lambda x: math.hypot(*(2 * (a - c) / s for a, c, s in zip(x, center, size))) - 1.0)]


def _cylinder(design: Design, solid: dict, geometry: Geometry) -> list[LevelSet]:
    if design.dimension == 2:
        return _sphere(design, solid, geometry)
    center, axis = _center(design, solid), _axis(solid)
    radius, height = _length(solid, "radius"), _length(solid, "height")
    side = _axial(solid["id"], center, axis, f"r - {radius!r}", lambda r, t: r - radius)
    return [side, *_caps(solid["id"], center, axis, height)]


def _cone(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    """Base at center - height/2 along the axis, tip at center + height/2."""
    _three_dimensional(design, solid)
    center, axis = _center(design, solid), _axis(solid)
    radius, height = _length(solid, "radius"), _length(solid, "height")
    slant = math.hypot(radius, height)
    code = f"( {height!r} * r - {radius!r} * ( {height / 2!r} - t ) ) / {slant!r}"
    side = _axial(solid["id"], center, axis, code, lambda r, t: (height * r - radius * (height / 2 - t)) / slant)
    return [side, _caps(solid["id"], center, axis, height)[0]]


def _capsule(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    """``height`` is the full length, end to end."""
    _three_dimensional(design, solid)
    radius = _length(solid, "radius")
    half = max(_length(solid, "height") / 2 - radius, 0.0)
    code = f"std::hypot( r, std::max( std::abs( t ) - {half!r}, 0.0 ) ) - {radius!r}"
    return [_axial(solid["id"], _center(design, solid), _axis(solid), code,
                   lambda r, t: math.hypot(r, max(abs(t) - half, 0.0)) - radius)]


def _torus(design: Design, solid: dict, _: Geometry) -> list[LevelSet]:
    _three_dimensional(design, solid)
    major, minor = _length(solid, "major_radius"), _length(solid, "minor_radius")
    code = f"std::hypot( r - {major!r}, t ) - {minor!r}"
    return [_axial(solid["id"], _center(design, solid), _axis(solid), code,
                   lambda r, t: math.hypot(r - major, t) - minor)]


def _mesh(design: Design, solid: dict, geometry: Geometry) -> list[LevelSet]:
    _three_dimensional(design, solid)
    path = design.folder / solid.get("file", "")
    if not path.is_file():
        raise CaseError(f"solid {solid['id']!r}: mesh file {path} does not exist")
    if path.suffix.lower() != ".obj":
        raise CaseError(f"solid {solid['id']!r}: Moris reads OBJ meshes, not {path.suffix or 'files without a suffix'}")
    name = f"{identifier(solid['id'])}.obj"
    geometry.files[name] = str(path)
    geometry.sources.append(str(path))
    if geometry.crisp_edges and _keep_edges(geometry, solid["id"], path):
        return [LevelSet(solid["id"], SURFACE_MESH, {"file_path": f"./{name}", "crisp_edges": True}, None)]
    parameters = {"sdf_object_path": f"./{name}", "sdf_object_offset": Vec("real", (0.0, 0.0, 0.0))}
    return [LevelSet(solid["id"], "SIGNED_DISTANCE_OBJECT", parameters, None)]


def _keep_edges(geometry: Geometry, solid: str, path: Path) -> bool:
    """Whether Moris can keep the sharp edges of this mesh. It ignores edges without exactly two triangles."""
    try:
        mesh = read_mesh(path)
        problem = None if all(len(used) == 2 for used in mesh.edges().values()) else "is not closed"
    except CaseError:
        problem = "has faces that are not triangles"
    if problem:
        geometry.warnings.append(f"the mesh of solid {solid!r} {problem}, so its sharp edges are rounded off")
        return False
    geometry.crisp_meshes[solid] = mesh
    return True


def _three_dimensional(design: Design, solid: dict) -> None:
    if design.dimension != 3:
        raise CaseError(f"solid {solid['id']!r}: a {solid['kind']} needs a 3D design")


def _caps(name: str, center: Point, axis: Point, height: float) -> list[LevelSet]:
    ends = []
    for sign, label in ((-1.0, "bottom"), (1.0, "top")):
        point = tuple(c + sign * height / 2 * a for c, a in zip(center, axis))
        ends.append(plane(f"{name}_{label}", point, tuple(sign * a for a in axis)))
    return ends


def _axial(name: str, center: Point, axis: Point, code: str, value: Callable[[float, float], float]) -> LevelSet:
    """A body of revolution: ``value(r, t)`` with radius r from the axis and position t along it."""

    def evaluate(x: Point) -> float:
        offset = [a - c for a, c in zip(x, center)]
        t = sum(o * a for o, a in zip(offset, axis))
        r = math.sqrt(max(sum(o * o for o in offset) - t * t, 0.0))
        return value(r, t)

    function = f"Field_{identifier(name)}"
    offsets = ", ".join(f"aCoordinates( {i} ) - ( {c!r} )" for i, c in enumerate(center))
    body = f"""real
{function}(
        const Matrix< DDRMat >& aCoordinates,
        const Vector< real >&   aGeometryParameters )
{{
    const real d[ 3 ] = {{ {offsets} }};
    const real a[ 3 ] = {{ {", ".join(map(repr, axis))} }};
    const real t      = d[ 0 ] * a[ 0 ] + d[ 1 ] * a[ 1 ] + d[ 2 ] * a[ 2 ];
    const real r      = std::sqrt( std::max( d[ 0 ] * d[ 0 ] + d[ 1 ] * d[ 1 ] + d[ 2 ] * d[ 2 ] - t * t, 0.0 ) );

    return Nonzero( {code} );
}}"""
    return LevelSet(name, "USER_DEFINED", {"field_function_name": function}, evaluate, body)


def identifier(name: str) -> str:
    """``name`` as a C++ identifier, still unique for different names."""
    clean = "".join(c if c.isascii() and c.isalnum() else "_" for c in name)
    return clean if clean == name else f"{clean}_{sum(ord(c) * 31**i for i, c in enumerate(name)) % 16**6:06x}"


_SOLIDS = {"box": _box, "plane": _plane_solid, "sphere": _sphere, "ellipsoid": _ellipsoid, "cylinder": _cylinder,
           "cone": _cone, "capsule": _capsule, "torus": _torus, "mesh": _mesh}


def read_mesh(path: Path) -> Mesh:
    """The triangles of an OBJ file, in file order, so that an index matches ``face_ids``."""
    vertices: list[Point] = []
    triangles = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        words = line.split()
        if words[:1] == ["v"]:
            vertices.append(tuple(float(word) for word in words[1:4]))
        elif words[:1] == ["f"]:
            if len(words) != 4:
                raise CaseError(f"{path}: face_ids need a triangle mesh")
            corners = [int(word.split("/")[0]) for word in words[1:]]
            triangles.append(tuple(c - 1 if c > 0 else len(vertices) + c for c in corners))
    return Mesh(vertices, triangles)
