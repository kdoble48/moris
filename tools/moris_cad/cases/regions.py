"""Turns design regions into Moris side sets plus, where a set is too large, a position mask.

Moris cuts a background grid, so painted faces do not survive as mesh faces. What exists after the cut is one
side set per side of the grid (``SideSet_4_n_p1``) and one per pair of touching phases (``iside_b0_1_b1_0``).
A region that is one whole side of the grid uses that set directly. Faces of a mesh that keeps its sharp edges are
named after their region in the mesh file, and Moris gives them a side set of their own (``iside_b0_1_b1_0_wall``).
Any other region uses the material-void interface, and its load or support is switched off by position outside the
selector.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from itertools import product

from .design import Design, vector
from .errors import CaseError
from .geometry import SOLID, VOID, Geometry, Mesh, Point, identifier, read_mesh, unit

KINDS = ("fixed", "force", "traction", "pressure", "temperature", "heat_flux", "convection")
# What the value of a load is. A total is divided by the area that Moris measures, for every design again.
LOAD_TYPES = {"force": "total force", "traction": "force per area", "pressure": "force per area",
              "heat_flux": "heat per area"}
MAX_TRIANGLES = 2000
# Cosine of the largest angle, 45 degrees, between a selected face and the cut surface that stands for it.
ALIGNED = 0.7071
# Moris keeps mesh edges that are sharper than this angle in degrees (its parameter crisp_edge_angle).
CRISP_ANGLE = 40.0
# Side ordinals of the background grid, by (axis, whether it is the upper side).
SIDES = {(1, False): 1, (0, True): 2, (1, True): 3, (0, False): 4, (2, False): 5, (2, True): 6}


@dataclass(frozen=True)
class Region:
    """A region with the sets it acts on. ``mask`` names a C++ function returning whether a point is inside."""

    id: str
    kind: str
    value: object
    data: dict
    sets: tuple[str, ...]
    mask: str | None
    distance: Callable[[Point], float] | None
    code: str | None
    # Area of the selected faces of a mesh, to compare with what Moris measures.
    area: float | None = None
    # Whether the selected mesh faces end where the cut has edges, so that no part of the next face is included.
    exact: bool = False

    @property
    def key(self) -> str:
        return identifier(self.id)


@dataclass(frozen=True)
class _Selector:
    """A selector as a distance in Python, the same distance as C++ statements, and the C++ test for a surface
    point x with normal n. Flat selectors also compare normals: without that, the strip of the adjoining faces
    within the tolerance would be selected too, and add to the load."""

    distance: Callable[[Point], float]
    code: str
    tolerance: float
    test: str
    data: str = ""
    area: float | None = None
    exact: bool = False
    # All corner points of the selected triangles, for a selection that is made of triangles.
    corners: tuple[Point, ...] = ()


def side_sets(ordinal: int) -> tuple[str, str]:
    """Material on one side of the grid: uncut and cut cells."""
    return f"SideSet_{ordinal}_n_p{SOLID}", f"SideSet_{ordinal}_c_p{SOLID}"


def build_regions(design: Design, geometry: Geometry) -> list[Region]:
    """Resolve every region of the design."""
    regions = [_region(design, geometry, data) for data in design.data.get("regions", [])]
    keys = [region.id for region in regions]
    if len(set(keys)) != len(keys):
        raise CaseError("region ids must be unique")
    return regions


def _region(design: Design, geometry: Geometry, data: dict) -> Region:
    name, kind = data["id"], data["kind"]
    sets = data.get("mesh_set_names")
    if sets:
        names = tuple(sets.split(",")) if isinstance(sets, str) else tuple(sets)
        return Region(name, kind, data.get("value"), data, names, None, None, None)
    selector = data.get("selector") or {}
    make = _SELECTORS.get(selector.get("type"))
    if make is None:
        raise CaseError(f"region {name!r}: selector type {selector.get('type')!r} is not supported")
    found = make(design, data, selector, geometry.crisp_meshes.get(data.get("solid")))
    side = _grid_side(design, selector)
    if selector["type"] == "plane":
        _check_plane_hits_surface(design, geometry, name, selector, side is not None)
    key = identifier(name)
    if selector["type"] == "face_ids" and design.dimension == 2:
        # There is no function that finds lines by position, so Moris has to know them by their name.
        if _near_sides(design, found) or not _name_face(geometry, data, selector, key):
            raise CaseError(f"region {name!r}: a line of an outline can be in one region only, and must be inside the grid. "
                            "This also needs a Moris that has named_faces.")
        exact = _ends_at_sharp_edges(geometry.crisp_meshes[data["solid"]], set(selector["ids"]))
        return Region(name, kind, data.get("value"), data, (f"iside_b0_{SOLID}_b1_{VOID}_{key}",), None, found.distance, None,
                      found.area, exact)
    code = f"""{found.data}real
Distance_{key}( const Matrix< DDRMat >& x )
{{
{found.code}
}}

bool
Inside_{key}( fem::Field_Interpolator_Manager* aFIManager )
{{
    const Matrix< DDRMat > x = aFIManager->get_IG_geometry_interpolator()->valx();
    const Matrix< DDRMat > n = aFIManager->get_IG_geometry_interpolator()->get_normal();

{found.test}
}}"""
    if side is not None:
        return Region(name, kind, data.get("value"), data, side_sets(side), None, found.distance, code)
    names = [f"iside_b0_{SOLID}_b1_{VOID}"] if geometry.level_sets else []
    if selector["type"] != "plane":
        near = [entry for ordinal in _near_sides(design, found) for entry in side_sets(ordinal)]
        if not near and _name_face(geometry, data, selector, key):
            return Region(name, kind, data.get("value"), data, (f"{names[0]}_{key}",), None, found.distance, code, found.area,
                          _ends_at_sharp_edges(geometry.crisp_meshes[data["solid"]], set(selector["ids"])))
        names += near
    if not names:
        raise CaseError(f"region {name!r} is not on the surface: the material fills the whole domain")
    return Region(name, kind, data.get("value"), data, tuple(names), f"Inside_{key}", found.distance, code, found.area,
                  found.exact)


def _name_face(geometry: Geometry, data: dict, selector: dict, key: str) -> bool:
    """Name the selected triangles of a mesh after the region, so that Moris gives them a side set of their own. Not
    possible if another region has one of them already, because a triangle has only one name."""
    solid = data.get("solid")
    if selector["type"] != "face_ids" or not geometry.named_faces or solid not in geometry.crisp_meshes:
        return False
    names = geometry.face_names.setdefault(solid, {})
    if any(index in names for index in selector["ids"]):
        return False
    names.update(dict.fromkeys(selector["ids"], key))
    return True


def _grid_side(design: Design, selector: dict) -> int | None:
    """Ordinal of the grid side that a plane selector covers exactly, if any."""
    if selector["type"] != "plane":
        return None
    normal = unit(vector(selector["normal"], design.dimension, "selector.normal"))
    point = vector(selector["point"], design.dimension, "selector.point")
    for axis, component in enumerate(normal):
        if abs(abs(component) - 1.0) < 1e-9:
            for upper, limit in ((False, design.domain.origin[axis]), (True, design.domain.upper[axis])):
                if abs(point[axis] - limit) <= 1e-6 * design.domain.size[axis]:
                    return SIDES[axis, upper]
    return None


def _near_sides(design: Design, selector: _Selector) -> list[int]:
    """Grid sides that the selector may reach. Triangles show it by their corners. Other selectors are looked at on a sample
    grid, with half a sample step of margin."""
    domain, found = design.domain, []
    steps = 16
    for (axis, upper), ordinal in sorted(SIDES.items(), key=lambda item: item[1]):
        if axis >= design.dimension:
            continue
        if selector.corners:
            limit = (domain.upper if upper else domain.origin)[axis]
            reach = [corner[axis] - limit for corner in selector.corners]
            if min(reach) <= selector.tolerance and max(reach) >= -selector.tolerance:
                found.append(ordinal)
            continue
        ranges = [[domain.upper[i] if upper else domain.origin[i]] if i == axis else
                  [domain.origin[i] + domain.size[i] * k / steps for k in range(steps + 1)]
                  for i in range(design.dimension)]
        margin = math.hypot(*(size / steps / 2 for i, size in enumerate(domain.size) if i != axis))
        if min(map(selector.distance, product(*ranges))) <= selector.tolerance + margin:
            found.append(ordinal)
    return found


def _check_plane_hits_surface(design: Design, geometry: Geometry, name: str, selector: dict, on_grid: bool) -> None:
    """Refuse a plane selector with no material surface in it, which would silently drop a load or support."""
    if any(level_set.value is None for level_set in geometry.level_sets):
        return
    domain, steps = design.domain, 48
    normal = unit(vector(selector["normal"], design.dimension, f"{name}.normal"))
    point = vector(selector["point"], design.dimension, f"{name}.point")
    drop = max(range(design.dimension), key=lambda axis: abs(normal[axis]))
    ranges = [[0.0] if axis == drop else [domain.origin[axis] + domain.size[axis] * (k + 0.5) / steps
                                          for k in range(steps)] for axis in range(design.dimension)]
    offset = 1e-6 * min(domain.size)
    for sample in product(*ranges):
        rest = sum(n * (s - p) for axis, (n, s, p) in enumerate(zip(normal, sample, point)) if axis != drop)
        on_plane = [value if axis != drop else point[drop] - rest / normal[drop] for axis, value in enumerate(sample)]
        if not all(low - offset <= x <= high + offset for low, x, high in zip(domain.origin, on_plane, domain.upper)):
            continue
        sides = [geometry.solid_at(design.csg, tuple(x + sign * offset * n for x, n in zip(on_plane, normal)))
                 for sign in (-1, 1)]
        if any(sides) if on_grid else sides[0] != sides[1]:
            return
    raise CaseError(f"region {name!r}: the plane contains no surface of the material")


# ----------------------------------------------------------------------------------------------------------------
# Selectors


def _tolerance(design: Design, data: dict, selector: dict, followed: bool) -> float:
    """How far from the selected face a point may be. ``followed`` says that the cut lies on the face, up to its edges.

    Otherwise, the cut surface of a mesh is interpolated between grid nodes and is up to about half a cell from the mesh
    near its edges, so there a smaller tolerance would lose part of the load.
    """
    cell = min(design.domain.cell)
    solid = design.solids.get(data.get("solid"), {})
    if solid.get("kind") == "mesh":
        return max(float(selector.get("tol", 0.0)), (0.01 if followed else 0.5) * cell)
    return float(selector.get("tol", 0.1 * cell))


def _follows(mesh: Mesh | None, chosen: set[int]) -> tuple[bool, bool]:
    """Whether the cut lies on the chosen triangles: they are flat, and every bend around them is a sharp edge that
    Moris keeps. The second value says whether they also cover their flat faces completely, so end at sharp edges."""
    if mesh is None or not chosen:
        return False, False
    complete = True
    for used in mesh.edges().values():
        if chosen.isdisjoint(used):
            continue
        angle = _bend(mesh, used)
        if angle < 0.01:
            complete = complete and chosen.issuperset(used)
        elif angle <= CRISP_ANGLE:
            return False, False
    return True, complete


def _bend(mesh: Mesh, triangles: list[int]) -> float:
    """Angle in degrees between the normals of the two triangles at an edge."""
    first, second = (triangle_normal(mesh.corners(index)) for index in triangles)
    return math.degrees(math.acos(max(-1.0, min(1.0, sum(a * b for a, b in zip(first, second))))))


def _ends_at_sharp_edges(mesh: Mesh, chosen: set[int]) -> bool:
    """Whether Moris keeps every edge around the chosen triangles. If so, their side set ends exactly there."""
    return all(chosen.isdisjoint(used) or chosen.issuperset(used) or _bend(mesh, used) > CRISP_ANGLE
               for used in mesh.edges().values())


def _coordinates(values: Point) -> str:
    return ", ".join(repr(value) for value in values)


def _near(data: dict, tolerance: float) -> str:
    return f"Distance_{identifier(data['id'])}( x ) <= {tolerance!r}"


def _plane(design: Design, data: dict, selector: dict, mesh: Mesh | None) -> _Selector:
    normal = unit(vector(selector.get("normal"), design.dimension, f"{data['id']}.normal"))
    level = sum(n * p for n, p in zip(normal, vector(selector.get("point"), design.dimension, f"{data['id']}.point")))
    terms = " + ".join(f"( {n!r} ) * x( {i} )" for i, n in enumerate(normal))
    turned = " + ".join(f"( {n!r} ) * n( {i} )" for i, n in enumerate(normal))
    close = max(float(selector.get("tol", 0.0)), 1e-6 * max(design.domain.size))
    chosen = {index for index in range(len(mesh.triangles) if mesh else 0)
              if all(abs(sum(n * a for n, a in zip(normal, corner)) - level) <= close for corner in mesh.corners(index))}
    tolerance = _tolerance(design, data, selector, _follows(mesh, chosen)[0])
    return _Selector(lambda x: abs(sum(n * a for n, a in zip(normal, x)) - level),
                     f"    return std::abs( {terms} - ( {level!r} ) );", tolerance,
                     f"    return std::abs( {turned} ) > {ALIGNED} && {_near(data, tolerance)};")


def _box(design: Design, data: dict, selector: dict, _: Mesh | None) -> _Selector:
    if "min" in selector and "max" in selector:
        low = vector(selector["min"], design.dimension, f"{data['id']}.min")
        high = vector(selector["max"], design.dimension, f"{data['id']}.max")
    else:
        center = vector(selector.get("center"), design.dimension, f"{data['id']}.center")
        size = vector(selector.get("size"), design.dimension, f"{data['id']}.size")
        low = tuple(c - s / 2 for c, s in zip(center, size))
        high = tuple(c + s / 2 for c, s in zip(center, size))
    if any(a > b for a, b in zip(low, high)):
        raise CaseError(f"region {data['id']!r}: the box is inside out")
    code = f"""    const real tLow[]  = {{ {_coordinates(low)} }};
    const real tHigh[] = {{ {_coordinates(high)} }};

    real tSum = 0.0;
    for ( uint i = 0; i < {design.dimension}; ++i )
    {{
        const real tGap = std::max( {{ tLow[ i ] - x( i ), x( i ) - tHigh[ i ], 0.0 }} );
        tSum += tGap * tGap;
    }}

    return std::sqrt( tSum );"""
    tolerance = float(selector.get("tol", 1e-6 * max(design.domain.size)))
    return _Selector(lambda x: math.hypot(*(max(a - v, v - b, 0.0) for v, a, b in zip(x, low, high))), code,
                     tolerance, f"    return {_near(data, tolerance)};")


def _sphere(design: Design, data: dict, selector: dict, _: Mesh | None) -> _Selector:
    center = vector(selector.get("center"), design.dimension, f"{data['id']}.center")
    radius = float(selector.get("radius", 0.0))
    if radius <= 0:
        raise CaseError(f"region {data['id']!r}: the sphere needs a positive radius")
    squares = " + ".join(f"std::pow( x( {i} ) - ( {c!r} ), 2 )" for i, c in enumerate(center))
    tolerance = float(selector.get("tol", 1e-6 * max(design.domain.size)))
    return _Selector(lambda x: max(math.dist(x, center) - radius, 0.0),
                     f"    return std::max( std::sqrt( {squares} ) - {radius!r}, 0.0 );",
                     tolerance, f"    return {_near(data, tolerance)};")


def _face_ids(design: Design, data: dict, selector: dict, crisp: Mesh | None) -> _Selector:
    solid = design.solids.get(data.get("solid"))
    if solid is None or solid["kind"] != "mesh":
        raise CaseError(f"region {data['id']!r}: face_ids need a mesh solid")
    path = design.folder / solid["file"]
    if not path.is_file():
        raise CaseError(f"solid {solid['id']!r}: mesh file {path} does not exist")
    mesh, ids = crisp or read_mesh(path), selector.get("ids") or []
    if not ids or min(ids) < 0 or max(ids) >= len(mesh.triangles):
        raise CaseError(f"region {data['id']!r}: face_ids must be between 0 and {len(mesh.triangles) - 1}")
    if len(ids) > MAX_TRIANGLES:
        raise CaseError(f"region {data['id']!r} has {len(ids)} faces; the limit is {MAX_TRIANGLES}. "
                        "Use a plane, box or sphere selector.")
    chosen = [mesh.corners(index) for index in ids]
    if design.dimension == 2:
        return _Selector(lambda x: min(line_distance(x, line) for line in chosen), "", 1e-6 * max(design.domain.size), "",
                         area=sum(math.dist(*line) for line in chosen), corners=tuple(corner for line in chosen for corner in line))
    rows = ",\n".join("    { " + _coordinates(tuple(v for corner in triangle for v in corner)) + " }"
                      for triangle in chosen)
    name = f"Triangles_{identifier(data['id'])}"
    code = f"""    real tDistance = MORIS_REAL_MAX;
    for ( const auto& tTriangle : {name} )
    {{
        tDistance = std::min( tDistance, Distance_To_Triangle( x, tTriangle ) );
    }}

    return tDistance;"""
    followed, exact = _follows(crisp, set(ids))
    tolerance = _tolerance(design, data, selector, followed)
    test = f"""    for ( const auto& tTriangle : {name} )
    {{
        if ( Alignment( n, tTriangle ) > {ALIGNED} && Distance_To_Triangle( x, tTriangle ) <= {tolerance!r} )
        {{
            return true;
        }}
    }}

    return false;"""
    return _Selector(lambda x: min(triangle_distance(x, triangle) for triangle in chosen), code, tolerance, test,
                     f"const real {name}[][ 9 ] = {{\n{rows}\n}};\n\n", sum(map(triangle_area, chosen)), exact,
                     tuple(corner for triangle in chosen for corner in triangle))


_SELECTORS = {"plane": _plane, "box": _box, "sphere": _sphere, "face_ids": _face_ids}


def _cross(triangle: tuple[Point, Point, Point]) -> Point:
    a, b = ([q - p for p, q in zip(triangle[0], corner)] for corner in triangle[1:])
    return a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]


def triangle_area(triangle: tuple[Point, Point, Point]) -> float:
    """Area of a triangle."""
    return math.hypot(*_cross(triangle)) / 2


def triangle_normal(triangle: tuple[Point, ...]) -> Point:
    """Unit normal of a triangle, or of a line in 2D, zero for one without area."""
    if len(triangle) == 2:
        (x, y), (to_x, to_y) = triangle
        normal = (to_y - y, x - to_x)
    else:
        normal = _cross(triangle)
    length = math.hypot(*normal)
    return tuple(value / length for value in normal) if length else (0.0, 0.0, 0.0)


def line_distance(x: Point, line: tuple[Point, Point]) -> float:
    """Distance from a point to a line between two points, in any dimension."""
    start, end = line
    edge = tuple(b - a for a, b in zip(start, end))
    length = sum(e * e for e in edge)
    s = min(max(sum((v - a) * e for v, a, e in zip(x, start, edge)) / length, 0.0), 1.0) if length > 0 else 0.0
    return math.dist(x, tuple(a + s * e for a, e in zip(start, edge)))


def triangle_distance(x: Point, triangle: tuple[Point, Point, Point]) -> float:
    """Distance from a point to a triangle. The C++ helper below is the same algorithm."""

    def dot(a, b):
        return sum(p * q for p, q in zip(a, b))

    def minus(a, b):
        return tuple(p - q for p, q in zip(a, b))

    a, b, c = triangle
    ab, ac = minus(b, a), minus(c, a)
    normal = (ab[1] * ac[2] - ab[2] * ac[1], ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0])
    area = dot(normal, normal)
    if area > 0:
        offset = minus(x, a)
        v = dot(normal, (offset[1] * ac[2] - offset[2] * ac[1], offset[2] * ac[0] - offset[0] * ac[2],
                         offset[0] * ac[1] - offset[1] * ac[0])) / area
        w = dot(normal, (ab[1] * offset[2] - ab[2] * offset[1], ab[2] * offset[0] - ab[0] * offset[2],
                         ab[0] * offset[1] - ab[1] * offset[0])) / area
        if v >= 0 and w >= 0 and v + w <= 1:
            return abs(dot(offset, normal)) / math.sqrt(area)
    best = math.inf
    for line in ((a, b), (b, c), (c, a)):
        best = min(best, line_distance(x, line))
    return best


TRIANGLE_CODE = """real
Distance_To_Triangle( const Matrix< DDRMat >& x, const real ( &aTriangle )[ 9 ] )
{
    using Vec = std::array< real, 3 >;

    const auto dot   = []( const Vec& a, const Vec& b ) { return a[ 0 ] * b[ 0 ] + a[ 1 ] * b[ 1 ] + a[ 2 ] * b[ 2 ]; };
    const auto minus = []( const Vec& a, const Vec& b ) { return Vec{ a[ 0 ] - b[ 0 ], a[ 1 ] - b[ 1 ], a[ 2 ] - b[ 2 ] }; };
    const auto cross = []( const Vec& a, const Vec& b ) {
        return Vec{ a[ 1 ] * b[ 2 ] - a[ 2 ] * b[ 1 ], a[ 2 ] * b[ 0 ] - a[ 0 ] * b[ 2 ], a[ 0 ] * b[ 1 ] - a[ 1 ] * b[ 0 ] };
    };

    const Vec  tPoint = { x( 0 ), x( 1 ), x( 2 ) };
    const Vec  tCorners[ 3 ] = {
        { aTriangle[ 0 ], aTriangle[ 1 ], aTriangle[ 2 ] },
        { aTriangle[ 3 ], aTriangle[ 4 ], aTriangle[ 5 ] },
        { aTriangle[ 6 ], aTriangle[ 7 ], aTriangle[ 8 ] }
    };
    const Vec  tAB     = minus( tCorners[ 1 ], tCorners[ 0 ] );
    const Vec  tAC     = minus( tCorners[ 2 ], tCorners[ 0 ] );
    const Vec  tOffset = minus( tPoint, tCorners[ 0 ] );
    const Vec  tNormal = cross( tAB, tAC );
    const real tArea   = dot( tNormal, tNormal );

    // The nearest point is inside the triangle
    if ( tArea > 0.0 )
    {
        const real v = dot( tNormal, cross( tOffset, tAC ) ) / tArea;
        const real w = dot( tNormal, cross( tAB, tOffset ) ) / tArea;
        if ( v >= 0.0 && w >= 0.0 && v + w <= 1.0 )
        {
            return std::abs( dot( tOffset, tNormal ) ) / std::sqrt( tArea );
        }
    }

    // Otherwise it is on an edge
    real tDistance = MORIS_REAL_MAX;
    for ( uint i = 0; i < 3; ++i )
    {
        const Vec  tEdge   = minus( tCorners[ ( i + 1 ) % 3 ], tCorners[ i ] );
        const Vec  tStart  = minus( tPoint, tCorners[ i ] );
        const real tLength = dot( tEdge, tEdge );
        const real s       = tLength > 0.0 ? std::min( std::max( dot( tStart, tEdge ) / tLength, 0.0 ), 1.0 ) : 0.0;
        const Vec  tGap    = minus( tStart, { s * tEdge[ 0 ], s * tEdge[ 1 ], s * tEdge[ 2 ] } );
        tDistance          = std::min( tDistance, std::sqrt( dot( tGap, tGap ) ) );
    }

    return tDistance;
}

real
Alignment( const Matrix< DDRMat >& n, const real ( &aTriangle )[ 9 ] )
{
    const real a[ 3 ] = { aTriangle[ 3 ] - aTriangle[ 0 ], aTriangle[ 4 ] - aTriangle[ 1 ], aTriangle[ 5 ] - aTriangle[ 2 ] };
    const real b[ 3 ] = { aTriangle[ 6 ] - aTriangle[ 0 ], aTriangle[ 7 ] - aTriangle[ 1 ], aTriangle[ 8 ] - aTriangle[ 2 ] };
    const real c[ 3 ] = { a[ 1 ] * b[ 2 ] - a[ 2 ] * b[ 1 ], a[ 2 ] * b[ 0 ] - a[ 0 ] * b[ 2 ], a[ 0 ] * b[ 1 ] - a[ 1 ] * b[ 0 ] };

    const real tLength = std::sqrt( c[ 0 ] * c[ 0 ] + c[ 1 ] * c[ 1 ] + c[ 2 ] * c[ 2 ] );

    return tLength > 0.0 ? std::abs( c[ 0 ] * n( 0 ) + c[ 1 ] * n( 1 ) + c[ 2 ] * n( 2 ) ) / tLength : 0.0;
}"""
