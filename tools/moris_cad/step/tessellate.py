"""Triangulate a solid so that the result is watertight and every triangle knows its face."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepTools import BRepTools
from OCP.OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeMap
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_FORWARD, TopAbs_REVERSED, TopAbs_VERTEX
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS, TopoDS_Face, TopoDS_Shape, TopoDS_Vertex

from .errors import StepError

# Largest distance between a chord and the true surface, as a fraction of the grid size.
CHORD_FRACTION = 0.02
# Largest turn between neighbouring facets. It keeps holes smaller than a cell round.
DEFAULT_ANGLE_DEG = 15.0


def choose_tolerance(grid_size: float) -> float:
    """Chord tolerance for a background grid of element size `grid_size`, in the same unit.

    Moris replaces the surface inside a cell of size h by flat pieces. For a surface of radius R that
    already costs about h^2 / (8 R), so facets much finer than h only slow down the ray casts, which
    visit every facet. Two percent of h stays below that error for every R under about 6 h.
    """
    if not (math.isfinite(grid_size) and grid_size > 0.0):
        raise StepError(f"the grid size must be a positive length, not {grid_size}")
    return CHORD_FRACTION * grid_size


@dataclass
class Mesh:
    vertices: np.ndarray  # (n, 3) float
    triangles: np.ndarray  # (m, 3) int, zero-based, outward orientation
    triangle_face: np.ndarray  # (m,) index into `faces`
    faces: list[TopoDS_Face]

    def volume(self) -> float:
        a, b, c = (self.vertices[self.triangles[:, i]] for i in range(3))
        return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)

    def bad_edges(self) -> int:
        """Number of edges that do not separate exactly two consistently oriented triangles."""
        return count_bad_edges(self.triangles)

    def collapsed_triangles(self) -> int:
        """Triangles with no area left in single precision, which is how Moris reads OBJ files."""
        points = self.vertices.astype(np.float32).astype(float)
        a, b, c = (points[self.triangles[:, i]] for i in range(3))
        double_area = np.linalg.norm(np.cross(b - a, c - a), axis=1)
        longest = np.max([np.linalg.norm(e, axis=1) for e in (b - a, c - b, a - c)], axis=0)
        resolution = np.finfo(np.float32).eps * max(float(np.abs(points).max()), 1e-30)
        return int(np.count_nonzero(double_area <= resolution * longest))


def count_bad_edges(triangles: np.ndarray) -> int:
    """Edges that are open, shared by more than two triangles, or oriented inconsistently."""
    if len(triangles) == 0:
        return 0
    directed = np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]], triangles[:, [2, 0]]])
    forward = directed[:, 0] < directed[:, 1]
    _, inverse = np.unique(np.sort(directed, axis=1), axis=0, return_inverse=True)
    inverse = inverse.ravel()
    uses = np.bincount(inverse)
    forward_uses = np.bincount(inverse, weights=forward)
    return int(np.count_nonzero((uses != 2) | (forward_uses != 1)))


def boundary_faces(solid: TopoDS_Shape) -> list[TopoDS_Face]:
    """Faces that bound the solid, in file order. Their position in this list is the face id."""
    explorer, faces = TopExp_Explorer(solid, TopAbs_FACE), []
    while explorer.More():
        # Any other orientation marks a face inside the solid, which is not part of its boundary.
        if explorer.Current().Orientation() in (TopAbs_FORWARD, TopAbs_REVERSED):
            faces.append(TopoDS.Face(explorer.Current()))
        explorer.Next()
    return faces


def tessellate(solid: TopoDS_Shape, tolerance: float, angle_deg: float = DEFAULT_ANGLE_DEG) -> Mesh:
    """Triangulate `solid` with a chord `tolerance` in the solid's own unit (millimetres).

    Neighbouring faces are joined through the edges they share in the CAD model, not by comparing
    coordinates, so thin gaps and tiny features cannot be welded shut by mistake.
    """
    BRepTools.Clean_s(solid)
    BRepMesh_IncrementalMesh(solid, tolerance, False, math.radians(angle_deg), True)

    edge_map, vertex_map = ShapeMap(), ShapeMap()
    TopExp.MapShapes_s(solid, TopAbs_EDGE, edge_map)
    TopExp.MapShapes_s(solid, TopAbs_VERTEX, vertex_map)

    ids: dict[tuple, int] = {}
    points: list[tuple[float, float, float]] = []
    triangles: list[tuple[int, int, int]] = []
    triangle_face: list[int] = []
    faces = boundary_faces(solid)

    for face_index, face in enumerate(faces):
        location = TopLoc_Location()
        triangulation = BRep_Tool.Triangulation_s(face, location)
        if triangulation is None:
            raise StepError(f"face {face_index} could not be triangulated; try a smaller tolerance")
        keys = _boundary_keys(face, triangulation, location, edge_map, vertex_map)
        transform = location.Transformation()

        local = [0] * (triangulation.NbNodes() + 1)
        for node in range(1, triangulation.NbNodes() + 1):
            key = keys.get(node, ("face", face_index, node))
            if key not in ids:
                point = triangulation.Node(node).Transformed(transform)
                ids[key] = len(points)
                points.append((point.X(), point.Y(), point.Z()))
            local[node] = ids[key]

        # A mirrored placement turns the triangles inside out, just as a reversed face does.
        flip = (face.Orientation() == TopAbs_REVERSED) != transform.IsNegative()
        for i in range(1, triangulation.NbTriangles() + 1):
            a, b, c = (local[n] for n in triangulation.Triangle(i).Get())
            if a == b or b == c or c == a:
                continue  # collapsed at a pole or cone tip
            triangles.append((a, c, b) if flip else (a, b, c))
            triangle_face.append(face_index)

    if not triangles:
        raise StepError("the body has no surface to triangulate")
    vertices, triangle_array = _drop_unused(np.array(points, float), np.array(triangles, np.int64))
    mesh = Mesh(vertices, triangle_array, np.array(triangle_face, np.int64), faces)
    if mesh.volume() < 0.0:
        mesh.triangles = mesh.triangles[:, [0, 2, 1]]
    return mesh


def _boundary_keys(face, triangulation, location, edge_map, vertex_map) -> dict[int, tuple]:
    """Name each boundary node of a face by the CAD edge or vertex it lies on."""
    keys: dict[int, tuple] = {}
    explorer = TopExp_Explorer(face, TopAbs_EDGE)
    while explorer.More():
        edge = TopoDS.Edge(explorer.Current())
        explorer.Next()
        polygon = BRep_Tool.PolygonOnTriangulation_s(edge, triangulation, location)
        if polygon is None:
            continue
        edge_id = edge_map.FindIndex(edge)
        first, last = TopoDS_Vertex(), TopoDS_Vertex()
        TopExp.Vertices_s(edge, first, last, False)
        count = polygon.NbNodes()
        collapsed = BRep_Tool.Degenerated_s(edge)
        for k in range(1, count + 1):
            vertex = first if (k == 1 or collapsed) else last if k == count else None
            if vertex is None or vertex.IsNull():
                keys.setdefault(polygon.Node(k), ("edge", edge_id, k))
            else:
                keys[polygon.Node(k)] = ("vertex", vertex_map.FindIndex(vertex))
    return keys


def _drop_unused(vertices, triangles):
    used, inverse = np.unique(triangles, return_inverse=True)
    return vertices[used], inverse.reshape(triangles.shape)
