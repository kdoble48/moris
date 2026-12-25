"""Describe CAD faces, find holes, and recognize bodies that are simple primitives.

Everything here works in the unit of the shape (millimetres after reading STEP).
"""

from __future__ import annotations

import math

import numpy as np
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepGProp import BRepGProp
from OCP.BRepTools import BRepTools
from OCP.GeomAbs import (
    GeomAbs_BezierSurface,
    GeomAbs_BSplineSurface,
    GeomAbs_Cone,
    GeomAbs_Cylinder,
    GeomAbs_Plane,
    GeomAbs_Sphere,
    GeomAbs_SurfaceOfExtrusion,
    GeomAbs_SurfaceOfRevolution,
    GeomAbs_Torus,
)
from OCP.gp import gp_Cone, gp_Cylinder, gp_Pln, gp_Pnt, gp_Sphere, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.ShapeAnalysis import ShapeAnalysis_CanonicalRecognition
from OCP.TopAbs import TopAbs_EDGE, TopAbs_IN, TopAbs_REVERSED
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopoDS import TopoDS

SURFACE_NAMES = {
    GeomAbs_Plane: "plane",
    GeomAbs_Cylinder: "cylinder",
    GeomAbs_Cone: "cone",
    GeomAbs_Sphere: "sphere",
    GeomAbs_Torus: "torus",
    GeomAbs_BezierSurface: "bezier",
    GeomAbs_BSplineSurface: "bspline",
    GeomAbs_SurfaceOfRevolution: "revolution",
    GeomAbs_SurfaceOfExtrusion: "extrusion",
}
# Points checked on each edge to find how far a face reaches; odd, so that the middle is included.
EDGE_SAMPLES = 65
FULL_TURN = 2.0 * math.pi
ANGLE_TOL = 1e-6
RELATIVE_TOL = 1e-6
# The default integration of Open CASCADE is off by up to 2e-4 on faces with spline edges.
INTEGRATION_EPS = 1e-8
# A spline surface counts as a plane, cylinder, cone or sphere when it stays this close to one,
# relative to the size of the face. Many CAD systems write exact cylinders as splines.
SPLINE_FIT_TOL = 1e-6


def exact_volume(solid) -> float:
    properties = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, properties, INTEGRATION_EPS)
    return abs(properties.Mass())


def describe_face(face) -> dict:
    """Surface type, dimensions and area of one face. Directions are unit vectors.

    `concave` is true where the material surrounds the axis or center, as in a hole.
    """
    surface = BRepAdaptor_Surface(face)
    u0, u1, v0, v1 = BRepTools.UVBounds_s(face)
    properties = GProp_GProps()
    BRepGProp.SurfaceProperties_s(face, properties, INTEGRATION_EPS)
    kind, form = _elementary_form(face, surface, math.sqrt(properties.Mass()))
    info: dict = {"surface": kind, "area": properties.Mass()}
    if form is None:
        return info

    point, normal = _outward_normal(face, surface, (u0 + u1) / 2, (v0 + v1) / 2)
    if kind == "plane":
        info["point"], info["normal"] = _xyz(properties.CentreOfMass()), normal.tolist()
        return info
    origin = np.array(_xyz(form.Location()))
    if kind == "sphere":
        info |= {"center": origin.tolist(), "radius": form.Radius()}
        info["concave"] = bool(np.dot(normal, point - origin) < 0)
        return info

    axis = _canonical(np.array(_xyz(form.Axis().Direction())))
    radial = (point - origin) - np.dot(point - origin, axis) * axis
    if kind == "torus":
        tube_center = origin + form.MajorRadius() * radial / np.linalg.norm(radial)
        info |= {
            "center": origin.tolist(),
            "axis": axis.tolist(),
            "major_radius": form.MajorRadius(),
            "minor_radius": form.MinorRadius(),
            "concave": bool(np.dot(normal, point - tube_center) < 0),
        }
        return info

    if kind == "cone":
        origin = np.array(_xyz(form.Apex()))
        half = abs(form.SemiAngle())
        info |= {"half_angle_deg": math.degrees(half), "apex": origin.tolist()}
    else:
        info["radius"] = form.Radius()
    low, high = _extent_along(face, origin, axis)
    if kind == "cone":
        info["end_radii"] = [abs(t) * math.tan(half) for t in (low, high)]
    ends = [origin + low * axis, origin + high * axis]
    info |= {
        "axis": axis.tolist(),
        "center": ((ends[0] + ends[1]) / 2).tolist(),
        "height": high - low,
        "ends": [e.tolist() for e in ends],
        "angle_deg": min(360.0, math.degrees(_turn_around(surface, (u0, u1, v0, v1), origin, axis))),
        "concave": bool(np.dot(normal, radial) < 0),
    }
    return info


def _elementary_form(face, surface, size):
    """Surface name and its geometric form, or None as form when it has no simple dimensions."""
    kind = SURFACE_NAMES.get(surface.GetType(), "other")
    native = {
        "plane": surface.Plane,
        "cylinder": surface.Cylinder,
        "cone": surface.Cone,
        "sphere": surface.Sphere,
        "torus": surface.Torus,
    }
    if kind in native:
        return kind, native[kind]()
    fit = ShapeAnalysis_CanonicalRecognition(face)
    # A plane comes first: a flat face also passes as a huge cylinder or sphere.
    for name, form, matches in (
        ("plane", gp_Pln(), fit.IsPlane),
        ("cylinder", gp_Cylinder(), fit.IsCylinder),
        ("cone", gp_Cone(), fit.IsCone),
        ("sphere", gp_Sphere(), fit.IsSphere),
    ):
        fit.ClearStatus()
        if matches(SPLINE_FIT_TOL * size, form):
            return name, form
    return kind, None


def _extent_along(face, origin, axis) -> tuple[float, float]:
    """Range of a cylinder or cone face along its axis. The extremes always lie on its edges."""
    positions = []
    edges = TopExp_Explorer(face, TopAbs_EDGE)
    while edges.More():
        edge = TopoDS.Edge(edges.Current())
        edges.Next()
        if BRep_Tool.Degenerated_s(edge):
            vertex = TopExp.FirstVertex_s(edge)
            positions.append(np.dot(np.array(_xyz(BRep_Tool.Pnt_s(vertex))) - origin, axis))
            continue
        curve = BRepAdaptor_Curve(edge)
        for t in np.linspace(curve.FirstParameter(), curve.LastParameter(), EDGE_SAMPLES):
            positions.append(np.dot(np.array(_xyz(curve.Value(float(t)))) - origin, axis))
    return float(min(positions)), float(max(positions))


def _turn_around(surface, bounds, origin, axis) -> float:
    """Angle that a cylinder or cone face covers around its axis."""
    u0, u1, v0, v1 = bounds
    largest = 0.0
    # Either parameter of a spline surface may run around the axis.
    for start, end in (
        ((u0, (v0 + v1) / 2), (u1, (v0 + v1) / 2)),
        (((u0 + u1) / 2, v0), ((u0 + u1) / 2, v1)),
    ):
        points = [
            _xyz(surface.Value(float(u), float(v)))
            for u, v in zip(np.linspace(start[0], end[0], 65), np.linspace(start[1], end[1], 65))
        ]
        offset = np.array(points) - origin
        radial = offset - np.outer(offset @ axis, axis)
        a, b = radial[:-1], radial[1:]
        turns = np.arctan2(np.cross(a, b) @ axis, np.einsum("ij,ij->i", a, b))
        largest = max(largest, abs(float(turns.sum())))
    return largest


def find_holes(solid, faces: list[dict]) -> list[dict]:
    """Round holes: full turns of concave cylinder, even when a file splits them into halves.

    Partial turns are fillets or slots and are left out. `blind` holes have material across one end.
    """
    groups: list[list[int]] = []
    for index, face in enumerate(faces):
        if face["surface"] != "cylinder" or not face["concave"]:
            continue
        # A face can bridge two groups, so merge every group it touches.
        touching = [g for g in groups if any(_same_bore(faces[i], face) for i in g)]
        merged = [i for g in touching for i in g] + [index]
        groups = [g for g in groups if g not in touching] + [sorted(merged)]

    holes = []
    for group in groups:
        first = faces[group[0]]
        axis, origin = np.array(first["axis"]), np.array(first["ends"][0])
        spans = [[float(np.dot(np.array(e) - origin, axis)) for e in faces[i]["ends"]] for i in group]
        low, high = min(s[0] for s in spans), max(s[1] for s in spans)
        # The turns are weighted by length, because pieces may be stacked along the axis.
        turn = sum(math.radians(faces[i]["angle_deg"]) * (s[1] - s[0]) for i, s in zip(group, spans))
        if turn / (high - low) < FULL_TURN * (1.0 - 1e-6):
            continue
        ends = [origin + low * axis, origin + high * axis]
        closed = [
            _end_is_closed(solid, faces, ends[0], -axis, first["radius"]),
            _end_is_closed(solid, faces, ends[1], axis, first["radius"]),
        ]
        holes.append(
            {
                "faces": group,
                "radius": first["radius"],
                "axis": first["axis"],
                "center": ((ends[0] + ends[1]) / 2).tolist(),
                "depth": high - low,
                "kind": {0: "through", 1: "blind", 2: "enclosed"}[sum(closed)],
            }
        )
    return holes


def _same_bore(a: dict, b: dict) -> bool:
    """Same axis line and radius, and touching along the axis."""
    size = max(a["radius"], a["height"], b["height"])
    if abs(a["radius"] - b["radius"]) > RELATIVE_TOL * a["radius"]:
        return False
    axis = np.array(a["axis"])
    if np.linalg.norm(np.cross(axis, b["axis"])) > ANGLE_TOL:
        return False
    offset = np.array(b["ends"][0]) - np.array(a["ends"][0])
    if np.linalg.norm(offset - np.dot(offset, axis) * axis) > 1e-5 * size:
        return False
    start = float(np.dot(offset, axis))
    return start <= a["height"] + 1e-5 * size and start + b["height"] >= -1e-5 * size


def _end_is_closed(solid, faces, end, outward, radius) -> bool:
    """Whether a bore stops in material, including a drill point or a round bottom."""
    for face in faces:
        if face["surface"] == "sphere" and face["concave"]:
            if np.linalg.norm(np.array(face["center"]) - end) < 1e-5 * radius:
                return True
        if face["surface"] == "cone" and face["concave"]:
            near = [np.linalg.norm(np.array(e) - end) < 1e-5 * radius for e in face["ends"]]
            if any(near) and min(face["end_radii"]) < 1e-5 * radius:
                return bool(np.dot(np.array(face["apex"]) - end, outward) > 0)
    probe = end + 1e-3 * radius * outward
    return BRepClass3d_SolidClassifier(solid, gp_Pnt(*map(float, probe)), 1e-7).State() == TopAbs_IN


def recognize_primitive(faces: list[dict], volume: float) -> dict | None:
    """The body as a solid of the design file, or None when it is not a simple primitive.

    A match must reproduce the exact volume, so a body with a pocket or a chamfer is never replaced.
    """
    kinds = sorted({f["surface"] for f in faces})
    match = None
    if kinds == ["plane"]:
        match = _box(faces)
    elif kinds == ["sphere"]:
        match = _sphere(faces)
    elif kinds == ["torus"]:
        match = _torus(faces)
    elif kinds == ["cylinder", "plane"]:
        match = _cylinder(faces)
    elif kinds == ["cylinder", "sphere"]:
        match = _capsule(faces)
    elif kinds == ["cone", "plane"]:
        match = _cone(faces)
    if match is None or abs(match[1] - volume) > RELATIVE_TOL * volume:
        return None
    return match[0]


def _box(faces):
    # The design file gives a box no orientation, so only boxes along the axes can be offered.
    if len(faces) != 6:
        return None
    low, high = [None] * 3, [None] * 3
    for face in faces:
        normal = np.array(face["normal"])
        i = int(np.argmax(np.abs(normal)))
        if abs(abs(normal[i]) - 1.0) > 1e-12:
            return None
        (high if normal[i] > 0 else low)[i] = face["point"][i]
    if None in low or None in high:
        return None
    size = [b - a for a, b in zip(low, high)]
    center = [(a + b) / 2 for a, b in zip(low, high)]
    return {"kind": "box", "params": {"center": center, "size": size}}, math.prod(size)


def _sphere(faces):
    first = faces[0]
    if not _agree(faces, "center", "radius"):
        return None
    params = {"center": first["center"], "radius": first["radius"]}
    return {"kind": "sphere", "params": params}, 4 / 3 * math.pi * first["radius"] ** 3


def _torus(faces):
    first = faces[0]
    if not _agree(faces, "center", "axis", "major_radius", "minor_radius"):
        return None
    params = {k: first[k] for k in ("center", "axis", "major_radius", "minor_radius")}
    volume = 2 * math.pi**2 * first["major_radius"] * first["minor_radius"] ** 2
    return {"kind": "torus", "params": params}, volume


def _cylinder(faces):
    sides, caps = _split(faces, "cylinder")
    if len(caps) != 2 or not _agree(sides, "center", "axis", "radius", "height"):
        return None
    if not _caps_square(caps, sides[0]["axis"]):
        return None
    params = {k: sides[0][k] for k in ("center", "axis", "radius", "height")}
    return {"kind": "cylinder", "params": params}, math.pi * params["radius"] ** 2 * params["height"]


def _capsule(faces):
    sides, caps = _split(faces, "cylinder")
    if not _agree(sides, "center", "axis", "radius", "height"):
        return None
    side, radius = sides[0], sides[0]["radius"]
    reached = set()
    for cap in caps:
        gaps = [np.linalg.norm(np.subtract(cap["center"], e)) for e in side["ends"]]
        if abs(cap["radius"] - radius) > RELATIVE_TOL * radius or min(gaps) > 1e-6 * radius:
            return None
        reached.add(int(np.argmin(gaps)))
    if reached != {0, 1}:
        return None
    params = {k: side[k] for k in ("center", "axis", "radius")}
    params["height"] = side["height"] + 2 * radius  # the design file counts both round ends
    volume = math.pi * radius**2 * side["height"] + 4 / 3 * math.pi * radius**3
    return {"kind": "capsule", "params": params}, volume


def _cone(faces):
    # A cone in the design file has one radius, so a truncated cone stays a mesh.
    sides, caps = _split(faces, "cone")
    if len(caps) != 1 or not _agree(sides, "center", "axis", "end_radii", "height"):
        return None
    side = sides[0]
    if not _caps_square(caps, side["axis"]) or min(side["end_radii"]) > 1e-6 * max(side["end_radii"]):
        return None
    base = int(np.argmax(side["end_radii"]))
    axis = np.subtract(side["ends"][1 - base], side["ends"][base])
    radius, height = side["end_radii"][base], side["height"]
    params = {
        "center": side["center"],
        "axis": (axis / np.linalg.norm(axis)).tolist(),  # from the base to the tip
        "radius": radius,
        "height": height,
    }
    return {"kind": "cone", "params": params}, math.pi * radius**2 * height / 3


def _split(faces, kind):
    return [f for f in faces if f["surface"] == kind], [f for f in faces if f["surface"] != kind]


def _caps_square(caps, axis) -> bool:
    return all(np.linalg.norm(np.cross(c["normal"], axis)) < ANGLE_TOL for c in caps)


def _agree(faces, *keys) -> bool:
    scale = math.sqrt(sum(f["area"] for f in faces))
    return all(np.allclose(f[k], faces[0][k], rtol=1e-6, atol=1e-7 * scale) for f in faces for k in keys)


def _outward_normal(face, surface, u, v):
    point, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
    surface.D1(u, v, point, du, dv)
    normal = np.cross(_xyz(du), _xyz(dv))
    if face.Orientation() == TopAbs_REVERSED:
        normal = -normal
    return np.array(_xyz(point)), normal / np.linalg.norm(normal)


def _canonical(axis: np.ndarray) -> np.ndarray:
    """One of the two directions of an axis, chosen so that equal axes compare equal."""
    axis = np.where(np.abs(axis) < 1e-15, 0.0, axis)
    largest = int(np.argmax(np.abs(axis) > np.abs(axis).max() - 1e-9))
    return axis if axis[largest] > 0 else -axis + 0.0


def _xyz(p) -> list[float]:
    return [p.X(), p.Y(), p.Z()]
