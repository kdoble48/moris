"""Solids, transforms and the Boolean tree that the feature history produces.

A solid is a primitive in its own frame (z is its axis, the origin its center)
plus a 4x4 matrix. Patterns, mirrors and moves only change the matrix, so a
primitive stays a primitive for Moris wherever the design file can describe it.
"""

import math
from dataclasses import dataclass, field, replace

import numpy as np

# Dimensions of each primitive, in the names and conventions of tools/README.md: a cone
# points from base to tip, and a capsule's height includes both round ends.
PRIMITIVES = {
    "box": (),
    "ellipsoid": (),
    "sphere": ("radius",),
    "cylinder": ("radius", "height"),
    "capsule": ("radius", "height"),
    "cone": ("radius", "height"),
    "torus": ("major_radius", "minor_radius"),
}
SIZED = ("box", "ellipsoid")
AXIAL = ("cylinder", "capsule", "cone", "torus")


# -- transforms ---------------------------------------------------------------

def translation(vector):
    matrix = np.eye(4)
    matrix[:3, 3] = vector
    return matrix


def about(point, linear):
    """A linear map that keeps `point` in place."""
    matrix = np.eye(4)
    matrix[:3, :3] = linear
    matrix[:3, 3] = np.asarray(point, float) - linear @ np.asarray(point, float)
    return matrix


def unit(vector):
    vector = np.asarray(vector, float)
    length = np.linalg.norm(vector)
    if length < 1e-12:
        raise ValueError("a direction cannot be zero")
    return vector / length


def rotation(axis, angle):
    x, y, z = unit(axis)
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + math.sin(angle) * cross + (1 - math.cos(angle)) * cross @ cross


def reflection(normal):
    n = unit(normal)
    return np.eye(3) - 2 * np.outer(n, n)


def frame(axis):
    """A right-handed rotation whose z column is `axis`."""
    z = unit(axis)
    helper = np.eye(3)[(int(np.argmax(np.abs(z))) + 1) % 3]
    x = unit(helper - z * (helper @ z))
    return np.column_stack([x, np.cross(z, x), z])


# -- solids and trees -----------------------------------------------------------

@dataclass(frozen=True, eq=False)
class Solid:
    id: str
    kind: str                                   # a primitive kind, or "extrude"
    dims: dict                                  # sizes in the solid's own frame
    matrix: np.ndarray
    material: str | None = None
    links: dict = field(default_factory=dict)   # design.json parameter -> dimension name

    def moved(self, matrix, new_id):
        scale = abs(np.linalg.det(matrix[:3, :3])) ** (1 / 3)
        # A moved center no longer equals the dimension it was linked to.
        links = {}
        if math.isclose(scale, 1.0, rel_tol=1e-12):
            links = {key: name for key, name in self.links.items()
                     if key[0] not in ("center", "axis", "size")}
        return replace(self, id=new_id, matrix=matrix @ self.matrix, links=links)


@dataclass(frozen=True)
class Node:
    """A Boolean of solids and other nodes."""

    op: str
    args: tuple


def leaves(tree):
    """Every distinct solid of a tree by id, in order of appearance."""
    found = {}

    def walk(item):
        if isinstance(item, Solid):
            found.setdefault(item.id, item)
        else:
            for child in item.args:
                walk(child)

    walk(tree)
    return found


def combine(op, args):
    """Join bodies, flattening nested unions and intersections."""
    flat = []
    for item in args:
        same = isinstance(item, Node) and item.op == op and op != "difference"
        flat.extend(item.args if same else [item])
    return flat[0] if len(flat) == 1 else Node(op, tuple(flat))


def moved(tree, matrix, prefix):
    """A moved copy of a body. New solids are named after `prefix`."""
    single = isinstance(tree, Solid)

    def walk(item):
        if isinstance(item, Solid):
            return item.moved(matrix, prefix if single else f"{prefix}.{item.id}")
        return Node(item.op, tuple(walk(child) for child in item.args))

    return walk(tree)


# -- tessellation ----------------------------------------------------------------

def _revolve(profile, segments):
    """Revolve (radius, z) points about z. Zero radius at either end closes the shape."""
    vertices, rings = [], []
    for radius, z in profile:
        if radius == 0.0:
            rings.append([len(vertices)])
            vertices.append((0.0, 0.0, z))
            continue
        rings.append(list(range(len(vertices), len(vertices) + segments)))
        for step in range(segments):
            angle = 2 * math.pi * step / segments
            vertices.append((radius * math.cos(angle), radius * math.sin(angle), z))
    faces = []
    for low, high in zip(rings, rings[1:]):
        for i in range(segments):
            j = (i + 1) % segments
            if len(low) == 1:
                faces.append([low[0], high[j], high[i]])
            elif len(high) == 1:
                faces.append([low[i], low[j], high[0]])
            else:
                faces.append([low[i], low[j], high[j], high[i]])
    if len(rings[0]) > 1:
        faces.append(rings[0][::-1])
    if len(rings[-1]) > 1:
        faces.append(rings[-1])
    return np.array(vertices), faces


def _arc(radius, center_z, start, stop, steps):
    points = []
    for step in range(steps + 1):
        angle = start + (stop - start) * step / steps
        distance = radius * math.cos(angle)
        points.append((0.0 if abs(distance) < 1e-12 * radius else distance,
                       center_z + radius * math.sin(angle)))
    return points


def _prism(points, height):
    count = len(points)
    vertices = [(x, y, z) for z in (0.0, height) for x, y in points]
    faces = [[i, (i + 1) % count, count + (i + 1) % count, count + i] for i in range(count)]
    faces.append(list(range(count))[::-1])
    faces.append(list(range(count, 2 * count)))
    return np.array(vertices, float), faces


def polygons(solid, segments):
    """Vertices and outward polygon faces in the solid's own frame."""
    d, quarter = solid.dims, max(segments // 4, 2)
    if solid.kind == "box":
        x, y, z = (size / 2 for size in d["size"])
        vertices, faces = _prism([(-x, -y), (x, -y), (x, y), (-x, y)], 2 * z)
        return vertices - [0, 0, z], faces
    if solid.kind == "extrude":
        return _prism(d["profile"], d["height"])
    if solid.kind == "cylinder":
        half = d["height"] / 2
        return _revolve([(d["radius"], -half), (d["radius"], half)], segments)
    if solid.kind == "cone":
        half = d["height"] / 2
        return _revolve([(d["radius"], -half), (0.0, half)], segments)
    if solid.kind == "torus":
        major, minor = d["major_radius"], d["minor_radius"]
        rings = [(major + minor * math.cos(a), minor * math.sin(a))
                 for a in (2 * math.pi * step / segments for step in range(segments))]
        vertices, faces = _revolve([*rings, rings[0]], segments)
        faces = faces[:-2]                      # drop the two caps, then close the ring
        wrap = segments * segments
        return vertices[:wrap], [[index % wrap for index in face] for face in faces]
    if solid.kind == "capsule":
        half = d["height"] / 2 - d["radius"]    # the height includes both round ends
        return _revolve(_arc(d["radius"], -half, -math.pi / 2, 0, quarter)
                        + _arc(d["radius"], half, 0, math.pi / 2, quarter), segments)
    radius = d["radius"] if solid.kind == "sphere" else 0.5
    vertices, faces = _revolve(_arc(radius, 0, -math.pi / 2, math.pi / 2, 2 * quarter), segments)
    return (vertices if solid.kind == "sphere" else vertices * d["size"]), faces


def triangles(solid, segments):
    """World vertices and outward triangles."""
    vertices, faces = polygons(solid, segments)
    result = []
    for face in faces:
        if solid.kind == "extrude" and len(face) > 4:
            import manifold3d

            top = face[0] >= len(vertices) // 2
            outline = vertices[face if top else face[::-1], :2]
            ids = face if top else face[::-1]
            for a, b, c in manifold3d.triangulate([outline]):
                result.append([ids[a], ids[b], ids[c]] if top else [ids[a], ids[c], ids[b]])
        else:
            result.extend([face[0], face[i], face[i + 1]] for i in range(1, len(face) - 1))
    result = np.array(result, dtype=np.uint32)
    if np.linalg.det(solid.matrix[:3, :3]) < 0:
        result = result[:, ::-1]
    return vertices @ solid.matrix[:3, :3].T + solid.matrix[:3, 3], result


# -- design.json --------------------------------------------------------------------

def _clean(vector, size):
    """Remove rounding noise such as 6e-17 left behind by rotations."""
    return [0.0 if abs(v) < 1e-12 * size else float(v) for v in vector]


def describe(solid):
    """The analytic design.json entry of a solid, or None if it must become a mesh."""
    if solid.kind == "extrude":
        return None
    linear = solid.matrix[:3, :3]
    scale = abs(np.linalg.det(linear)) ** (1 / 3)
    turn = linear / scale
    center = solid.matrix[:3, 3]
    reach = max(1e-300, np.abs(center).max(),
                *(scale * np.max(np.abs(value)) for value in solid.dims.values()))
    params = {"center": _clean(center, reach)}
    if solid.kind in SIZED:
        # The contract has no orientation for these, so only right-angle turns fit.
        order = np.abs(turn).round(9)
        if not np.all((order == 0) | (order == 1)):
            return None
        params["size"] = [float(v) for v in order @ solid.dims["size"] * scale]
    else:
        if solid.kind in AXIAL:
            params["axis"] = _clean(turn[:, 2], 1.0)
        params |= {key: float(value * scale) for key, value in solid.dims.items()}
    for (key, index), name in solid.links.items():
        if index is None:
            params[key] = {"$param": name}
        else:
            params[key][index] = {"$param": name}
    return {"kind": solid.kind, "params": params}


def write_obj(path, vertices, faces):
    """Write the plain `v x y z` / `f i j k` dialect that the Moris loader reads."""
    with open(path, "w", encoding="ascii") as file:
        for x, y, z in np.asarray(vertices, float):
            file.write(f"v {x:.12g} {y:.12g} {z:.12g}\n")
        for a, b, c in np.asarray(faces, int) + 1:
            file.write(f"f {a} {b} {c}\n")
