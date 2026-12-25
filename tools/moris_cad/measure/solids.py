"""Turn the solids and the Boolean tree of a design into closed triangle meshes."""

from dataclasses import dataclass

import numpy as np
from manifold3d import Error, Manifold, Mesh64, OpType

from .design import DesignError

SEGMENTS = 128  # straight pieces per full turn of a curved primitive
OPERATIONS = ("union", "intersection", "difference")


@dataclass
class Part:
    """A piece of the final shape made of one material."""

    material: str | None
    manifold: Manifold


# ---------------------------------------------------------------------------------------------
# Triangle helpers


def triangles_of(manifold):
    """Corner coordinates of every triangle, as an (n, 3, 3) array."""
    mesh = manifold.to_mesh64()
    return np.asarray(mesh.vert_properties)[:, :3][np.asarray(mesh.tri_verts).astype(np.int64)]


def bounds_of(manifold):
    """Lower and upper corner of the bounding box."""
    box = np.asarray(manifold.bounding_box())
    return box[:3], box[3:]


def is_solid(manifold):
    return not manifold.is_empty() and manifold.volume() > 0.0


def make_manifold(vertices, faces, name):
    """Build a closed solid, merging vertices that share a position."""
    vertices = np.asarray(vertices, dtype=np.float64)
    faces = np.asarray(faces, dtype=np.int64)
    if len(faces) == 0:
        raise DesignError(f"solid {name!r} has no triangles")

    # merge vertices closer than a tiny fraction of the part size, as STL-like files repeat them
    size = float(np.ptp(vertices, axis=0).max()) or 1.0
    _, first, inverse = np.unique(
        np.round(vertices / (1e-9 * size)), axis=0, return_index=True, return_inverse=True
    )
    faces = inverse.reshape(-1)[faces]
    distinct = (faces[:, 0] != faces[:, 1]) & (faces[:, 1] != faces[:, 2]) & (faces[:, 2] != faces[:, 0])
    faces = faces[distinct]
    vertices = vertices[first]

    # in a closed, consistently oriented mesh each directed edge appears once, with its reverse
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    directed = edges[:, 0] * len(vertices) + edges[:, 1]
    reverse = edges[:, 1] * len(vertices) + edges[:, 0]
    unpaired = ~np.isin(directed, reverse)
    if unpaired.any():
        where = vertices[edges[unpaired][0]].mean(axis=0)
        raise DesignError(
            f"solid {name!r} is not closed or not consistently oriented: "
            f"{int(unpaired.sum())} unmatched edges, one near {np.round(where, 6).tolist()}"
        )

    manifold = Manifold(Mesh64(vertices, faces.astype(np.uint64)))
    if manifold.status() != Error.NoError:
        raise DesignError(f"solid {name!r} is not a valid closed mesh: {manifold.status().name}")
    if manifold.volume() < 0.0:
        raise DesignError(f"solid {name!r} is inside out: its triangles point inward")
    return manifold


def read_obj(path):
    """Read vertices and faces of an OBJ file. Polygons are split into triangle fans."""
    vertices, faces = [], []
    try:
        with open(path, encoding="utf-8") as file:
            for line in file:
                words = line.split()
                if not words:
                    continue
                if words[0] == "v":
                    vertices.append([float(x) for x in words[1:4]])
                elif words[0] == "f":
                    corners = [int(word.split("/")[0]) for word in words[1:]]
                    corners = [c - 1 if c > 0 else len(vertices) + c for c in corners]
                    faces += [[corners[0], b, c] for b, c in zip(corners[1:], corners[2:])]
    except OSError as error:
        raise DesignError(f"cannot read {path}: {error.strerror}") from error
    if not faces or any(len(v) != 3 for v in vertices):
        raise DesignError(f"{path} is not a 3D triangle mesh")
    faces = np.asarray(faces, dtype=np.int64)
    if faces.min() < 0 or faces.max() >= len(vertices):
        raise DesignError(f"{path} has a face that uses a missing vertex")
    return np.asarray(vertices), faces


# ---------------------------------------------------------------------------------------------
# Primitives


def _rotation_to(axis):
    """Rotation matrix that takes the z axis to the given direction."""
    axis = np.asarray(axis, dtype=float)
    length = np.linalg.norm(axis)
    if length == 0.0:
        raise DesignError("an axis must not be zero")
    axis = axis / length
    helper = np.eye(3)[np.argmin(np.abs(axis))]
    x = np.cross(helper, axis)
    x /= np.linalg.norm(x)
    rotation = np.column_stack([x, np.cross(axis, x), axis])
    return np.eye(3) if np.allclose(axis, [0, 0, 1]) else rotation


def _lathe(profile, segments, closed=False):
    """Turn (radius, z) points around z. An open profile runs from the bottom to the top of the axis."""
    angles = 2.0 * np.pi * np.arange(segments) / segments
    vertices, rings = [], []
    for radius, z in profile:
        start = len(vertices)
        if radius <= 0.0:
            vertices.append([0.0, 0.0, z])
            rings.append(np.full(segments, start))
        else:
            vertices += [[radius * np.cos(a), radius * np.sin(a), z] for a in angles]
            rings.append(start + np.arange(segments))
    faces = []
    for lower, upper in zip(rings, rings[1:] + rings[:1] if closed else rings[1:]):
        for a, b, c, d in zip(lower, np.roll(lower, -1), np.roll(upper, -1), upper):
            faces += [[a, b, c], [a, c, d]]
    faces = [f for f in faces if len(set(f)) == 3]
    return np.asarray(vertices), np.asarray(faces)


def _arc(radius, center_z, start, stop, count):
    angles = np.linspace(start, stop, count + 1)
    points = [(radius * np.cos(a), center_z + radius * np.sin(a)) for a in angles]
    # the poles must be exactly on the axis
    return [(0.0 if abs(r) < 1e-12 * radius else r, z) for r, z in points]


def _primitive(solid, domain, segments):
    """Vertices, faces and largest distance between the faceted and the exact surface."""
    kind, params = solid["kind"], solid.get("params", {})

    def positive(name):
        if name not in params:
            raise DesignError(f"solid {solid['id']!r} ({kind}) needs {name!r}")
        value = np.asarray(params[name], dtype=float)
        if np.any(value <= 0.0) or not np.all(np.isfinite(value)):
            raise DesignError(f"solid {solid['id']!r}: {name!r} must be positive")
        return value

    center = np.asarray(params.get("center", [0, 0, 0]), dtype=float)
    rotation = _rotation_to(params.get("axis", [0, 0, 1]))
    sagitta = 1.0 - np.cos(np.pi / segments)  # for radius 1
    quarter = segments // 4
    half_pi = 0.5 * np.pi

    if kind == "plane":
        # a half-space, solid on the side opposite to the normal, cut off at the background grid
        if domain is None:
            raise DesignError(f"solid {solid['id']!r} is an infinite half-space, so the design needs a 'domain'")
        low, high = (np.asarray(corner) for corner in domain)
        cut = Manifold.cube((high - low).tolist()).translate(low.tolist())
        cut = cut.trim_by_plane((-rotation[:, 2]).tolist(), float(-rotation[:, 2] @ center))
        mesh = cut.to_mesh64()
        return np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts).astype(np.int64), 0.0

    if kind == "box":
        mesh = Manifold.cube(positive("size").tolist(), True).to_mesh64()
        vertices, faces = np.asarray(mesh.vert_properties)[:, :3], np.asarray(mesh.tri_verts).astype(np.int64)
        deviation = 0.0
    elif kind == "cylinder":
        r, h = positive("radius"), positive("height") / 2
        vertices, faces = _lathe([(0, -h), (r, -h), (r, h), (0, h)], segments)
        deviation = r * sagitta
    elif kind == "cone":
        # `radius` is the base, on the negative side of the axis, and the apex is on the positive side
        r, h = positive("radius"), positive("height") / 2
        vertices, faces = _lathe([(0, -h), (r, -h), (0, h)], segments)
        deviation = r * sagitta
    elif kind == "capsule":
        # `height` is the full length, including both round ends
        r, h = positive("radius"), positive("height") / 2 - params["radius"]
        if h < 0.0:
            raise DesignError(f"solid {solid['id']!r}: a capsule's height must be at least twice its radius")
        lower, upper = _arc(r, -h, -half_pi, 0, quarter), _arc(r, h, 0, half_pi, quarter)
        vertices, faces = _lathe(lower + (upper if h > 0.0 else upper[1:]), segments)
        deviation = 2 * r * sagitta
    elif kind in ("sphere", "ellipsoid"):
        vertices, faces = _lathe(_arc(1.0, 0.0, -half_pi, half_pi, 2 * quarter), segments)
        scale = np.full(3, positive("radius")) if kind == "sphere" else positive("size") / 2
        vertices = vertices * scale
        deviation = 2 * scale.max() * sagitta
    elif kind == "torus":
        major, minor = positive("major_radius"), positive("minor_radius")
        if minor >= major:
            raise DesignError(f"solid {solid['id']!r}: the torus intersects itself (minor_radius >= major_radius)")
        profile = [(major + r, z) for r, z in _arc(minor, 0.0, 0, 4 * half_pi, segments)[:-1]]
        vertices, faces = _lathe(profile, segments, closed=True)
        deviation = (major + 2 * minor) * sagitta
    else:
        raise DesignError(f"solid {solid['id']!r} has unknown kind {kind!r}")

    return vertices @ rotation.T + center, faces, float(deviation)


# ---------------------------------------------------------------------------------------------


class Shapes:
    """Closed meshes for the solids of a design, and for any Boolean tree of them."""

    def __init__(self, design, segments=SEGMENTS):
        if segments < 8 or segments % 4:
            raise DesignError("segments must be a multiple of 4 and at least 8")
        self.design = design
        self.segments = segments
        self._meshes = {}
        self._manifolds = {}

    def mesh(self, solid_id):
        """Vertices, faces and faceting deviation of one solid, with faces in the order of its file."""
        if solid_id not in self._meshes:
            solid = self.design.solids.get(solid_id)
            if solid is None:
                raise DesignError(f"unknown solid {solid_id!r}, the design has {', '.join(self.design.solids)}")
            if solid["kind"] == "mesh":
                self._meshes[solid_id] = (*read_obj(self.design.folder / solid["file"]), 0.0)
            else:
                self._meshes[solid_id] = _primitive(solid, self.design.domain_bounds, self.segments)
        return self._meshes[solid_id]

    def solid(self, solid_id):
        if solid_id not in self._manifolds:
            vertices, faces, _ = self.mesh(solid_id)
            self._manifolds[solid_id] = make_manifold(vertices, faces, solid_id)
        return self._manifolds[solid_id]

    def _operands(self, node):
        if node.get("op") not in OPERATIONS:
            raise DesignError(f"unknown Boolean operation {node.get('op')!r}, expected one of {', '.join(OPERATIONS)}")
        if not node.get("args"):
            raise DesignError(f"the {node['op']} has no arguments")
        return node["args"]

    def shape(self, node=None):
        """The solid for a solid id or Boolean tree. Without one, the final shape."""
        node = self.design.csg if node is None else node
        if isinstance(node, str):
            return self.solid(node)
        operands = [self.shape(arg) for arg in self._operands(node)]
        operation = {"union": OpType.Add, "intersection": OpType.Intersect, "difference": OpType.Subtract}[node["op"]]
        return Manifold.batch_boolean(operands, operation)

    def parts(self, node=None):
        """Split a shape by material. Where solids overlap in a union, the first one keeps its material."""
        node = self.design.csg if node is None else node
        if isinstance(node, str):
            return [Part(self.design.solids.get(node, {}).get("material"), self.solid(node))]
        args = self._operands(node)
        if node["op"] == "union":
            result, taken = [], None
            for arg in args:
                for part in self.parts(arg):
                    result.append(Part(part.material, part.manifold if taken is None else part.manifold - taken))
                shape = self.shape(arg)
                taken = shape if taken is None else taken + shape
        else:
            others = [self.shape(arg) for arg in args[1:]]
            operation = OpType.Intersect if node["op"] == "intersection" else OpType.Subtract
            result = [
                Part(part.material, Manifold.batch_boolean([part.manifold, *others], operation))
                for part in self.parts(args[0])
            ]
        return [part for part in result if is_solid(part.manifold)]

    def deviation(self, node=None):
        """Largest distance between the faceted surface that is measured and the exact one."""
        node = self.design.csg if node is None else node
        if isinstance(node, str):
            return self.mesh(node)[2]
        return max(self.deviation(arg) for arg in self._operands(node))

    def patch(self, solid_id, selector):
        """Triangles of one solid that a region selector picks, as an (n, 3, 3) array."""
        vertices, faces, _ = self.mesh(solid_id)
        triangles = vertices[faces]
        kind = selector.get("type")
        if kind == "face_ids":
            ids = np.asarray(selector["ids"], dtype=np.int64)
            if len(ids) and (ids.min() < 0 or ids.max() >= len(triangles)):
                raise DesignError(f"solid {solid_id!r} has {len(triangles)} triangles, a face id is out of range")
            chosen = triangles[ids]
        elif kind == "plane":
            normal = np.asarray(selector["normal"], dtype=float)
            normal = normal / np.linalg.norm(normal)
            offset = np.abs((triangles - np.asarray(selector["point"], dtype=float)) @ normal)
            facing = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]) @ normal > 0
            chosen = triangles[(offset <= selector.get("tol", 1e-6)).all(axis=1) & facing]
        elif kind == "box":
            if "min" in selector:
                low, high = np.asarray(selector["min"], float), np.asarray(selector["max"], float)
            else:
                middle, half = np.asarray(selector["center"], float), np.asarray(selector["size"], float) / 2
                low, high = middle - half, middle + half
            chosen = triangles[((triangles >= low) & (triangles <= high)).all(axis=(1, 2))]
        elif kind == "sphere":
            distance = np.linalg.norm(triangles - np.asarray(selector["center"], dtype=float), axis=2)
            chosen = triangles[(distance <= selector["radius"]).all(axis=1)]
        else:
            raise DesignError(f"unknown selector type {kind!r}")
        if len(chosen) == 0:
            raise DesignError(f"the {kind} selector picks no faces of solid {solid_id!r}")
        return chosen
