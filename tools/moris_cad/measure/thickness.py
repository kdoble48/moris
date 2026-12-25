"""Wall thickness and gap width by casting rays from the surface of a solid.

From each sample point a ray goes straight into the material, and the distance to the opposite
surface is the local thickness. The opposite surface has to face away from the ray, within
`max_angle`. Without that rule, every sharp corner would count as a wall of zero thickness.
Notch bottoms (inward corners) are sampled too, along the average of their face normals, because
the thinnest spot under a V-shaped notch is not opposite to any face sample.
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .design import DesignError
from .properties import normals_and_areas

SAMPLES = 20_000
MAX_ANGLE = 30.0  # degrees


@dataclass
class Chords:
    """Straight lines across a wall, or across a gap, from `start` to `end`."""

    start: np.ndarray
    end: np.ndarray
    length: np.ndarray
    spacing: float  # typical distance between samples


def _surface_samples(triangles, normals, areas, count):
    """Points spread evenly over the faces, plus points next to every triangle corner."""
    # the running total decides which triangles get points, so small ones share them fairly
    total = np.cumsum(areas) / areas.sum() * count
    each = np.diff(np.floor(total + 0.5), prepend=0.0).astype(np.int64)
    owner = np.repeat(np.arange(len(triangles)), each)

    # a low-discrepancy sequence, folded into the triangle, gives the same points on every run
    k = np.arange(1, len(owner) + 1)
    u, v = (0.7548776662466927 * k) % 1.0, (0.5698402909980532 * k) % 1.0
    fold = u + v > 1.0
    u, v = np.where(fold, 1.0 - u, u), np.where(fold, 1.0 - v, v)
    weights = np.column_stack([1.0 - u - v, u, v])
    points = np.einsum("nk,nki->ni", weights, triangles[owner])

    near_corner = 0.998 * np.eye(3) + 0.002 / 3
    corners = np.einsum("ck,nki->nci", near_corner, triangles).reshape(-1, 3)
    return np.concatenate([points, corners]), np.concatenate([normals[owner], np.repeat(normals, 3, axis=0)])


def _notch_samples(vertices, faces, normals, spacing, side):
    """Points and outward directions along edges and at vertices where the surface bends inward."""
    count = len(vertices)
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    owner = np.tile(np.arange(len(faces)), 3)
    key = edges[:, 0] * count + edges[:, 1]
    order = np.argsort(key)
    twin = order[np.searchsorted(key[order], edges[:, 1] * count + edges[:, 0])]
    once = edges[:, 0] < edges[:, 1]
    edges, left, right = edges[once], owner[once], owner[twin][once]

    # the edge is concave if the left normal turns toward the right face
    along = vertices[edges[:, 1]] - vertices[edges[:, 0]]
    length = np.linalg.norm(along, axis=1)
    turn = np.einsum("ni,ni->n", np.cross(normals[left], normals[right]), along) / length
    bent = side * turn < -1e-3
    edges, along, length = edges[bent], along[bent], length[bent]
    direction = normals[left[bent]] + normals[right[bent]]

    each = np.ceil(length / spacing).astype(np.int64)
    index = np.repeat(np.arange(len(edges)), each)
    step = np.arange(len(index)) - np.repeat(np.cumsum(each) - each, each)
    points = [vertices[edges[index, 0]] + ((step + 0.5) / each[index])[:, None] * along[index]]
    directions = [direction[index]]

    # vertex normals, weighted by the angle of each face at the vertex
    vertex_normals = np.zeros_like(vertices)
    for k in range(3):
        corner = vertices[faces[:, k]]
        a, b = vertices[faces[:, (k + 1) % 3]] - corner, vertices[faces[:, (k + 2) % 3]] - corner
        angle = np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum("ni,ni->n", a, b))
        np.add.at(vertex_normals, faces[:, k], angle[:, None] * normals)
    touched = np.unique(edges)
    points.append(vertices[touched])
    directions.append(vertex_normals[touched])

    points, directions = np.concatenate(points), np.concatenate(directions)
    size = np.linalg.norm(directions, axis=1)
    usable = size > 1e-6
    return points[usable], directions[usable] / size[usable, None]


def cast_chords(manifold, samples=SAMPLES, max_angle=MAX_ANGLE, gaps=False):
    """Chords through the material of a solid or, with `gaps`, through the empty space between its walls."""
    if samples < 1:
        raise DesignError("samples must be at least 1")
    mesh = manifold.to_mesh64()
    vertices = np.asarray(mesh.vert_properties)[:, :3]
    faces = np.asarray(mesh.tri_verts).astype(np.int64)
    triangles = vertices[faces]
    normals, areas = normals_and_areas(triangles)
    spacing = float(np.sqrt(areas.sum() / samples))
    side = -1.0 if gaps else 1.0

    solid = areas > 0.0
    points, outward = _surface_samples(triangles[solid], normals[solid], areas[solid], samples)
    notch_points, notch_outward = _notch_samples(vertices, faces, normals, spacing, side)
    points = np.concatenate([points, notch_points])
    directions = -side * np.concatenate([outward, notch_outward])

    size = float(np.linalg.norm(np.ptp(vertices, axis=0)))
    begin = points + 1e-8 * size * directions
    finish = points + 1.01 * size * directions
    aligned = np.cos(np.radians(max_angle))
    kept, ends = [], []
    for k in range(len(points)):
        hits = manifold.ray_cast(begin[k], finish[k])
        # a ray that starts on the wrong side of the surface comes from a sample on a sharp corner
        if hits and hits[0].crossing == -side and side * (np.asarray(hits[0].normal) @ directions[k]) >= aligned:
            kept.append(k)
            ends.append(hits[0].position)
    start, end = points[kept], np.asarray(ends).reshape(-1, 3)
    length = np.linalg.norm(end - start, axis=1)
    # Mesh files hold about 7 digits. Folds at that level are defects of the file and not walls.
    real = length > 1e-6 * size
    return Chords(start[real], end[real], length[real], spacing)


def connected_groups(points, spacing):
    """Group samples that form one connected area. Returns arrays of indices, largest first."""
    if len(points) == 0:
        return []
    # work on a coarse grid of cells, because there can be many samples in each
    cells, owner = np.unique(np.floor(points / (2.0 * spacing)), axis=0, return_inverse=True)
    owner = owner.reshape(-1)
    pairs = cKDTree(cells).query_pairs(1.8, output_type="ndarray")  # cells that share a corner
    links = coo_matrix((np.ones(len(pairs)), pairs.T), shape=(len(cells), len(cells)))
    labels = connected_components(links, directed=False)[1][owner]
    order = np.argsort(labels, kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(labels[order])) + 1)
    return sorted(groups, key=len, reverse=True)


def thinnest_places(chords, count=5, limit=np.inf):
    """The shortest chord of each thin area, thinnest area first.

    An area ends where the wall gets twice as thick as its thinnest spot, or reaches `limit`.
    """
    left = np.flatnonzero(chords.length <= limit)
    middle = 0.5 * (chords.start + chords.end)
    places = []
    while len(left) and len(places) < count:
        length = chords.length[left]
        thinnest = np.argmin(length)
        thin = np.flatnonzero(length <= 2.0 * length[thinnest])
        area = next(g for g in connected_groups(middle[left[thin]], chords.spacing) if thinnest in thin[g])
        area = left[thin[area]]
        # a flat wall is equally thin everywhere, so show its middle and not a corner
        ties = area[chords.length[area] <= length[thinnest] * (1.0 + 1e-6)]
        k = ties[np.argmin(np.linalg.norm(middle[ties] - middle[ties].mean(axis=0), axis=1))]
        places.append(int(k))
        left = np.setdiff1d(left, area)
    return places
