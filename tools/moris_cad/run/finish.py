"""Turns the last design of an optimization into a solid part: smooth free faces, exact CAD faces, and a check of its walls."""

from __future__ import annotations

import json
from pathlib import Path

import manifold3d
import numpy as np
import trimesh
from scipy import ndimage
from scipy.spatial import cKDTree

from moris_cad.reconstruct.export import write_3mf, write_obj, write_stl
from moris_cad.reconstruct.surface import Surface

from .solids import cad_part

SHAPE_ID = "optimized_shape"
# Grid points per cell, for the distances that the shape is built from.
_FINE = 4
# The smoothing takes out the facets of the cut cells, in cells.
_SMOOTHING = 0.35
# Distances are measured to points on the surface that are this close to each other, up to this far away, in cells.
_DENSE, _REACH = 0.15, 2.5
# A face of the shape within _APART cells of the CAD surface is that CAD face. Below _BELOW cells, a point is surely under it. The cut
# cells leave the round faces up to a tenth of a cell off.
_APART, _BELOW = 0.15, 0.2
# Loose bits smaller than this many cells are dropped. Larger ones are reported.
_SPECK = 1.0
# Points on the surface where the thickness of the wall is measured.
_SAMPLES = 20000


def finish(raw: Surface, design_file: Path, out: Path, skin: float) -> dict:
    """Grow the surface ``raw`` by ``skin``, smooth it, and cut it with the CAD part of ``design_file``.

    Writes STL, OBJ and 3MF files and a design file to ``out``. In the design file, the part is the overlap of the CAD solids and the
    new shape, so the loaded and held faces are still those of the CAD file. The result has the path of the ``design``, the ``files``, the
    ``volume``, the number of ``pieces``, ``neck``, the width in cells of the narrowest place that holds the part together, and
    ``thin``, the share of the surface with a wall of less than a cell behind it.
    """
    design = json.loads(design_file.read_text(encoding="utf-8"))
    domain, units = design["domain"], design["units"]
    cell = min(size / count for size, count in zip(domain["size"], domain["elements"]))
    cad = cad_part(design, design_file.parent)

    step = cell / _FINE
    bottom, top = (np.array(cad.bounding_box()[k : k + 3]) for k in (0, 3))
    low, count = bottom - 3 * step, np.ceil((top - bottom) / step).astype(int) + 7
    points = np.stack(np.meshgrid(*(low[a] + step * np.arange(count[a]) for a in range(3)), indexing="ij"), -1)
    faces = cad.to_mesh64()
    old, cad_points = _depth(faces.vert_properties[:, :3], faces.tri_verts.astype(np.int64), points, cell)
    # Only the free faces of the shape matter, because the CAD part brings its own. Near and outside the CAD surface, the shape goes on
    # as it is a little below, so its free faces run straight out through the CAD faces. Otherwise the edges would get ripples.
    inward = np.stack(np.gradient(ndimage.gaussian_filter(old, 1.0)), -1)
    inward /= np.maximum(np.linalg.norm(inward, axis=-1, keepdims=True), 1e-12)
    points += np.maximum(_BELOW * cell - old, 0.0)[..., None] * inward
    new, _ = _depth(raw.vertices, raw.faces, points, cell, apart=cad_points)
    grown = ndimage.gaussian_filter(new + skin, _SMOOTHING * _FINE)
    shape = manifold3d.Manifold.level_set(_interpolate(grown, low, step), [*low, *(low + step * (count - 1))], 1.5 * step, 0.0)
    # The grid leaves steps where it ends. Moris cuts at every one of their edges, so flat sides replace them.
    box = manifold3d.Manifold.cube(top - bottom + 0.8 * cell).translate(bottom - 0.4 * cell)
    shape = shape.simplify(0.02 * cell) ^ box
    part = cad ^ shape
    pieces = sorted(part.decompose(), key=lambda piece: -piece.volume())
    kept = [piece for piece in pieces if piece.volume() > _SPECK * cell**3]
    if not kept:
        raise ValueError("nothing is left of the part")
    if len(kept) < len(pieces):
        part = manifold3d.Manifold.batch_boolean(kept, manifold3d.OpType.Add)

    inside = np.minimum(grown, old)
    out.mkdir(parents=True, exist_ok=True)
    clean = _surface(part)
    files = [out / f"part.{kind}" for kind in ("stl", "obj", "3mf")]
    write_stl(files[0], clean, units)
    write_obj(files[1], clean)
    write_3mf(files[2], clean, units)
    write_obj(out / f"{SHAPE_ID}.obj", _surface(shape))
    materials = {solid["material"] for solid in design["solids"]}
    new = {"id": SHAPE_ID, "kind": "mesh", "file": f"{SHAPE_ID}.obj", "material": materials.pop()}
    for solid in design["solids"]:
        # The CAD files stay where they are, with the lists of faces that belong to them.
        solid["file"] = Path("..", design_file.parent.name, solid["file"]).as_posix()
        solid.pop("step", None)
    design["solids"].append(new)
    design["csg"] = {"op": "intersection", "args": [design["csg"], SHAPE_ID]}
    path = out / "design.json"
    path.write_text(json.dumps(design, indent=2) + "\n", encoding="utf-8")
    return {"design": path, "files": files, "volume": part.volume(), "pieces": len(kept), "neck": _neck(inside, cell, step),
            "thin": _thin(clean, cell)}


def _neck(depth: np.ndarray, cell: float, step: float) -> float:
    """The width in cells of the narrowest place that holds the part together, at most 4.

    Take material off all around. The depth at which the part first falls into two is half the width of its narrowest neck.
    """
    ball = ndimage.generate_binary_structure(3, 3)
    for width in np.arange(0.5, 4.01, 0.25):
        label, count = ndimage.label(depth > width / 2 * cell, ball)
        size = np.bincount(label.ravel())[1:] if count else np.zeros(0)
        # A single corner of a facet is not a piece.
        if (size * step**3 > 0.25 * cell**3).sum() != 1:
            return float(width - 0.25)
    return 4.0


def _thin(surface: Surface, cell: float) -> float:
    """The share of the surface where the material behind it is thinner than a cell, such as at the lip of a groove. Only walls between
    two opposite faces count, not the material beside a sharp edge."""
    mesh = trimesh.Trimesh(surface.vertices, surface.faces, process=False)
    points, faces = trimesh.sample.sample_surface(mesh, _SAMPLES, seed=1)
    normals = mesh.face_normals[faces]
    ends, rays, hit = mesh.ray.intersects_location(points - 1e-3 * cell * normals, -normals, multiple_hits=False)
    near = np.linalg.norm(ends - points[rays], axis=1) < cell
    opposite = np.einsum("ij,ij->i", mesh.face_normals[hit], normals[rays]) < -0.7
    return float((near & opposite).sum() / len(points))


def _distance(tree: cKDTree, points: np.ndarray, cell: float) -> np.ndarray:
    """The distance to the surface that the points of ``tree`` are on, no more than _REACH cells."""
    found, _ = tree.query(points, distance_upper_bound=_REACH * cell, workers=-1)
    found = np.minimum(found, _REACH * cell)
    # The closest place on the surface is up to this far beside the closest point.
    return np.sqrt(np.maximum(found**2 - (_DENSE / 3**0.5 * cell) ** 2, 0.0))


def _depth(vertices: np.ndarray, faces: np.ndarray, points: np.ndarray, cell: float,
           apart: cKDTree | None = None) -> tuple[np.ndarray, cKDTree]:
    """How deep points are inside a closed surface, negative outside, and no more than _REACH cells either way. The second result has
    many points on the surface. With ``apart``, the depth counts from the places that are not on that other surface."""
    mesh, spacing = trimesh.Trimesh(vertices, faces, process=False), _DENSE * cell
    dense, _ = trimesh.remesh.subdivide_to_size(vertices, faces, spacing, max_iter=30)
    if apart is not None:
        dense = dense[_distance(apart, dense, cell) > _APART * cell]
    flat, tree = points.reshape(-1, 3), cKDTree(dense)
    distance = _distance(tree, flat, cell)
    # Rays that run along flat CAD faces hit or miss them by chance, so move the points a little.
    inside = mesh.contains(flat + 1e-5 * spacing * np.array([1.0, 0.7, 0.4]))
    return np.where(inside, distance, -distance).reshape(points.shape[:3]), tree


def _interpolate(values: np.ndarray, low: np.ndarray, step: float):
    """The values between the points of a grid, as a function that is quick for one point at a time."""
    data, (_, ny, nz) = values.ravel().tolist(), values.shape
    top = [count - 2 for count in values.shape]
    x0, y0, z0 = low.tolist()

    def value(x: float, y: float, z: float) -> float:
        x, y, z = (x - x0) / step, (y - y0) / step, (z - z0) / step
        i, j, k = min(max(int(x), 0), top[0]), min(max(int(y), 0), top[1]), min(max(int(z), 0), top[2])
        x, y, z = x - i, y - j, z - k
        a = (i * ny + j) * nz + k
        b, c = a + ny * nz, a + nz
        d = b + nz
        return ((1 - x) * ((1 - y) * ((1 - z) * data[a] + z * data[a + 1]) + y * ((1 - z) * data[c] + z * data[c + 1]))
                + x * ((1 - y) * ((1 - z) * data[b] + z * data[b + 1]) + y * ((1 - z) * data[d] + z * data[d + 1])))

    return value


def _surface(solid: manifold3d.Manifold) -> Surface:
    mesh = solid.to_mesh64()
    return Surface(np.array(mesh.vert_properties[:, :3]), mesh.tri_verts.astype(np.int64))
