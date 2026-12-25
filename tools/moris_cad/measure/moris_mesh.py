"""Compare a design with the mesh that Moris made from it, to catch geometry that was lost.

Moris cuts a background grid, so a wall or a gap that is thinner than a grid cell can vanish
without an error. Comparing total volume misses small features. This module therefore also looks
at the middle of every wall and every gap, and reports those that the mesh does not have.
"""

from fnmatch import fnmatch

import netCDF4
import numpy as np
from manifold3d import Manifold
from scipy.spatial import cKDTree

from . import measure
from . import thickness as walls
from .design import DesignError
from .proximity import points_to_surface
from .solids import is_solid, triangles_of

# Split of each element shape into tetrahedra, by its number of corners. The numbers follow the
# Exodus node order, in which the corners come first, so mid-side nodes are not needed.
TETS = {
    "TET": [[0, 1, 2, 3]],
    "HEX": [[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6], [0, 5, 1, 6]],
    "WED": [[0, 1, 2, 5], [0, 1, 5, 4], [0, 4, 5, 3]],
    "PYR": [[0, 1, 2, 4], [0, 2, 3, 4]],
}


def read_blocks(path):
    """Tetrahedra of every volume block of an Exodus file, as {name: (elements, tets per element, 4, 3)}."""
    try:
        file = netCDF4.Dataset(str(path))
    except OSError as error:
        raise DesignError(f"cannot read {path}: {error}") from error
    with file:
        file.set_auto_mask(False)
        if "coord" in file.variables:
            coordinates = np.asarray(file["coord"][:]).T
        else:
            axes = [name for name in ("coordx", "coordy", "coordz") if name in file.variables]
            coordinates = np.column_stack([file[name][:] for name in axes]) if axes else np.zeros((0, 0))
        if coordinates.shape[1] != 3:
            raise DesignError(f"{path} is not a 3D mesh")

        count = len(file.dimensions["num_el_blk"]) if "num_el_blk" in file.dimensions else 0
        names = [""] * count
        if "eb_names" in file.variables:
            names = [b"".join(row).split(b"\0")[0].decode().strip() for row in file["eb_names"][:]]
        blocks = {}
        for number in range(1, count + 1):
            if f"connect{number}" not in file.variables:
                continue  # Exodus leaves out the connectivity of an empty block
            variable = file[f"connect{number}"]
            shape = str(variable.elem_type).upper()[:3]
            if shape not in TETS:
                continue  # points, bars and surface elements have no volume
            nodes = np.asarray(variable[:], dtype=np.int64) - 1
            blocks[names[number - 1] or f"block {number}"] = coordinates[nodes[:, TETS[shape]]]
    if not blocks:
        raise DesignError(f"{path} has no volume elements")
    return blocks


def _volumes(tets):
    edges = tets[..., 1:, :] - tets[..., :1, :]
    return np.abs(np.einsum("...i,...i->...", edges[..., 0, :], np.cross(edges[..., 1, :], edges[..., 2, :]))) / 6.0


def covered(points, tets, tolerance=1e-6):
    """Which points lie inside any of the tetrahedra."""
    result = np.zeros(len(points), dtype=bool)
    if len(points) == 0:
        return result
    tets = tets[_volumes(tets) > 0.0]
    tree = cKDTree(points)
    for start in range(0, len(tets), 100_000):
        batch = tets[start : start + 100_000]
        center = batch.mean(axis=1)
        reach = np.linalg.norm(batch - center[:, None], axis=2).max(axis=1) * (1.0 + tolerance)
        near = tree.query_ball_point(center, reach)
        owner = np.repeat(np.arange(len(batch)), [len(n) for n in near])
        if len(owner) == 0:
            continue
        index = np.concatenate([np.asarray(n, dtype=np.int64) for n in near])
        edges = batch[owner, 1:] - batch[owner, :1]
        weights = np.linalg.solve(edges.transpose(0, 2, 1), (points[index] - batch[owner, 0])[..., None])[..., 0]
        inside = (weights >= -tolerance).all(axis=1) & (weights.sum(axis=1) <= 1.0 + tolerance)
        result[index[inside]] = True
    return result


def _vanished(shape, tets, bounds, samples, gaps):
    """Walls (or gaps) of a shape whose middle is on the wrong side in the mesh."""
    chords = walls.cast_chords(shape, samples, gaps=gaps)
    middle = 0.5 * (chords.start + chords.end)
    wrong = covered(middle, tets) == gaps
    if bounds is not None:
        wrong &= ((middle > bounds[0]) & (middle < bounds[1])).all(axis=1)
    index = np.flatnonzero(wrong)

    # Sharp edges are always cut off a little by the grid. A real loss is where the middle of the
    # wall is gone, so its distance to the nearest surface is half the thickness.
    if len(index) > 5000:
        index = index[np.linspace(0, len(index) - 1, 5000).astype(int)]
    depth = points_to_surface(middle[index], triangles_of(shape))[0]
    index = index[depth >= 0.45 * chords.length[index]]

    places = []
    for group in walls.connected_groups(middle[index], chords.spacing):
        chosen = index[group]
        points = middle[chosen]
        thinnest = chosen[np.argmin(chords.length[chosen])]
        places.append(
            {
                "center": points.mean(axis=0).tolist(),
                "bounding_box": {"min": points.min(axis=0).tolist(), "max": points.max(axis=0).tolist()},
                "thickness": float(chords.length[thinnest]),
                "samples": len(chosen),
                "from": chords.start[thinnest].tolist(),
                "to": chords.end[thinnest].tolist(),
            }
        )
    return places


def compare(shapes, mesh_path, blocks=None, tolerance=0.02, samples=walls.SAMPLES, node=None):
    """Compare the intended shape with the solid blocks of an Exodus mesh.

    `blocks` lists the names of the solid blocks and may use wildcards, such as "*_p1". Without
    it, a block counts as solid if more than half of its volume lies inside the intended shape.
    """
    unit = shapes.design.unit
    shape = measure.solid_shape(shapes, node)
    whole_volume = shape.volume()
    bounds = shapes.design.domain_bounds
    if bounds is not None:
        low, high = np.asarray(bounds[0]), np.asarray(bounds[1])
        bounds = low, high
        shape = shape ^ Manifold.cube((high - low).tolist()).translate(low.tolist())
        if not is_solid(shape):
            raise DesignError("the shape lies completely outside the background grid")
    intended = shape.volume()

    summary, solid_tets, solid_volume, misplaced = [], [], 0.0, 0.0
    for name, tets in read_blocks(mesh_path).items():
        volumes = _volumes(tets).ravel()
        inside = np.asarray(shape.winding_number(tets.reshape(-1, 4, 3).mean(axis=1))) != 0
        total = float(volumes.sum())
        share = float(volumes[inside].sum()) / total if total > 0.0 else 0.0
        chosen = share > 0.5 if blocks is None else any(fnmatch(name, pattern) for pattern in blocks)
        summary.append({"name": name, "elements": len(tets), "volume": total, "inside": share, "solid": chosen})
        if chosen:
            solid_tets.append(tets.reshape(-1, 4, 3))
            solid_volume += total
            misplaced += float(volumes[~inside].sum())
    if not solid_tets and blocks is not None:
        names = ", ".join(entry["name"] for entry in summary)
        raise DesignError(f"no block matches {', '.join(blocks)}; the mesh has {names}")

    difference = solid_volume / intended - 1.0
    tets = np.concatenate(solid_tets) if solid_tets else np.zeros((0, 4, 3))
    lost = _vanished(shape, tets, bounds, samples, gaps=False)
    closed = _vanished(shape, tets, bounds, samples, gaps=True)

    messages = []
    if not solid_tets:
        messages.append("no block of the mesh lies inside the intended shape")
    if abs(difference) > tolerance:
        messages.append(f"the mesh volume differs by {100 * difference:+.2f}%, the limit is {100 * tolerance:.2f}%")
    outside = whole_volume - intended
    if outside > 1e-9 * whole_volume:
        messages.append(f"{100 * outside / whole_volume:.2f}% of the shape lies outside the background grid")
    for places, text in ((lost, "wall"), (closed, "gap")):
        for place in places:
            center = ", ".join(f"{x:.4g}" for x in place["center"])
            verb = "is missing from" if text == "wall" else "is filled in"
            messages.append(f"a {text} of {place['thickness']:.4g} {unit} near ({center}) {verb} the mesh")
    return {
        "status": "fail" if messages else "pass",
        "units": unit,
        "intended_volume": intended,
        "mesh_volume": solid_volume,
        "relative_difference": difference,
        "volume_outside_grid": max(0.0, outside),
        "mesh_volume_outside_shape": misplaced,
        "blocks": summary,
        "lost_walls": lost,
        "closed_gaps": closed,
        "messages": messages,
        "annotations": [measure.dimension(p["from"], p["to"], unit, "lost ") for p in lost[:10]]
        + [measure.dimension(p["from"], p["to"], unit, "filled ") for p in closed[:10]],
    }
