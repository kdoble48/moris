"""Measurements on a design. Each one returns plain data that can be written as JSON.

Lengths are in the units of the design, mass is in kg and inertia in kg*m^2. `tolerance` states
how far a result can be off because curved primitives are measured as facets. A mesh solid is
taken as it is, so its tolerance is 0.
"""

import numpy as np

from . import thickness as walls
from .design import DesignError
from .proximity import points_to_surface, surface_distance
from .properties import combine, fit_round, normals_and_areas, volume_properties
from .solids import bounds_of, is_solid, triangles_of


def _length_text(value, unit):
    return f"{value:.4g} {unit}"


def dimension(start, end, unit, prefix=""):
    """A dimension line that annotate_bpy.py can draw."""
    start, end = np.asarray(start, dtype=float), np.asarray(end, dtype=float)
    label = prefix + _length_text(np.linalg.norm(end - start), unit)
    return {"type": "dimension", "from": start.tolist(), "to": end.tolist(), "label": label}


def note(at, label):
    """A labelled point that annotate_bpy.py can draw."""
    return {"type": "note", "at": np.asarray(at, dtype=float).tolist(), "label": label}


def describe(node):
    """Short text for a solid id or Boolean tree."""
    if node is None:
        return "the final shape"
    if isinstance(node, str):
        return node
    if "op" in node:
        return f"{node['op']}({', '.join(describe(arg) for arg in node['args'])})"
    return node.get("solid", str(node))


def solid_shape(shapes, node):
    shape = shapes.shape(node)
    if not is_solid(shape):
        raise DesignError(f"{describe(node)} is empty")
    return shape


def properties(shapes, node=None):
    """Volume, area, bounding box, center, mass and inertia."""
    design = shapes.design
    unit = design.unit
    shape = solid_shape(shapes, node)
    triangles = triangles_of(shape)
    area = float(normals_and_areas(triangles)[1].sum())
    volume, centroid, _ = volume_properties(triangles)
    low, high = bounds_of(shape)
    deviation = shapes.deviation(node)

    result = {
        "units": {"length": unit, "area": f"{unit}^2", "volume": f"{unit}^3", "mass": "kg", "inertia": "kg*m^2"},
        "volume": volume,
        "area": area,
        "centroid": centroid.tolist(),
        "bounding_box": {"min": low.tolist(), "max": high.tolist(), "size": (high - low).tolist()},
        "pieces": len(shape.decompose()),
        "mass": None,
        "center_of_mass": None,
        "inertia": None,
        "materials": [],
        "tolerance": {"length": deviation, "volume": area * deviation},
    }

    bodies, missing = [], set()
    for part in shapes.parts(node):
        part_volume, part_centroid, part_inertia = volume_properties(triangles_of(part.manifold))
        density = design.density(part.material)
        entry = {"material": part.material, "volume": part_volume, "density": density, "mass": None}
        if density is None:
            missing.add(part.material or "(no material)")
        else:
            per_volume = density * design.meters**3
            entry["mass"] = per_volume * part_volume
            # the tensor of a unit density body has length to the power 5
            bodies.append((entry["mass"], part_centroid, per_volume * design.meters**2 * part_inertia))
        result["materials"].append(entry)

    if missing:
        result["missing_density"] = sorted(missing)
    else:
        # shift distances have to be in meters too
        mass, center, inertia = combine([(m, c * design.meters, tensor) for m, c, tensor in bodies])
        center = center / design.meters
        result.update(mass=mass, center_of_mass=center.tolist(), inertia=inertia.tolist())

    # one dimension line per direction, along edges of the bounding box that meet at its lower corner
    result["annotations"] = [
        dimension(low, low + np.eye(3)[k] * (high - low)[k], unit, f"{'XYZ'[k]} ") for k in range(3)
    ]
    return result


# ---------------------------------------------------------------------------------------------
# Distance, angle and radius


def _is_point(ref):
    return isinstance(ref, (list, tuple)) and len(ref) == 3 and all(isinstance(x, (int, float)) for x in ref)


def _patch(shapes, ref):
    """Triangles of a {"solid": id, "selector": {...}} reference, or of a region of the design by id."""
    if "region" in ref:
        for region in shapes.design.data.get("regions", []):
            if region["id"] == ref["region"]:
                return shapes.patch(region["solid"], region["selector"])
        raise DesignError(f"unknown region {ref['region']!r}")
    return shapes.patch(ref["solid"], ref["selector"])


def _is_patch(ref):
    return isinstance(ref, dict) and ("selector" in ref or "region" in ref)


def overlap(shapes, first, second):
    """The solid that two shapes have in common, or None. Contact alone is not an overlap."""
    a, b = solid_shape(shapes, first), solid_shape(shapes, second)
    common = a ^ b
    # faces that only touch can leave slivers with a volume at the level of rounding
    smallest = min(a.volume(), b.volume())
    return common if is_solid(common) and common.volume() > 1e-9 * smallest else None


def interference(shapes, first, second):
    """Volume and place where two shapes overlap."""
    common = overlap(shapes, first, second)
    unit = shapes.design.unit
    if common is None:
        return {"interferes": False, "volume": 0.0, "annotations": []}
    volume, centroid, _ = volume_properties(triangles_of(common))
    low, high = bounds_of(common)
    return {
        "interferes": True,
        "volume": volume,
        "centroid": centroid.tolist(),
        "bounding_box": {"min": low.tolist(), "max": high.tolist(), "size": (high - low).tolist()},
        "pieces": len(common.decompose()),
        "annotations": [note(centroid, f"overlap {volume:.4g} {unit}^3")],
    }


def distance(shapes, first, second):
    """Shortest distance between two points, solids, Boolean trees or face patches."""
    unit = shapes.design.unit
    refs = (first, second)
    is_point = [_is_point(ref) for ref in refs]
    is_solid_ref = [not p and not _is_patch(ref) for p, ref in zip(is_point, refs)]
    tolerance = 0.0
    surfaces = []
    for ref, point, solid in zip(refs, is_point, is_solid_ref):
        if point:
            surfaces.append(np.asarray(ref, dtype=float))
        elif solid:
            surfaces.append(triangles_of(solid_shape(shapes, ref)))
            tolerance += shapes.deviation(ref)
        else:
            surfaces.append(_patch(shapes, ref))
            solid_id = ref.get("solid") or next(
                r["solid"] for r in shapes.design.data["regions"] if r["id"] == ref["region"]
            )
            tolerance += shapes.deviation(solid_id)

    result = {"units": unit}
    if all(is_solid_ref) and (common := overlap(shapes, first, second)) is not None:
        centroid = volume_properties(triangles_of(common))[1]
        return result | {
            "distance": 0.0,
            "from": centroid.tolist(),
            "to": centroid.tolist(),
            "interferes": True,
            "tolerance": tolerance,
            "annotations": [note(centroid, "overlap")],
        }
    if all(is_point):
        start, end = surfaces
        value = float(np.linalg.norm(end - start))
    elif any(is_point):
        k = 0 if is_point[0] else 1
        values, nearest = points_to_surface(surfaces[k], surfaces[1 - k])
        value, start, end = float(values[0]), surfaces[k], nearest[0]
        if k == 1:
            start, end = end, start
        if is_solid_ref[1 - k]:
            winding = shapes.shape(refs[1 - k]).winding_number(surfaces[k][None])
            result["point_inside"] = bool(winding[0] != 0)
    else:
        value, (start, end) = surface_distance(*surfaces)
    if all(is_solid_ref):
        result["interferes"] = False
    return result | {
        "distance": value,
        "from": start.tolist(),
        "to": end.tolist(),
        "tolerance": tolerance,
        "annotations": [dimension(start, end, unit)],
    }


def _direction(shapes, ref):
    """Unit direction of a vector, or the outward normal of a flat patch, and a point to label."""
    if _is_point(ref):
        vector = np.asarray(ref, dtype=float)
        if not vector.any():
            raise DesignError("a direction must not be zero")
        return vector / np.linalg.norm(vector), None
    triangles = _patch(shapes, ref)
    normals, areas = normals_and_areas(triangles)
    mean = (areas[:, None] * normals).sum(axis=0) / areas.sum()
    length = np.linalg.norm(mean)
    if length < 1.0 - 1e-6:
        raise DesignError(f"the selected faces of {describe(ref)} are not flat, so they have no single direction")
    return mean / length, (areas[:, None] * triangles.mean(axis=1)).sum(axis=0) / areas.sum()


def angle(shapes, first, second):
    """Angle between two directions or flat face patches, in degrees."""
    (a, at_a), (b, at_b) = _direction(shapes, first), _direction(shapes, second)
    between = float(np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)))
    places = [p for p in (at_a, at_b) if p is not None]
    return {
        "between_directions": between,
        "between_planes": min(between, 180.0 - between),
        "annotations": [note(np.mean(places, axis=0), f"{between:.4g}°")] if places else [],
    }


def radius(shapes, ref):
    """Radius, center and axis of a round primitive, or of a round face patch."""
    if _is_patch(ref):
        triangles = _patch(shapes, ref)
        result = fit_round(triangles)
    else:
        solid = shapes.design.solids.get(ref) if isinstance(ref, str) else None
        if solid is None or solid["kind"] not in ("cylinder", "capsule", "sphere"):
            raise DesignError(
                f"{describe(ref)} is not a cylinder, capsule or sphere; pick round faces with a selector"
            )
        params = solid["params"]
        vertices, faces, _ = shapes.mesh(ref)
        triangles = vertices[faces]
        result = {"kind": solid["kind"], "radius": float(params["radius"]), "center": params.get("center", [0, 0, 0])}
        if solid["kind"] != "sphere":
            axis = np.asarray(params.get("axis", [0, 0, 1]), dtype=float)
            result["axis"] = (axis / np.linalg.norm(axis)).tolist()

    # draw from the axis to a surface corner that is as close as possible to the middle
    center, corners = np.asarray(result["center"], dtype=float), triangles.reshape(-1, 3)
    offset = corners - center
    if "axis" in result:
        axis = np.asarray(result["axis"])
        along = offset @ axis
        on_surface = np.abs(np.linalg.norm(offset - np.outer(along, axis), axis=1) - result["radius"])
        along[on_surface > 0.05 * result["radius"]] = np.inf  # not the corners in the end caps
        corner = int(np.argmin(np.abs(along)))
        start = center + along[corner] * axis
    else:
        corner, start = 0, center
    unit = shapes.design.unit
    return result | {"units": unit, "annotations": [dimension(start, corners[corner], unit, "R ")]}


# ---------------------------------------------------------------------------------------------
# Walls, gaps and clearance


def wall_thickness(shapes, node=None, samples=walls.SAMPLES, max_angle=walls.MAX_ANGLE, gaps=False, below=None):
    """Smallest wall thickness or, with `gaps`, smallest width of the space between walls."""
    unit = shapes.design.unit
    chords = walls.cast_chords(solid_shape(shapes, node), samples, max_angle, gaps)
    places = walls.thinnest_places(chords, limit=np.inf if below is None else below)
    lengths = chords.length
    return {
        "units": unit,
        "minimum": float(lengths.min()) if len(lengths) else None,
        "tolerance": 2.0 * shapes.deviation(node),
        "places": [
            {"thickness": float(lengths[k]), "from": chords.start[k].tolist(), "to": chords.end[k].tolist()}
            for k in places
        ],
        "sample_spacing": chords.spacing,
        "annotations": [dimension(chords.start[k], chords.end[k], unit) for k in places],
    }


def piece_clearance(shapes, node=None):
    """Smallest distance between the separate pieces of a shape, or None if there is only one."""
    pieces = [triangles_of(piece) for piece in solid_shape(shapes, node).decompose()]
    best = None
    for i in range(len(pieces)):
        for j in range(i + 1, len(pieces)):
            value, points = surface_distance(pieces[i], pieces[j])
            if best is None or value < best[0]:
                best = value, points
    return best
