"""Where a joint holds the part: a shape with a weight of 1 inside that fades to 0 outside.

Coordinates and sizes are in model units, the units of the mesh.

A ``box`` is the piece that a free-body drawing would cut off around the joint.  Its weight falls
along each axis on its own, so the cuts are flat, and flat cuts through plain material give the
most exact forces.  A side that is ``null`` in ``min`` or ``max`` is open: no cut on that side.
The round shapes (``sphere``, ``cylinder``) fade with the distance from the shape.  They are easy
to place around a bolt, and a few tenths of a percent less exact in a cut mesh.
"""

import numpy as np

KINDS = ("box", "half_space", "cylinder", "sphere")


def _unit(vector) -> np.ndarray:
    vector = np.asarray(vector, dtype=float)
    length = np.linalg.norm(vector)
    if not length > 0.0:
        raise ValueError("a direction must not be zero")
    return vector / length


def _bound(values, missing: float, dim: int) -> np.ndarray:
    bound = np.full(3, missing)
    for axis, value in enumerate(list(values)[:3]):
        if value is not None:
            bound[axis] = float(value)
    bound[dim:] = missing
    return bound


def _fades(region: dict) -> np.ndarray:
    fade = np.atleast_1d(np.asarray(region["fade"], dtype=float))
    fade = np.resize(fade, 3) if len(fade) == 1 else np.append(fade, [fade[-1]] * (3 - len(fade)))
    if not (fade > 0.0).all():
        raise ValueError("fade must be larger than 0")
    return fade


def distance(region: dict, points: np.ndarray) -> np.ndarray:
    """Distance from each point to a round shape or a half space; 0 inside it."""
    kind = region["type"]
    if kind == "sphere":
        gap = np.linalg.norm(points - np.asarray(region["center"], dtype=float), axis=1) - region["radius"]
        return np.maximum(gap, 0.0)
    if kind == "half_space":  # everything behind the plane: (x - point) . normal <= 0
        return np.maximum((points - np.asarray(region["point"], dtype=float)) @ _unit(region["normal"]), 0.0)
    if kind == "cylinder":
        axis = _unit(region["axis"])
        offset = points - np.asarray(region["point"], dtype=float)
        along = offset @ axis
        radial = np.maximum(np.linalg.norm(offset - along[:, None] * axis, axis=1) - region["radius"], 0.0)
        if "extent" not in region:  # endless along its axis
            return radial
        start, end = region["extent"]
        return np.hypot(radial, np.maximum(np.maximum(start - along, along - end), 0.0))
    raise ValueError(f"region type {kind!r} is not known ({', '.join(KINDS)} are)")


def weight(region: dict, points: np.ndarray, dim: int = 3) -> np.ndarray:
    """1 inside the shape, falling in a straight line to 0 over the distance ``fade``.

    ``margin`` widens a round shape or half space before the fade starts.  For a box, ``fade`` may
    be one number or one per axis.
    """
    fade = _fades(region)
    if region["type"] == "box":
        low, high = _bound(region["min"], -np.inf, dim), _bound(region["max"], np.inf, dim)
        if not (high > low).all():
            raise ValueError("a box needs max above min on every axis")
        outside = np.maximum(np.maximum(low - points, points - high), 0.0)
        return np.clip(1.0 - outside / fade, 0.0, 1.0).prod(axis=1)
    if region["type"] not in KINDS:
        raise ValueError(f"region type {region['type']!r} is not known ({', '.join(KINDS)} are)")
    gap = distance(region, points) - float(region.get("margin", 0.0))
    return np.clip(1.0 - gap / fade[0], 0.0, 1.0)


def smallest_fade(region: dict, dim: int = 3) -> float:
    """The shortest fade that the part can meet: open sides of a box do not count."""
    fade = _fades(region)
    if region["type"] != "box":
        return float(fade[0])
    low, high = _bound(region["min"], -np.inf, dim), _bound(region["max"], np.inf, dim)
    sides = np.concatenate([fade[np.isfinite(low)], fade[np.isfinite(high)]])
    return float(sides.min()) if len(sides) else float("inf")
