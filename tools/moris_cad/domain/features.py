"""Measure what the grid has to resolve: walls, gaps and holes, and curvature."""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from .design import Design, DesignError

_FACING = 0.5  # a ray hit counts as an opposite face when the surface is within 60 degrees of facing it


@dataclass
class Features:
    """Lengths in design units. ``None`` means that nothing of the kind was found."""

    bounds: list
    min_wall: float | None
    min_wall_at: list | None
    min_gap: float | None
    min_gap_at: list | None
    min_radius: float | None
    min_radius_solid: str | None
    surface_area: float

    def as_dict(self) -> dict:
        return asdict(self)


def measure(design: Design, samples=1500, seed=0) -> Features:
    """Shoot lines through surface samples of the final part, straight in and straight out.

    The inward distance to the next surface is the local wall thickness. The outward distance is the
    local gap: the width of a slot or the diameter of a hole. This is sampling, so a feature smaller
    than the sample spacing can be missed.
    """
    bounds = design.bounds()
    if not np.isfinite(bounds).all():
        raise DesignError("the part is not bounded; intersect planes with a closed solid")
    if np.any(bounds[1] <= bounds[0]):
        raise DesignError("the part is empty")
    eps = 1e-7 * float(np.linalg.norm(bounds[1] - bounds[0]))
    rng = np.random.default_rng(seed)

    wall, gap = (np.inf, None), (np.inf, None)
    found = False
    each = max(200, samples // len(design.solids))
    for solid in design.solids.values():
        points, normals = solid.samples(each, rng)
        if len(points) == 0:
            continue
        lines = {name: other.line_crossings(points, normals) for name, other in design.solids.items()}
        for k, point in enumerate(points):
            here = {name: found_lines[k] for name, found_lines in lines.items()}
            for distance, material in _neighbours(design, here, eps):
                found = True
                if material and distance < wall[0]:
                    wall = (distance, point)
                elif not material and distance < gap[0]:
                    gap = (distance, point)
    if not found:
        raise DesignError("no surface of the final part was found; is the Boolean result empty?")

    radii = {name: solid.min_radius() for name, solid in design.solids.items()}
    tightest = min(radii, key=radii.get)

    def result(value):
        return (float(value[0]), value[1].tolist()) if value[1] is not None else (None, None)

    return Features(
        bounds.tolist(),
        *result(wall),
        *result(gap),
        radii[tightest] if np.isfinite(radii[tightest]) else None,
        tightest if np.isfinite(radii[tightest]) else None,
        sum(solid.area for solid in design.solids.values()),
    )


def _neighbours(design, lines, eps):
    """Yield (distance, is material) on both sides of a surface point at t = 0 on the final part."""
    cuts = np.sort(np.concatenate([t for t, _, _ in lines.values()]))
    if len(cuts) == 0:
        return
    cuts = cuts[np.r_[True, np.diff(cuts) > eps]]  # coincident faces act as one
    middles = np.r_[cuts[0] - 1.0, 0.5 * (cuts[1:] + cuts[:-1]), cuts[-1] + 1.0]
    inside = {
        name: (((len(t) - np.searchsorted(t, middles)) % 2) == 1) ^ far
        for name, (t, _, far) in lines.items()
    }
    part = np.asarray(design.combine(inside))
    change = np.flatnonzero(part[1:] != part[:-1])
    own = change[np.abs(cuts[change]) <= 2.0 * eps]
    if len(own) != 1:
        return  # this sample is not on the surface of the final part
    where = int(np.flatnonzero(change == own[0])[0])
    for step in (-1, 1):
        other = where + step
        if 0 <= other < len(change):
            t = cuts[change[other]]
            facing = max(
                (cos[k] for ts, cos, _ in lines.values() for k in np.flatnonzero(np.abs(ts - t) <= eps)),
                default=0.0,
            )
            if facing >= _FACING:
                side = change[where] + (1 if step > 0 else 0)
                yield abs(float(t)), bool(part[side])


__all__ = ["Features", "measure"]
