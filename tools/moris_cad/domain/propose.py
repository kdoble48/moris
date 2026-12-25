"""Choose a background grid for a design, and check a grid that someone else chose."""

from __future__ import annotations

import math

import numpy as np

from .design import Design
from .estimate import distance_minutes, load_model, memory
from .features import Features, measure
from .grid import MAX_LATTICE_NODES, Grid, count_cells

COINCIDENT = 1e-3  # closer than this share of a cell counts as lying on the grid plane
WANTED_CLEARANCE = 0.15
CHECKED_LEVELS = 2  # cell counts match Moris up to here; with three levels Moris adds some coarse cells
SLOW_MINUTES = 5.0


class GridTooLarge(ValueError):
    """The grid needs too much memory. ``suggestion`` is a proposal that fits, or ``None``."""

    def __init__(self, message, suggestion):
        super().__init__(message)
        self.suggestion = suggestion


def refining_solids(design: Design, meshes_refine=False) -> list[str]:
    """Solids that trigger interface refinement in ``moris --meshgen``.

    For ``object_file`` geometries the refinement settings are commented out as a FIXME in
    ``Library_IO_Meshgen::load_GEN_parameters_from_xml``, so only built-in shapes refine today.
    """
    return [name for name, solid in design.solids.items() if solid.native or meshes_refine]


def propose(
    design: Design,
    memory_gb=8.0,
    cell=None,
    order=None,
    across=None,
    curvature=0.02,
    padding=1.5,
    max_refinement=2,
    meshes_refine=False,
    model=None,
    features: Features | None = None,
) -> dict:
    """Propose a grid with cube cells.

    ``cell``: cell size at the surface; measured from the design if omitted.
    ``order``: B-spline order; chosen from the wall thickness if omitted.
    ``across``: cells wanted across the thinnest wall or gap.
    ``curvature``: allowed distance between a flat facet and a curved surface, as a share of its radius.
    ``padding``: empty cells wanted around the part.
    ``meshes_refine``: set this once Moris refines around object files.

    Raises ``GridTooLarge``, with a coarser proposal, when the estimate exceeds ``memory_gb``.
    """
    for name, value in {"memory_gb": memory_gb, "curvature": curvature, "padding": padding}.items():
        if not (math.isfinite(value) and value > 0.0):
            raise ValueError(f"{name} must be positive")
    if cell is not None and not (math.isfinite(cell) and cell > 0.0):
        raise ValueError("cell must be positive")
    if across is not None and not across > 0:
        raise ValueError("across must be positive")
    if max_refinement < 0:
        raise ValueError("max_refinement must be at least 0")
    model = model or load_model()
    features = features or measure(design)
    extent = np.subtract(features.bounds[1], features.bounds[0])
    smallest = min((x for x in (features.min_wall, features.min_gap) if x), default=float(extent.min()))
    reasons = []

    thin = features.min_wall is not None and features.min_wall < 0.1 * extent.max()
    if order is None:
        order = 2 if thin else 1
        reasons.append(
            f"B-spline order {order}: the thinnest wall is {features.min_wall:.4g}, "
            + ("under" if thin else "over")
            + f" a tenth of the part's {extent.max():.4g} length"
            + (", so bending is likely and linear elements would be too stiff." if thin else ".")
            if features.min_wall is not None
            else f"B-spline order {order}: no wall was found."
        )
    across = across or (2 if order > 1 else 3)

    limits = {f"a tenth of the longest side ({extent.max():.4g})": extent.max() / 10.0}
    if features.min_wall:
        limits[f"{across} cells across the thinnest wall ({features.min_wall:.4g})"] = features.min_wall / across
    if features.min_gap:
        limits[f"{across} cells across the narrowest gap ({features.min_gap:.4g})"] = features.min_gap / across
    if features.min_radius:
        limits[
            f"facets within {curvature:.3g} of the smallest radius ({features.min_radius:.4g}, "
            f"solid '{features.min_radius_solid}')"
        ] = features.min_radius * math.sqrt(8.0 * curvature)
    if cell is None:
        why = min(limits, key=limits.get)
        cell = limits[why]
        reasons.append(f"Cell size {cell:.4g} at the surface: {why} decides.")
    else:
        reasons.append(f"Cell size {cell:.4g} at the surface was given.")

    refining = refining_solids(design, meshes_refine)
    allowed = 0
    if len(refining) == len(design.solids):
        # a coarse cell must still see the smallest feature, or Moris never refines there
        limit = min(smallest / math.sqrt(3.0), extent.min() / 2.0)
        while allowed < max_refinement and cell * 2 ** (allowed + 1) <= limit:
            allowed += 1
    else:
        fixed = [name for name in design.solids if name not in refining]
        reasons.append(
            f"Interface refinement 0: the mesh generator ignores it for object files ({', '.join(fixed)}), "
            "so the base grid itself is fine enough."
        )

    def build(size, levels):
        grid, notes = _place(design, features, size, levels, order, padding)
        return grid, notes, _assess(design, features, grid, refining, model, memory_gb)

    tried = [build(cell, levels) for levels in range(allowed + 1)]
    levels = min(range(allowed + 1), key=lambda k: tried[k][2]["estimate"]["memory_gb"])
    grid, notes, result = tried[levels]
    if len(refining) == len(design.solids):
        reasons.append(
            f"Interface refinement {levels}: the cheapest of the {allowed + 1} level(s) from 0 to {allowed}. "
            "Moris only refines cells whose nodes it finds on both sides of a surface, so the coarsest cell "
            f"has to fit inside the smallest feature ({smallest:.4g})."
        )
    if result["fits"]:
        return _report(design, features, grid, result, reasons + notes, refining)

    estimate = result["estimate"]
    message = (
        f"A grid of {' x '.join(map(str, grid.elements))} cells is estimated at "
        f"{estimate['memory_gb']:.3g} GB ({estimate['quality']}), over the limit of {memory_gb:.3g} GB."
    )
    size = cell
    while size < extent.max():
        size *= 1.05
        coarse, notes, result = build(size, levels)
        if result["fits"]:
            note = f"Cell size raised from {cell:.4g} to {coarse.cell().max():.4g} to stay under {memory_gb:.3g} GB."
            suggestion = _report(design, features, coarse, result, reasons + [note] + notes, refining)
            message += f" {' x '.join(map(str, coarse.elements))} cells would fit."
            raise GridTooLarge(message, suggestion)
    raise GridTooLarge(message + " No useful grid fits this limit.", None)


def check(design: Design, grid: Grid | None = None, memory_gb=8.0, meshes_refine=False, model=None) -> dict:
    """Check a grid, by default the ``domain`` in the design file.

    ``status`` is ``ok``, ``warnings`` or ``refused``. A refused result carries a ``suggestion``.
    """
    if grid is None:
        if "domain" not in design.data:
            raise ValueError("the design has no domain to check")
        grid = Grid.from_domain(design.data["domain"])
    model = model or load_model()
    features = measure(design)
    refining = refining_solids(design, meshes_refine)
    result = _assess(design, features, grid, refining, model, memory_gb)
    report = _report(design, features, grid, result, [], refining)
    if result["fits"]:
        report["status"] = "warnings" if report["warnings"] else "ok"
        return report
    report["status"] = "refused"
    try:
        report["suggestion"] = propose(
            design, memory_gb, cell=float(grid.cell().max()), order=grid.order,
            meshes_refine=meshes_refine, model=model, features=features,
        )  # fmt: skip
    except GridTooLarge as error:
        report["suggestion"] = error.suggestion
    return report


# -- parts of the above ------------------------------------------------------------------------------


def flat_faces(design: Design, bounds) -> list[np.ndarray]:
    """Per axis, the coordinates of flat faces perpendicular to it that lie within the part."""
    low, high = np.asarray(bounds)
    slack = 1e-9 * (high - low).max()
    result = []
    for axis in range(3):
        faces = [f for solid in design.solids.values() for f in solid.flat_faces()[axis]]
        coordinates = np.array([c for c, _ in faces])
        areas = np.array([a for _, a in faces])
        if len(coordinates) == 0:
            result.append(np.empty(0))
            continue
        keep = (coordinates >= low[axis] - slack) & (coordinates <= high[axis] + slack)
        unique, index = np.unique(coordinates[keep], return_inverse=True)
        total = np.bincount(index, weights=areas[keep], minlength=len(unique))
        result.append(np.sort(unique[np.argsort(-total)[:64]]))  # the 64 largest are enough
    return result


def clearance(coordinates, origin, pitch) -> float:
    """Smallest distance from any coordinate to a grid plane, as a share of the plane spacing."""
    if len(coordinates) == 0:
        return 0.5
    part = np.mod((np.asarray(coordinates) - origin) / pitch, 1.0)
    return float(np.minimum(part, 1.0 - part).min())


def _shift(coordinates, origin, pitch):
    """Move ``origin`` by at most half a spacing so that grid planes stay far from ``coordinates``."""
    if len(coordinates) == 0:
        return origin
    part = np.sort(np.mod((coordinates - origin) / pitch, 1.0))
    gaps = np.diff(np.r_[part, part[0] + 1.0])
    best = int(np.argmax(gaps))
    target = part[best] + 0.5 * gaps[best]
    return origin + (target - round(target)) * pitch


def _round_down(value, digits=3) -> float:
    step = 10.0 ** (math.floor(math.log10(value)) - digits + 1)
    return round(math.floor(value / step * (1.0 + 1e-12)) * step, 15 - math.ceil(math.log10(value)))


def _place(design, features, cell, levels, order, padding):
    """Put a box of cube cells around the part, with grid planes away from flat faces."""
    low, high = np.asarray(features.bounds)
    faces = flat_faces(design, features.bounds)
    best = None
    for step in range(11):
        base = _round_down(cell * (1.0 - 0.01 * step)) * 2**levels
        pitch = base / 2**levels / order
        elements = np.ceil((high - low) / base + 2.0 * padding - 1e-9).astype(int)
        centred = 0.5 * (low + high) - 0.5 * elements * base
        digits = 4 - math.floor(math.log10(pitch))
        origin = np.array([round(_shift(f, o, pitch), digits) for f, o in zip(faces, centred)])
        free = min(clearance(f, o, pitch) for f, o in zip(faces, origin))
        if best is None or free > best[0] + 0.02:
            best = (free, base, elements, centred, origin, pitch)
        if best[0] >= WANTED_CLEARANCE:
            break
    free, base, elements, centred, origin, pitch = best
    size = [round(float(n * base), 12) for n in elements]
    grid = Grid(origin, size, elements, 0, levels, order)

    notes = []
    for axis, name in enumerate("xyz"):
        before = clearance(faces[axis], centred[axis], pitch)
        after = clearance(faces[axis], origin[axis], pitch)
        if after > before + 1e-3:
            notes.append(
                f"Grid moved {origin[axis] - centred[axis]:+.4g} in {name}: a centred grid would have a plane "
                f"{before:.2g} of a node spacing from a flat face, and the moved one stays {after:.2g} away. "
                "A face on a grid plane gives zero-volume cuts."
            )
    return grid, notes


def _assess(design, features, grid, refining, model, memory_gb) -> dict:
    """Estimate from surface area first, so that a huge request is refused without being counted."""
    base_cut = 1.5 * features.surface_area / float(np.prod(grid.cell(interface=False)) ** (2 / 3))
    cells = grid.uniform_cells
    cut = min(base_cut, cells)
    if refining:
        rings = 1 + 2 * max(grid.order - 1, 1)
        for _ in range(grid.interface_refinement):
            cells, cut = cells + 7 * min(cut * rings, cells), 4 * cut
    rough = memory(int(cells), int(cut), grid.order, model)
    last = grid.initial_refinement + (grid.interface_refinement if refining else 0)
    # the quick estimate can be off by the surface shape, so only a clear excess is refused on it alone
    if rough["memory_gb"] > 2.0 * memory_gb or grid.lattice_nodes(last) > MAX_LATTICE_NODES:
        return {"estimate": rough, "counts": None, "fits": False}
    counts = count_cells(grid, design.solids, refining)
    exact = memory(counts.cells, counts.cut_cells, grid.order, model)
    return {"estimate": exact, "counts": counts, "fits": exact["memory_gb"] <= memory_gb}


def _report(design, features, grid, result, reasons, refining) -> dict:
    warnings = list(design.warnings)
    cell, uniform = float(grid.cell(bool(refining)).max()), float(grid.cell(interface=False).max())
    low, high = np.asarray(features.bounds)
    start, end = np.array(grid.origin), np.add(grid.origin, grid.size)
    if np.any(low <= start) or np.any(high >= end):
        warnings.append(
            f"The part ({low.tolist()} to {high.tolist()}) touches or leaves the grid "
            f"({start.tolist()} to {end.tolist()}); what is outside is cut off."
        )
    last = grid.initial_refinement + (grid.interface_refinement if refining else 0)
    pitch = grid.base_cell / 2**last / grid.order
    for axis, faces in enumerate(flat_faces(design, features.bounds)):
        close = [c for c in faces if clearance([c], grid.origin[axis], pitch[axis]) < COINCIDENT]
        if close:
            shown = ", ".join(f"{c:.6g}" for c in close[:4]) + (", ..." if len(close) > 4 else "")
            warnings.append(
                f"Flat faces at {'xyz'[axis]} = {shown} lie on grid planes. Moris then cuts the "
                "cells on both sides, which adds slivers and cut cells that are not counted here. "
                "Shift the origin by a fraction of a cell."
            )
    for what, value, where in (
        ("wall", features.min_wall, features.min_wall_at),
        ("gap", features.min_gap, features.min_gap_at),
    ):
        spacing = uniform if len(refining) < len(design.solids) else cell
        if value and value / spacing < 2.0 - 1e-6:
            warnings.append(
                f"Only {value / spacing:.2g} cells span the thinnest {what} ({value:.4g}, "
                f"near {[round(x, 6) for x in where]})."
            )
    ignored = [name for name in design.solids if name not in refining]
    if grid.interface_refinement and ignored:
        warnings.append(
            f"Interface refinement has no effect around {', '.join(ignored)}: "
            "the mesh generator ignores it for object files."
        )
    counts = result["counts"]
    if counts and counts.cut_cells == 0:
        warnings.append("No cell is cut, so Moris does not see the part at all; it has crashed on such input.")
    if counts and np.count_nonzero(list(counts.cut_cells_by_level.values())) > 1:
        warnings.append(
            "Cut cells lie on different refinement levels, and Moris stops with an error. "
            "Set the interface refinement to 0 and use a finer base grid."
        )
    if refining and grid.interface_refinement > CHECKED_LEVELS:
        warnings.append(f"Above {CHECKED_LEVELS} interface levels Moris makes more cells than counted here.")
    minutes = distance_minutes(
        sum(len(solid.faces) for solid in design.solids.values() if not solid.native),
        counts.cells * grid.order**3 if counts else 0,
    )
    if minutes > SLOW_MINUTES:
        warnings.append(
            f"Finding the nodes inside the meshes may take about {minutes:.0f} minutes, because Moris tests "
            "every node against every facet. Fewer facets help."
        )
    if counts and sum(counts.hidden_crossings.values()):
        names = [f"{name} ({n})" for name, n in counts.hidden_crossings.items() if n]
        warnings.append(
            f"Surfaces cross some grid edges twice, which Moris cannot see: {', '.join(names)}, "
            f"first near {[round(x, 6) for x in counts.hidden_at]}."
        )
    return {
        "status": "ok",
        "domain": grid.as_domain(),
        "cell_at_surface": cell,
        "features": features.as_dict(),
        "counts": counts.as_dict() if counts else None,
        "estimate": result["estimate"] | {"distance_minutes": round(minutes, 1)},
        "reasons": reasons,
        "warnings": warnings,
    }


__all__ = ["GridTooLarge", "check", "propose"]
