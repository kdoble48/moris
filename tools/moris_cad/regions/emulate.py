"""Check a plan without Moris: does each helper isolate the right patch?

Two independent checks, both using the same sign-to-phase rule as
``gen::Phase_Table::get_phase_index``:

* ``sampled_test`` puts random points on every solid's surface, steps a hair
  off the surface and asks which bulk phase is there. On a painted face that
  must be the region's own phase, and nowhere else.
* ``voxel_test`` classifies the cell centers of a grid and collects the cell
  faces between the solid's phase and the region's phase, which is a
  stair-step stand-in for the side set XTK would build.

``select_by_position`` is the alternative to helpers: pick facets of the whole
interface after meshing, by distance to the painted patch.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .geometry import (boundary_edges, inside, point_segment_distance, point_triangle_distance,
                       sample_surface, tri_normals_areas)
from .helpers import half_space_inside
from .plan import Context


def classify(ctx: Context, p: np.ndarray) -> np.ndarray:
    """Bulk phase of each point, from geometry signs and the phase table."""
    p = np.atleast_2d(np.asarray(p, dtype=np.float64))
    n = len(ctx.geometries)
    entry = np.zeros(len(p), dtype=np.int64)
    for i, g in enumerate(ctx.geometries):
        is_in = half_space_inside(p, g.plane) if g.plane else inside(p, g.vertices, g.triangles)
        entry += (1 << (n - 1 - i)) * (~is_in).astype(np.int64)
    return np.asarray(ctx.table, dtype=np.int64)[entry]


def _in_domain(ctx: Context, p: np.ndarray) -> np.ndarray:
    if not ctx.domain:
        return np.ones(len(p), dtype=bool)
    lo = np.asarray(ctx.domain["origin"], dtype=np.float64)
    hi = lo + np.asarray(ctx.domain["size"], dtype=np.float64)
    return ((p > lo) & (p < hi)).all(axis=1)


def sampled_test(plan: dict[str, Any], ctx: Context, samples: int = 4000, seed: int = 0,
                 step: float | None = None, band: float | None = None) -> dict[str, Any]:
    """Sample every region's solid and compare predicted with painted regions.

    Points closer than ``band`` to a patch boundary are not scored, because a
    point exactly on the boundary belongs to neither side. ``band`` defaults
    to four steps, or to the helper's own band for a half-space helper.
    Returns per-region counts and the overall accuracy.
    """
    rng = np.random.default_rng(seed)
    geoms = {g.id: g for g in ctx.geometries}
    by_region = {e["id"]: e for e in plan["regions"]}
    report: dict[str, Any] = {"regions": {}, "samples": 0, "wrong": 0}
    solids = sorted({p["solid"] for p in ctx.patches.values()})
    for sid in solids:
        g = geoms[sid]
        v, f = g.vertices, g.triangles
        fn, _ = tri_normals_areas(v, f)
        pts, face = sample_surface(v, f, samples, rng)
        mine = {rid: p for rid, p in ctx.patches.items() if p["solid"] == sid and "phase" in p}
        if not mine:
            continue
        thick = min(min(by_region[r]["helper"].get("d_out", np.inf), by_region[r]["helper"].get("d_in", np.inf),
                        by_region[r]["helper"].get("band", np.inf)) for r in mine)
        eps = step if step is not None else 0.02 * thick
        owner = np.full(len(f), -1, dtype=np.int64)
        phase_of = {}
        for rid, patch in mine.items():
            fresh = patch["ids"][owner[patch["ids"]] < 0]
            owner[fresh] = patch["phase"]
            phase_of[patch["phase"]] = rid
        outward = pts + eps * fn[face]
        inward = pts - eps * fn[face]
        ph_out = classify(ctx, outward)
        ph_in = classify(ctx, inward)
        scored_out = _in_domain(ctx, outward)
        for rid, patch in mine.items():
            entry = by_region[rid]
            b = band if band is not None else max(4 * eps, entry["helper"].get("band", 0.0) * 1.05)
            e = boundary_edges(f[patch["ids"]])
            near = point_segment_distance(pts, v[e[:, 0]], v[e[:, 1]]) < b
            painted = owner[face] == patch["phase"]
            if patch["mode"] == "domain":
                predicted, valid = ph_in == patch["phase"], ~near
            else:
                predicted, valid = ph_out == patch["phase"], ~near & scored_out
            tp = int((predicted & painted & valid).sum())
            fp = int((predicted & ~painted & valid).sum())
            fn_ = int((~predicted & painted & valid).sum())
            report["regions"][rid] = {
                "scored": int(valid.sum()), "painted_hit": tp, "painted_missed": fn_, "unpainted_claimed": fp,
                "skipped_near_boundary": int(near.sum()), "step": float(eps), "band": float(b),
            }
            report["samples"] += int(valid.sum())
            report["wrong"] += fp + fn_
    report["accuracy"] = 1.0 - report["wrong"] / report["samples"] if report["samples"] else None
    return report


def voxel_interface(ctx: Context, phase_a: int, phase_b: int, cells: tuple[int, int, int] | None = None,
                    phases_grid: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray, float]:
    """Cell faces of a grid between ``phase_a`` and ``phase_b`` cells.

    Returns ``(face centers (k,3), face normals from a to b (k,3), face area total)``.
    The grid is the design's ``domain`` unless ``cells`` overrides the counts.
    """
    grid, lo, h = phase_grid(ctx, cells) if phases_grid is None else (phases_grid, *_grid_frame(ctx, phases_grid.shape))
    centers, normals, area = [], [], 0.0
    for axis in range(3):
        a = np.moveaxis(grid, axis, 0)
        left, right = a[:-1], a[1:]
        for sign, mask in ((1.0, (left == phase_a) & (right == phase_b)), (-1.0, (left == phase_b) & (right == phase_a))):
            idx = np.argwhere(mask)
            if len(idx) == 0:
                continue
            full = np.empty((len(idx), 3))
            others = [k for k in range(3) if k != axis]
            full[:, axis] = idx[:, 0] + 1.0
            full[:, others[0]] = idx[:, 1] + 0.5
            full[:, others[1]] = idx[:, 2] + 0.5
            centers.append(lo + full * h)
            n = np.zeros((len(idx), 3))
            n[:, axis] = sign
            normals.append(n)
            area += len(idx) * float(np.prod(h[others]))
    if not centers:
        return np.zeros((0, 3)), np.zeros((0, 3)), 0.0
    return np.vstack(centers), np.vstack(normals), area


def _grid_frame(ctx: Context, shape: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    lo = np.asarray(ctx.domain["origin"], dtype=np.float64)
    h = np.asarray(ctx.domain["size"], dtype=np.float64) / np.asarray(shape, dtype=np.float64)
    return lo, h


def phase_grid(ctx: Context, cells: tuple[int, int, int] | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Bulk phase at every cell center: ``(grid (nx,ny,nz), origin, spacing)``."""
    if not ctx.domain:
        raise ValueError("the design has no domain; a grid is needed for the voxel test")
    shape = tuple(int(c) for c in (cells or ctx.domain["elements"]))
    lo, h = _grid_frame(ctx, shape)
    axes = [lo[k] + (np.arange(shape[k]) + 0.5) * h[k] for k in range(3)]
    centers = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    return classify(ctx, centers).reshape(shape), lo, h


def select_by_position(centers: np.ndarray, v: np.ndarray, f: np.ndarray, ids: np.ndarray, tol: float,
                       normals: np.ndarray | None = None, min_cos: float = 0.3) -> np.ndarray:
    """Mask of facets whose center is within ``tol`` of the painted patch.

    This is the "select after meshing" alternative. With ``normals`` given,
    facets facing away from the nearest painted triangle are rejected, which
    is what keeps the far side of a thin plate out.
    """
    dist, arg = point_triangle_distance(centers, v[f[ids]])
    mask = dist <= tol
    if normals is not None and len(centers):
        fn, _ = tri_normals_areas(v, f[ids])
        mask &= np.einsum("ij,ij->i", normals, fn[arg]) >= min_cos
    return mask


def voxel_test(plan: dict[str, Any], ctx: Context, cells: tuple[int, int, int] | None = None) -> dict[str, Any]:
    """Compare helper-based and position-based selection on a voxel grid.

    For each region with an interface helper: the cell faces between the solid
    phase and the region phase (helper method), and the cell faces of the
    solid's whole void interface picked by distance to the patch (position
    method). Reports areas against the painted area, and how far the helper
    method's faces are from the patch.
    """
    grid, lo, h = phase_grid(ctx, cells)
    geoms = {g.id: g for g in ctx.geometries}
    void = int(plan["void_phase"])
    merged = grid.copy()
    region_phases = [p["phase"] for p in ctx.patches.values() if p.get("mode") == "interface" and "phase" in p]
    merged[np.isin(merged, region_phases)] = void
    diag = float(np.linalg.norm(h))
    out: dict[str, Any] = {"cell_size": h.tolist(), "regions": {}}
    for entry in plan["regions"]:
        patch = ctx.patches[entry["id"]]
        if patch.get("mode") != "interface" or "phase" not in patch:
            continue
        g = geoms[patch["solid"]]
        s = entry["solid_phase"]
        c_h, _, area_h = voxel_interface(ctx, s, patch["phase"], phases_grid=grid)
        dist, _ = point_triangle_distance(c_h, g.vertices[g.triangles[patch["ids"]]])
        c_all, n_all, _ = voxel_interface(ctx, s, void, phases_grid=merged)
        pick = select_by_position(c_all, g.vertices, g.triangles, patch["ids"], tol=0.75 * diag, normals=n_all)
        face_area = np.array([h[1] * h[2], h[0] * h[2], h[0] * h[1]])
        area_p = float((np.abs(n_all[pick]) @ face_area).sum()) if len(c_all) else 0.0
        out["regions"][entry["id"]] = {
            "painted_area": entry["area"],
            "helper_faces": int(len(c_h)), "helper_area": area_h,
            "helper_max_distance_to_patch": float(dist.max()) if len(dist) else None,
            "position_faces": int(pick.sum()), "position_area": area_p,
        }
    return out
