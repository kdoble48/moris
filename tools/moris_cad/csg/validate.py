"""Compare both compiled forms of a design with ``manifold3d`` (optional dependency).

``manifold3d`` performs the Booleans on triangle meshes, independently of the sign logic used by the
compiler. Points closer than ``margin`` to any solid's surface are skipped, because the meshes
approximate curved solids.
"""

from __future__ import annotations

import numpy as np

from . import primitives
from .compiler import HARD_PHASE_TABLE_MAX, _material_index, compile_design, simulate_moris
from .design import Design
from .tree import Node


def _manifold(design: Design, sid: str, segments: int, extent: float):
    import manifold3d as m3

    solid = design.solids[sid]
    if solid["kind"] == "plane":  # half-space: a box much larger than the scene, with one face on the plane
        p = solid.get("params", {})
        c = primitives._vec(p, "point", "center")
        n = primitives._unit(primitives._vec(p, "normal", "axis"))
        L = 8 * extent + 4 * float(np.linalg.norm(c))
        box = {"kind": "box", "params": {"center": [0, 0, -L / 2], "size": [L, L, L]}}
        v, f = primitives.tessellate(box)
        u, w2, w = primitives._frame(n)
        v = c + v[:, :1] * u + v[:, 1:2] * w2 + v[:, 2:3] * w
    else:
        v, f = primitives.tessellate(solid, segments, design.base_dir)
    m = m3.Manifold(m3.Mesh(np.asarray(v, dtype=np.float64).astype(np.float32), f.astype(np.uint32)))
    if m.status() != m3.Error.NoError:
        raise ValueError(f"solid '{sid}' is not a valid closed mesh: {m.status()}")
    return m


def manifold_materials(design: Design, segments: int = 128, extent: float = 1.0) -> dict:
    """One ``manifold3d.Manifold`` per material, built directly from the material rule of ``tree.py``."""
    import manifold3d as m3

    mat_index, mat_names = _material_index(design, design.csg)
    cache = {s: _manifold(design, s, segments, extent) for s in design.used}

    def region(node: Node):
        if isinstance(node, str):
            return cache[node]
        parts = [region(a) for a in node["args"]]
        out = parts[0]
        for p in parts[1:]:
            out = out + p if node["op"] == "union" else out ^ p if node["op"] == "intersection" else out - p
        return out

    def owned(node: Node, k: int):
        if isinstance(node, str):
            return cache[node] if mat_index[node] == k else m3.Manifold()
        if node["op"] == "union":
            out, covered = m3.Manifold(), m3.Manifold()
            for a in node["args"]:
                out = out + (owned(a, k) - covered)
                covered = covered + region(a)
            return out
        out = owned(node["args"][0], k)
        for a in node["args"][1:]:
            out = out ^ region(a) if node["op"] == "intersection" else out - region(a)
        return out

    return {name: owned(design.csg, k) for k, name in enumerate(mat_names)}


def sample_box(design: Design, pad: float = 0.1) -> tuple[np.ndarray, np.ndarray]:
    boxes = [b for b in (primitives.bounds(design.solids[s], design.base_dir) for s in design.used) if b is not None]
    if not boxes:
        return -np.ones(3), np.ones(3)
    lo, hi = np.min([b[0] for b in boxes], axis=0), np.max([b[1] for b in boxes], axis=0)
    return lo - pad * (hi - lo), hi + pad * (hi - lo)


def validate_design(design: Design, samples: int = 20000, seed: int = 0, segments: int = 128,
                    margin: float = 0.01) -> dict:
    """Point-wise and volume comparison. ``margin`` is relative to the sample box diagonal."""
    lo, hi = sample_box(design)
    diag = float(np.linalg.norm(hi - lo))
    rng = np.random.default_rng(seed)
    pts = rng.uniform(lo, hi, (samples, 3))

    # keep points whose inside/outside state for every solid is the same a small step away
    eps = margin * diag
    offsets = np.vstack([np.zeros(3), eps * np.eye(3), -eps * np.eye(3)])
    clear = np.ones(samples, dtype=bool)
    for sid in design.used:
        f = primitives.field(design.solids[sid], design.base_dir)
        state = np.stack([f(pts + o) < 0 for o in offsets])
        clear &= np.all(state == state[0], axis=0)
    test = pts[clear]

    mats = manifold_materials(design, segments, diag)
    box_volume = float(np.prod(hi - lo))
    result: dict = {"points_sampled": samples, "points_tested": int(clear.sum()), "mismatches": {}, "volumes": {}}
    strategies = ["field_tree"] + (["phase_table"] if len(design.used) <= HARD_PHASE_TABLE_MAX else [])
    inside_ref = {}
    c0, sz = (lo + hi) / 2, hi - lo
    bv, bf = primitives.tessellate({"kind": "box", "params": {"center": c0.tolist(), "size": sz.tolist()}})
    import manifold3d as m3

    clip = m3.Manifold(m3.Mesh(bv.astype(np.float32), bf.astype(np.uint32)))
    for name, m in mats.items():
        m = m ^ clip  # volumes are compared inside the sample box (a plane is unbounded)
        mesh = m.to_mesh()
        v, f = np.asarray(mesh.vert_properties)[:, :3].astype(float), np.asarray(mesh.tri_verts).astype(np.int64)
        inside_ref[name] = primitives.mesh_inside(v, f, test) if len(f) else np.zeros(len(test), dtype=bool)
        frac = min(max(float(m.volume()) / box_volume, 0.0), 1.0)
        # three standard deviations of the sampled volume, plus the tessellation error of curved solids
        result["volumes"][name] = {"manifold3d": float(m.volume()),
                                   "tolerance": box_volume * (3 * np.sqrt(frac * (1 - frac) / samples) + 3 / samples) + 0.005 * float(m.volume())}
    for strategy in strategies:
        c = compile_design(design, strategy)
        phases = simulate_moris(c, design, test)
        all_phases = simulate_moris(c, design, pts)
        bad = 0
        for name in mats:
            mine = phases == c.phase_names.index(name) if name in c.phase_names else np.zeros(len(test), dtype=bool)
            bad += int((mine != inside_ref[name]).sum())
            frac = float((all_phases == c.phase_names.index(name)).mean()) if name in c.phase_names else 0.0
            result["volumes"][name][f"sampled_{strategy}"] = frac * box_volume
        result["mismatches"][strategy] = bad
    return result
