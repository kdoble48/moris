"""Compare a mesh written by Moris with the design it was compiled from.

Each element block of the Exodus file belongs to one bulk phase (``..._p<N>`` in the block name). For
every element, the phase of its block is compared with the phase the tree gives at the element's
centroid. Centroids closer than ``margin`` (relative to the scene diagonal) to any solid's surface are
skipped, because Moris cuts with a linear approximation of the surface. Needs ``netCDF4``.
"""

from __future__ import annotations

import re

import numpy as np

from . import primitives
from .compiler import Compiled, reference_phases
from .design import Design
from .validate import sample_box

_TET = np.array([[0, 1, 2, 3]])
_HEX = np.array([[0, 1, 3, 4], [1, 2, 3, 6], [1, 3, 4, 6], [3, 4, 6, 7], [1, 4, 5, 6]])  # five tets, volume only


def read_blocks(path: str) -> list[dict]:
    """Element blocks as ``{"name", "phase", "centroids", "volumes"}``."""
    import netCDF4

    ds = netCDF4.Dataset(path)
    ds.set_auto_mask(False)
    if "coord" in ds.variables:
        xyz = np.asarray(ds["coord"][:]).T
    else:
        xyz = np.stack([np.asarray(ds[f"coord{a}"][:]) for a in "xyz"], axis=1)
    names = [b"".join(row).decode().strip("\x00 ") for row in np.asarray(ds["eb_names"][:])]
    blocks = []
    for i, name in enumerate(names):
        key = f"connect{i + 1}"
        if key not in ds.variables:
            continue
        conn = np.asarray(ds[key][:]) - 1
        if conn.size == 0:
            continue
        m = re.search(r"_p(\d+)", name)
        pts = xyz[conn]  # elements x nodes x 3
        split = _TET if conn.shape[1] == 4 else _HEX
        vol = np.zeros(len(conn))
        for t in split:
            a, b, c, d = (pts[:, k] for k in t)
            vol += np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))) / 6.0
        blocks.append({"name": name, "phase": int(m.group(1)) if m else None, "centroids": pts.mean(axis=1), "volumes": vol})
    ds.close()
    return blocks


def check_mesh(exodus_path: str, design: Design, compiled: Compiled, margin: float = 0.02) -> dict:
    """Return per-phase volumes and the number of elements whose block phase contradicts the tree."""
    lo, hi = sample_box(design)
    eps = margin * float(np.linalg.norm(hi - lo))
    offsets = np.vstack([np.zeros(3), eps * np.eye(3), -eps * np.eye(3)])
    fields = [primitives.field(design.solids[s], design.base_dir) for s in design.used]
    out: dict = {"elements": 0, "elements_tested": 0, "mismatches": 0, "phase_volumes": {}, "blocks": []}
    for b in read_blocks(exodus_path):
        if b["phase"] is None:
            continue
        c = b["centroids"]
        clear = np.ones(len(c), dtype=bool)
        for f in fields:
            state = np.stack([f(c + o) < 0 for o in offsets])
            clear &= np.all(state == state[0], axis=0)
        ref = reference_phases(design, compiled, c)
        bad = int((ref[clear] != b["phase"]).sum())
        name = compiled.phase_names[b["phase"]] if b["phase"] < len(compiled.phase_names) else f"phase {b['phase']}"
        out["elements"] += len(c)
        out["elements_tested"] += int(clear.sum())
        out["mismatches"] += bad
        out["phase_volumes"][name] = out["phase_volumes"].get(name, 0.0) + float(b["volumes"].sum())
        out["blocks"].append({"name": b["name"], "phase": name, "elements": len(c), "mismatches": bad})
    return out
