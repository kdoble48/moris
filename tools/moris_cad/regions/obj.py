"""Minimal OBJ reader and writer in the dialect the Moris loader reads.

Moris (projects/GEN/SDF/src/cl_SDF_Object.cpp) reads only ``v x y z`` and
``f i j k`` with single spaces, one-based indices, no slashes and no quads.
The reader here is more tolerant (slashes, polygons), the writer is strict.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


def read_obj(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(vertices (n,3) float64, triangles (m,3) int64, zero-based)``.

    Polygons are fan-triangulated in file order, so triangle indices match the
    file only when the file is already triangulated (the Moris dialect).
    """
    verts: list[list[float]] = []
    faces: list[list[int]] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            parts = line.split()
            if not parts:
                continue
            if parts[0] == "v":
                verts.append([float(x) for x in parts[1:4]])
            elif parts[0] == "f":
                idx = []
                for token in parts[1:]:
                    i = int(token.split("/")[0])
                    idx.append(i - 1 if i > 0 else len(verts) + i)
                for k in range(1, len(idx) - 1):
                    faces.append([idx[0], idx[k], idx[k + 1]])
    v = np.asarray(verts, dtype=np.float64).reshape(-1, 3)
    f = np.asarray(faces, dtype=np.int64).reshape(-1, 3)
    if len(f) and (f.min() < 0 or f.max() >= len(v)):
        raise ValueError(f"{path}: face index out of range")
    return v, f


def write_obj(path: str | Path, vertices: np.ndarray, triangles: np.ndarray) -> None:
    """Write a triangle mesh as ``v x y z`` / ``f i j k`` (one-based)."""
    vertices = np.asarray(vertices, dtype=np.float64)
    triangles = np.asarray(triangles, dtype=np.int64)
    if vertices.ndim != 2 or vertices.shape[1] != 3:
        raise ValueError("vertices must have shape (n, 3)")
    if triangles.ndim != 2 or triangles.shape[1] != 3:
        raise ValueError("triangles must have shape (m, 3)")
    lines = [f"v {x!r} {y!r} {z!r}" for x, y, z in vertices.tolist()]
    lines += [f"f {a + 1} {b + 1} {c + 1}" for a, b, c in triangles.tolist()]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
