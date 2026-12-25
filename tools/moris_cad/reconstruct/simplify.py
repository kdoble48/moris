"""Triangle reduction with an error bound, through manifold3d (Apache-2.0)."""

from __future__ import annotations

import manifold3d
import numpy as np

from .exodus import ReconstructError
from .surface import Surface


def to_manifold(surface: Surface, label: np.ndarray | None = None) -> tuple[manifold3d.Manifold, dict[int, int]]:
    """Build a manifold; faces with different labels keep the border between them."""
    label = np.zeros(len(surface.faces), dtype=int) if label is None else label
    order = np.argsort(label, kind="stable")
    values, first = np.unique(label[order], return_index=True)
    base = manifold3d.Manifold.reserve_ids(len(values))
    mesh = manifold3d.Mesh64(
        vert_properties=np.ascontiguousarray(surface.vertices, dtype=np.float64),
        tri_verts=np.ascontiguousarray(surface.faces[order], dtype=np.uint64),
        run_index=np.append(first, len(order)).astype(np.uint64) * 3,
        run_original_id=np.arange(base, base + len(values), dtype=np.uint32),
    )
    solid = manifold3d.Manifold(mesh)
    if solid.status() != manifold3d.Error.NoError:
        raise ReconstructError(f"the surface is not a closed solid ({solid.status()})")
    return solid, {base + i: int(v) for i, v in enumerate(values)}


def from_manifold(solid: manifold3d.Manifold, names: dict[int, int], element_size: float) -> tuple[Surface, np.ndarray]:
    mesh = solid.to_mesh64()
    faces = np.asarray(mesh.tri_verts, dtype=np.int64)
    runs = np.asarray(mesh.run_index, dtype=np.int64) // 3
    label = np.repeat([names.get(int(i), -1) for i in mesh.run_original_id], np.diff(runs))
    return Surface(np.asarray(mesh.vert_properties)[:, :3].copy(), faces, element_size), label


def simplify(surface: Surface, label: np.ndarray, tolerance: float) -> tuple[Surface, np.ndarray]:
    """Remove triangles while staying near ``tolerance`` of the surface.

    The library bounds each collapse, not their sum, so callers measure the
    result against the original.
    """
    solid, names = to_manifold(surface, label)
    return from_manifold(solid.simplify(tolerance), names, surface.element_size)
