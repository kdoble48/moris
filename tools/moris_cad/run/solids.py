"""The CAD part of a design file as a solid."""

from __future__ import annotations

from pathlib import Path

import manifold3d
import numpy as np

from moris_cad.reconstruct.export import read_obj

_OPERATIONS = {"union": manifold3d.OpType.Add, "difference": manifold3d.OpType.Subtract, "intersection": manifold3d.OpType.Intersect}


def cad_part(design: dict, folder: Path) -> manifold3d.Manifold:
    """All solids of ``design``, whose files are in ``folder``, combined as it says."""
    solids = {}
    for solid in design["solids"]:
        vertices, faces = read_obj(folder / solid["file"])
        mesh = manifold3d.Mesh64(vertices, faces.astype(np.uint64))
        mesh.merge()
        solids[solid["id"]] = manifold3d.Manifold(mesh)
        if solids[solid["id"]].status() != manifold3d.Error.NoError:
            raise ValueError(f"the solid {solid['id']} is not closed: {solids[solid['id']].status().name}")

    def combine(node: str | dict) -> manifold3d.Manifold:
        if isinstance(node, str):
            return solids[node]
        return manifold3d.Manifold.batch_boolean([combine(argument) for argument in node["args"]], _OPERATIONS[node["op"]])

    return combine(design["csg"])


def cell_edges(design: dict) -> list[float]:
    """The edges of a grid cell."""
    return [size / count for size, count in zip(design["domain"]["size"], design["domain"]["elements"])]
