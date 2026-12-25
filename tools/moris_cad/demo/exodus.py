"""Read the outer surface of one material phase from a Moris Exodus file."""

from __future__ import annotations

import os
from dataclasses import dataclass

import netCDF4
import numpy as np

# Corner nodes of each face, ordered so that the normal points out of the element.
FACES = {
    4: [(0, 1, 3), (1, 2, 3), (0, 3, 2), (0, 2, 1)],
    8: [(0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (0, 4, 7, 3), (0, 3, 2, 1), (4, 5, 6, 7)],
}
# Exodus node counts and the number of corner nodes that come first in each.
CORNERS = {"TET": {4: 4, 10: 4}, "HEX": {8: 8, 20: 8, 27: 8}}


@dataclass
class Surface:
    vertices: np.ndarray
    faces: list[tuple[int, ...]]
    blocks: list[str]
    elements: int

    def volume(self) -> float:
        """Volume enclosed by the faces, which are treated as flat triangles."""
        total = 0.0
        for face in self.faces:
            a = self.vertices[face[0]]
            for i in range(1, len(face) - 1):
                total += np.dot(a, np.cross(self.vertices[face[i]], self.vertices[face[i + 1]]))
        return float(total / 6)


def read_phase_surface(path: str | os.PathLike, phase: int) -> Surface:
    """Collect the element faces of ``phase`` that no second element of the phase shares.

    XTK ends block names in ``_p<phase>``. Uncut hexahedra and the tetrahedra of cut elements
    are in separate blocks. Where the two meet, one quadrilateral faces several triangles, and
    these cancel as well.
    """
    with netCDF4.Dataset(path) as data:
        if len(data.dimensions["num_dim"]) != 3:
            raise ValueError(f"{path}: only 3D meshes are supported")
        points = np.column_stack([np.asarray(data[f"coord{axis}"][:]) for axis in "xyz"])
        names = [str(n) for n in netCDF4.chartostring(data["eb_names"][:])]
        blocks, elements = [], []
        for index, name in enumerate(names, start=1):
            if not name.endswith(f"_p{phase}") or f"connect{index}" not in data.variables:
                continue
            connect = data[f"connect{index}"]
            corners = CORNERS.get(connect.elem_type[:3].upper(), {}).get(connect.shape[1])
            if corners is None:
                raise ValueError(f"{path}: cannot read {connect.elem_type} elements in '{name}'")
            blocks.append(name)
            elements.append(np.asarray(connect[:, :corners], dtype=np.int64) - 1)
    if not blocks:
        raise ValueError(f"{path}: no elements in phase {phase}; blocks are {names}")

    faces: dict[tuple[int, ...], tuple[int, ...]] = {}
    for connect in elements:
        for local in FACES[connect.shape[1]]:
            for face in connect[:, local].tolist():
                key = tuple(sorted(face))
                if key in faces:
                    del faces[key]
                else:
                    faces[key] = tuple(face)
    _cancel_split_quads(faces)

    used, index = np.unique([n for face in faces.values() for n in face], return_inverse=True)
    renumbered = iter(index.tolist())
    return Surface(
        points[used],
        [tuple(next(renumbered) for _ in face) for face in faces.values()],
        blocks,
        sum(len(connect) for connect in elements),
    )


def _cancel_split_quads(faces: dict[tuple[int, ...], tuple[int, ...]]) -> None:
    apexes: dict[tuple[int, int], set[int]] = {}
    for key in faces:
        if len(key) == 3:
            for i in range(3):
                edge = key[:i] + key[i + 1 :]
                apexes.setdefault(edge, set()).add(key[i])
    for quad in [key for key in faces if len(key) == 4]:
        a, b, c, d = faces[quad]
        edges = [tuple(sorted(edge)) for edge in ((a, b), (b, c), (c, d), (d, a))]
        # Split along a diagonal, or into four triangles around a node in the middle, which is
        # how XTK divides the faces of a cut hexahedron.
        splits = [[(a, b, c), (a, c, d)], [(a, b, d), (b, c, d)]]
        middles = set.intersection(*(apexes.get(edge, set()) for edge in edges))
        splits += [[(*edge, middle) for edge in edges] for middle in middles]
        for split in splits:
            keys = [tuple(sorted(triangle)) for triangle in split]
            if all(key in faces for key in keys):
                for key in (quad, *keys):
                    del faces[key]
                break
