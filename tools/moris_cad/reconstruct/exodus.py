"""Small Exodus II reader and writer: just enough to rebuild a surface.

Reads nodes, element blocks, side sets and node or element fields through
netCDF4.  The writer exists for test fixtures and for trying the pipeline
without a Moris run.
"""

from __future__ import annotations

import fnmatch
from dataclasses import dataclass, field
from pathlib import Path

import netCDF4
import numpy as np

# Corner nodes of each side, in Exodus side order, seen from outside.
HEX_SIDES = ((0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (0, 4, 7, 3), (0, 3, 2, 1), (4, 5, 6, 7))
TET_SIDES = ((0, 1, 3), (1, 2, 3), (0, 3, 2), (0, 2, 1))
WEDGE_SIDES = ((0, 1, 4, 3), (1, 2, 5, 4), (0, 3, 5, 2), (0, 2, 1), (3, 4, 5))

SIDES = {"hex": HEX_SIDES, "tet": TET_SIDES, "wedge": WEDGE_SIDES}
CORNERS = {"hex": 8, "tet": 4, "wedge": 6, "quad": 4, "tri": 3}


class ReconstructError(ValueError):
    """The input cannot be turned into a surface; the message says why."""


def _shape(elem_type: str) -> str | None:
    """Map an Exodus element type, such as ``HEX8`` or ``tetra4``, to a shape."""
    name = elem_type.lower()
    for prefix, shape in (
        ("hex", "hex"),
        ("tet", "tet"),
        ("wedge", "wedge"),
        ("prism", "wedge"),
        ("quad", "quad"),
        ("tri", "tri"),
    ):
        if name.startswith(prefix):
            return shape
    return None


@dataclass
class Block:
    name: str
    elem_type: str
    connectivity: np.ndarray  # zero-based, one row per element
    first_element: int  # zero-based index of the first element in the file

    @property
    def shape(self) -> str | None:
        return _shape(self.elem_type)

    @property
    def corners(self) -> np.ndarray:
        return self.connectivity[:, : CORNERS[self.shape]]


@dataclass
class ExodusMesh:
    points: np.ndarray
    blocks: list[Block]
    side_sets: dict[str, np.ndarray] = field(default_factory=dict)  # rows of (element, side), zero-based
    dimension: int = 3

    @property
    def block_names(self) -> list[str]:
        return [b.name for b in self.blocks]

    def select_blocks(self, patterns: list[str] | None) -> list[Block]:
        """Return the non-empty blocks matching the names or wildcards: solids in 3D, faces in 2D."""
        shapes = ("quad", "tri") if self.dimension == 2 else SIDES
        solid = [b for b in self.blocks if len(b.connectivity) and b.shape in shapes]
        if not solid:
            wanted = "quads or triangles" if self.dimension == 2 else "hexahedra, tetrahedra or wedges"
            raise ReconstructError(f"no {wanted} in the file (blocks: {', '.join(self.block_names) or 'none'})")
        if not patterns:
            if len(solid) == 1:
                return solid
            raise ReconstructError(
                "the file has several element blocks, so name the solid ones: " + ", ".join(b.name for b in solid)
            )
        for pattern in patterns:
            if not fnmatch.filter([b.name for b in self.blocks], pattern):
                raise ReconstructError(f"no block matches '{pattern}' (blocks: {', '.join(self.block_names)})")
        chosen = [b for b in solid if any(fnmatch.fnmatchcase(b.name, p) for p in patterns)]
        if not chosen:
            raise ReconstructError("the selected blocks hold no elements of the right kind")
        return chosen


def _names(data: netCDF4.Dataset, variable: str, prefix: str, count: int) -> list[str]:
    if variable not in data.variables:
        return [f"{prefix}{i + 1}" for i in range(count)]
    rows = np.ma.filled(data[variable][:], b"\0")
    names = [b"".join(row).split(b"\0")[0].decode("utf-8", "replace").strip() for row in rows]
    return [name or f"{prefix}{i + 1}" for i, name in enumerate(names)]


def _open(path: str | Path) -> netCDF4.Dataset:
    if not Path(path).is_file():
        raise ReconstructError(f"file not found: {path}")
    try:
        return netCDF4.Dataset(str(path))
    except OSError as error:
        raise ReconstructError(f"not a readable Exodus file: {path} ({error})") from error


def read_exodus(path: str | Path) -> ExodusMesh:
    """Read the mesh. Fields are read on demand with :func:`read_field`."""
    with _open(path) as data:
        dims = {name: len(dim) for name, dim in data.dimensions.items()}
        if "num_nodes" not in dims or "num_el_blk" not in dims:
            raise ReconstructError(f"not an Exodus mesh, or an empty one: {path}")
        dimension = dims["num_dim"]
        if "coord" in data.variables:
            points = np.asarray(data["coord"][:], dtype=float).T
        else:
            points = np.column_stack([np.asarray(data[f"coord{a}"][:], dtype=float) for a in "xyz"[:dimension]])

        blocks, first = [], 0
        for i, name in enumerate(_names(data, "eb_names", "block_", dims["num_el_blk"]), start=1):
            count = dims.get(f"num_el_in_blk{i}", 0)
            if count:
                variable = data[f"connect{i}"]
                conn = np.asarray(variable[:], dtype=np.int64) - 1
                blocks.append(Block(name, variable.elem_type, conn, first))
            else:
                blocks.append(Block(name, "NULL", np.empty((0, 0), dtype=np.int64), first))
            first += count

        side_sets = {}
        for i, name in enumerate(_names(data, "ss_names", "side_set_", dims.get("num_side_sets", 0)), start=1):
            if f"elem_ss{i}" in data.variables:
                side_sets[name] = np.column_stack(
                    [np.asarray(data[f"{v}_ss{i}"][:], dtype=np.int64) - 1 for v in ("elem", "side")]
                )
            else:
                side_sets[name] = np.empty((0, 2), dtype=np.int64)
    return ExodusMesh(points, blocks, side_sets, dimension)


def read_field(path: str | Path, mesh: ExodusMesh, name: str, step: int = -1) -> np.ndarray:
    """Return one value per element; a node field is averaged over corner nodes."""
    with _open(path) as data:
        dims = {key: len(dim) for key, dim in data.dimensions.items()}
        steps = dims.get("time_step", 0)
        if not -steps <= step < steps:
            raise ReconstructError(f"step {step} does not exist: the file has {steps} step(s)")
        elem_names = _names(data, "name_elem_var", "", dims.get("num_elem_var", 0))
        node_names = _names(data, "name_nod_var", "", dims.get("num_nod_var", 0))
        values = np.full(sum(len(b.connectivity) for b in mesh.blocks), np.nan)
        if name in elem_names:
            var = elem_names.index(name) + 1
            for i, block in enumerate(mesh.blocks, start=1):
                key = f"vals_elem_var{var}eb{i}"
                if key in data.variables:
                    stop = block.first_element + len(block.connectivity)
                    values[block.first_element : stop] = data[key][step]
        elif name in node_names:
            var = node_names.index(name) + 1
            if f"vals_nod_var{var}" in data.variables:
                nodal = np.asarray(data[f"vals_nod_var{var}"][step], dtype=float)
            else:
                nodal = np.asarray(data["vals_nod_var"][step, var - 1], dtype=float)
            for block in mesh.blocks:
                if block.shape and len(block.connectivity):
                    stop = block.first_element + len(block.connectivity)
                    values[block.first_element : stop] = nodal[block.corners].mean(axis=1)
        else:
            known = ", ".join(elem_names + node_names) or "none"
            raise ReconstructError(f"no field named '{name}' (fields: {known})")
    return values


def write_exodus(
    path: str | Path,
    points: np.ndarray,
    blocks: list[tuple[str, str, np.ndarray]],
    side_sets: dict[str, np.ndarray] | None = None,
    element_fields: dict[str, np.ndarray] | None = None,
) -> Path:
    """Write a one-step mesh. ``blocks`` holds (name, element type, zero-based connectivity)."""
    side_sets, element_fields = side_sets or {}, element_fields or {}

    def text(names, width=33):
        return np.array([list(n.ljust(width, "\0")[:width]) for n in names], dtype="S1")

    with netCDF4.Dataset(str(path), "w", format="NETCDF3_64BIT_OFFSET") as data:
        data.api_version = data.version = np.float32(5.1)
        data.floating_point_word_size = 8
        data.title = "moris_cad.reconstruct"
        data.createDimension("len_name", 33)
        data.createDimension("time_step", None)
        data.createDimension("num_dim", 3)
        data.createDimension("num_nodes", len(points))
        data.createDimension("num_elem", sum(len(c) for _, _, c in blocks))
        data.createDimension("num_el_blk", len(blocks))
        for i, axis in enumerate("xyz"):
            data.createVariable(f"coord{axis}", "f8", ("num_nodes",))[:] = points[:, i]
        data.createVariable("eb_names", "S1", ("num_el_blk", "len_name"))[:] = text([b[0] for b in blocks])
        data.createVariable("eb_prop1", "i4", ("num_el_blk",))[:] = np.arange(1, len(blocks) + 1)
        for i, (_, elem_type, conn) in enumerate(blocks, start=1):
            if not len(conn):
                continue
            data.createDimension(f"num_el_in_blk{i}", len(conn))
            data.createDimension(f"num_nod_per_el{i}", conn.shape[1])
            var = data.createVariable(f"connect{i}", "i4", (f"num_el_in_blk{i}", f"num_nod_per_el{i}"))
            var.elem_type = elem_type
            var[:] = conn + 1
        if side_sets:
            data.createDimension("num_side_sets", len(side_sets))
            data.createVariable("ss_names", "S1", ("num_side_sets", "len_name"))[:] = text(side_sets)
            data.createVariable("ss_prop1", "i4", ("num_side_sets",))[:] = np.arange(1, len(side_sets) + 1)
            for i, rows in enumerate(side_sets.values(), start=1):
                if len(rows):
                    data.createDimension(f"num_side_ss{i}", len(rows))
                    data.createVariable(f"elem_ss{i}", "i4", (f"num_side_ss{i}",))[:] = rows[:, 0] + 1
                    data.createVariable(f"side_ss{i}", "i4", (f"num_side_ss{i}",))[:] = rows[:, 1] + 1
        if element_fields:
            data.createVariable("time_whole", "f8", ("time_step",))[0] = 0.0
            data.createDimension("num_elem_var", len(element_fields))
            data.createVariable("name_elem_var", "S1", ("num_elem_var", "len_name"))[:] = text(element_fields)
            for v, values in enumerate(element_fields.values(), start=1):
                start = 0
                for i, (_, _, conn) in enumerate(blocks, start=1):
                    if len(conn):
                        key = f"vals_elem_var{v}eb{i}"
                        data.createVariable(key, "f8", ("time_step", f"num_el_in_blk{i}"))[0] = values[
                            start : start + len(conn)
                        ]
                    start += len(conn)
    return Path(path)
