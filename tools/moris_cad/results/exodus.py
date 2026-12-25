"""Read Exodus files, and find the files that make up one Moris run."""

import re
from dataclasses import dataclass, field
from pathlib import Path

import netCDF4
import numpy as np

# Moris names files  <name>[.e-s.<optimization iteration>][.<processor count>.<rank>]
# (cl_VIS_Output_Manager.cpp, write_mesh, and cl_MTK_Writer_Exodus.cpp, create_file).
_ITERATION = re.compile(r"^(?P<base>.+)\.e-s\.(?P<iteration>\d+)$")
_PARALLEL = re.compile(r"^(?P<base>.+)\.(?P<size>\d+)\.(?P<rank>\d+)$")


@dataclass
class Block:
    name: str
    elem_type: str
    conn: np.ndarray  # (elements, nodes per element), zero-based


@dataclass
class SideSet:
    name: str
    block: np.ndarray  # index into Mesh.blocks for each side
    elem: np.ndarray  # zero-based element within that block
    side: np.ndarray  # zero-based Exodus side ordinal


@dataclass
class Mesh:
    """One mesh at one step. Missing field values are NaN."""

    dim: int
    coords: np.ndarray  # (nodes, 3)
    node_ids: np.ndarray
    blocks: list[Block]
    side_sets: list[SideSet]
    nodal: dict[str, np.ndarray] = field(default_factory=dict)
    elemental: dict[str, list[np.ndarray]] = field(default_factory=dict)  # one array per block
    globals: dict[str, float] = field(default_factory=dict)


@dataclass
class Step:
    """One optimization iteration or time step: where to read it from."""

    files: list[Path]  # more than one for a parallel run
    time_index: int | None  # None if the file has a mesh but no time steps
    time: float
    iteration: int | None


def _names(ds, variable: str, count: int, fallback: str) -> list[str]:
    names = []
    if variable in ds.variables:
        raw = np.ma.filled(ds.variables[variable][:], b"\0")
        names = [b"".join(row).split(b"\0")[0].decode("utf-8", "replace").strip() for row in raw]
    names += [""] * (count - len(names))
    return [name or f"{fallback}_{i + 1}" for i, name in enumerate(names[:count])]


def _dim(ds, name: str) -> int:
    return len(ds.dimensions[name]) if name in ds.dimensions else 0


def _floats(variable, index) -> np.ndarray:
    return np.ma.filled(np.ma.asarray(variable[index], dtype=float), np.nan)


def _open(path: Path):
    try:
        return netCDF4.Dataset(path)
    except OSError as error:
        raise ValueError(f"{path} could not be opened as an Exodus (netCDF) file: {error}") from error


def _nodal_values(ds, i: int, time_index: int) -> np.ndarray:
    if f"vals_nod_var{i + 1}" in ds.variables:
        return _floats(ds.variables[f"vals_nod_var{i + 1}"], time_index)
    if "vals_nod_var" in ds.variables:  # older layout: one array for all fields
        return _floats(ds.variables["vals_nod_var"], (time_index, i))
    return np.full(_dim(ds, "num_nodes"), np.nan)


def _read_file(path: Path, time_index: int | None) -> Mesh:
    with _open(path) as ds:
        if "num_nodes" not in ds.dimensions:
            raise ValueError(f"{path} is a netCDF file but has no Exodus nodes")
        dim, num_nodes = _dim(ds, "num_dim"), _dim(ds, "num_nodes")

        coords = np.zeros((num_nodes, 3))
        for axis in range(dim):
            if "coord" in ds.variables:
                coords[:, axis] = ds.variables["coord"][axis]
            else:
                coords[:, axis] = ds.variables["coord" + "xyz"[axis]][:]
        if "node_num_map" in ds.variables:
            node_ids = np.asarray(ds.variables["node_num_map"][:], dtype=np.int64)
        else:
            node_ids = np.arange(1, num_nodes + 1)

        blocks = []
        for i, name in enumerate(_names(ds, "eb_names", _dim(ds, "num_el_blk"), "block")):
            variable = ds.variables.get(f"connect{i + 1}")
            if variable is None or variable.ndim != 2:  # empty on this processor, or an n-sided block
                blocks.append(Block(name, "", np.zeros((0, 1), dtype=np.int64)))
                continue
            blocks.append(Block(name, str(getattr(variable, "elem_type", "")), np.asarray(variable[:], dtype=np.int64) - 1))

        # Side sets number elements through all blocks in file order.
        starts = np.cumsum([0] + [_dim(ds, f"num_el_in_blk{i + 1}") for i in range(len(blocks))])
        side_sets = []
        for i, name in enumerate(_names(ds, "ss_names", _dim(ds, "num_side_sets"), "side_set")):
            if f"elem_ss{i + 1}" in ds.variables:
                elem = np.asarray(ds.variables[f"elem_ss{i + 1}"][:], dtype=np.int64) - 1
                side = np.asarray(ds.variables[f"side_ss{i + 1}"][:], dtype=np.int64) - 1
            else:
                elem = side = np.zeros(0, dtype=np.int64)
            block = np.searchsorted(starts, elem, side="right") - 1
            side_sets.append(SideSet(name, block, elem - starts[block], side))

        mesh = Mesh(dim, coords, node_ids, blocks, side_sets)
        if time_index is None:
            return mesh

        for i, name in enumerate(_names(ds, "name_nod_var", _dim(ds, "num_nod_var"), "nodal")):
            mesh.nodal[name] = _nodal_values(ds, i, time_index)
        # Moris numbers the nodes in node_num_map separately on each processor, so nodes shared by
        # two processors get two numbers. The ids of the mesh itself are in the field Node_Id.
        real_ids = mesh.nodal.get("Node_Id")
        if real_ids is not None and np.isfinite(real_ids).all():
            mesh.node_ids = real_ids.astype(np.int64)
        for i, name in enumerate(_names(ds, "name_elem_var", _dim(ds, "num_elem_var"), "elemental")):
            mesh.elemental[name] = []
            for b, block in enumerate(blocks):
                variable = ds.variables.get(f"vals_elem_var{i + 1}eb{b + 1}")
                missing = variable is None or not len(block.conn)
                mesh.elemental[name].append(np.full(len(block.conn), np.nan) if missing else _floats(variable, time_index))
        for i, name in enumerate(_names(ds, "name_glo_var", _dim(ds, "num_glo_var"), "global")):
            if "vals_glo_var" in ds.variables:
                mesh.globals[name] = float(_floats(ds.variables["vals_glo_var"], (time_index, i)))
        return mesh


def _merge(parts: list[Mesh]) -> Mesh:
    """Join the pieces of a parallel run, so that faces between processors become interior again."""
    all_ids = np.concatenate([part.node_ids for part in parts])
    all_coords = np.concatenate([part.coords for part in parts])
    ids, first, index = np.unique(all_ids, return_index=True, return_inverse=True)
    size = np.ptp(all_coords, axis=0).max(initial=0.0)
    if np.abs(all_coords[first][index] - all_coords).max(initial=0.0) > 1e-9 * size:
        raise ValueError("the parallel files use one node id for different positions, so they cannot be joined")

    offsets = np.cumsum([0] + [len(part.node_ids) for part in parts])
    maps = [index[offsets[p]:offsets[p + 1]] for p in range(len(parts))]
    merged = Mesh(parts[0].dim, all_coords[first], ids, [], [])

    # A processor leaves out blocks and side sets that it does not own, so match them by name.
    names = list(dict.fromkeys(block.name for part in parts for block in part.blocks))
    lookup = [{block.name: b for b, block in enumerate(part.blocks)} for part in parts]
    elem_offset = {}
    for name in names:
        owners = [p for p in range(len(parts)) if name in lookup[p] and len(parts[p].blocks[lookup[p][name]].conn)]
        pieces, count = [], 0
        for p in owners:
            conn = parts[p].blocks[lookup[p][name]].conn
            elem_offset[p, lookup[p][name]] = count
            count += len(conn)
            pieces.append(maps[p][conn])
        elem_type = parts[owners[0]].blocks[lookup[owners[0]][name]].elem_type if owners else ""
        merged.blocks.append(Block(name, elem_type, np.concatenate(pieces) if pieces else np.zeros((0, 1), dtype=np.int64)))

    for name in dict.fromkeys(side_set.name for part in parts for side_set in part.side_sets):
        found = [(p, s) for p, part in enumerate(parts) for s in part.side_sets if s.name == name]
        merged.side_sets.append(SideSet(
            name,
            np.concatenate([np.array([names.index(parts[p].blocks[b].name) for b in s.block], dtype=np.int64) for p, s in found]),
            np.concatenate([s.elem + np.array([elem_offset[p, b] for b in s.block], dtype=np.int64) for p, s in found]),
            np.concatenate([s.side for _, s in found])))

    for name in dict.fromkeys(name for part in parts for name in part.nodal):
        values = np.full(len(ids), np.nan)
        for part, node_map in zip(parts, maps):
            if name in part.nodal:
                known = np.isfinite(part.nodal[name])
                values[node_map[known]] = part.nodal[name][known]
        merged.nodal[name] = values
    for name in dict.fromkeys(name for part in parts for name in part.elemental):
        merged.elemental[name] = []
        for block_name in names:
            pieces = [np.zeros(0)]
            for p, part in enumerate(parts):
                if block_name in lookup[p]:
                    b = lookup[p][block_name]
                    missing = np.full(len(part.blocks[b].conn), np.nan)
                    pieces.append(part.elemental[name][b] if name in part.elemental else missing)
            merged.elemental[name].append(np.concatenate(pieces))
    for part in reversed(parts):
        merged.globals.update(part.globals)
    return merged


def read_step(step: Step) -> Mesh:
    parts = [_read_file(path, step.time_index) for path in step.files]
    return parts[0] if len(parts) == 1 else _merge(parts)


def _parse(name: str) -> tuple[str, int | None, tuple[int, int] | None]:
    """Split a file name into base name, optimization iteration and (processor count, rank)."""
    parallel = _PARALLEL.match(name)
    part = None
    if parallel and int(parallel["rank"]) < int(parallel["size"]):
        name, part = parallel["base"], (int(parallel["size"]), int(parallel["rank"]))
    iteration = _ITERATION.match(name)
    if iteration:
        return iteration["base"], int(iteration["iteration"]), part
    return name, None, part


def find_steps(path: str | Path) -> list[Step]:
    """List the steps of a result.

    ``path`` is an Exodus file, or the name Moris was given, in which case every
    ``<path>.e-s.NNNN`` file is one iteration. Files of a parallel run are grouped.
    """
    path = Path(path)
    base, iteration, part = _parse(path.name)
    groups: dict[tuple, dict[int, Path]] = {}
    if path.is_file() and part is None:
        groups[iteration, 1] = {0: path}
    elif path.parent.is_dir():
        for file in path.parent.iterdir():
            file_base, file_iteration, file_part = _parse(file.name)
            if file_base != base or not file.is_file():
                continue
            if iteration is not None and file_iteration != iteration:
                continue
            if part is not None and (file_part is None or file_part[0] != part[0] or file_iteration != iteration):
                continue
            size, rank = file_part or (1, 0)
            groups.setdefault((file_iteration, size), {})[rank] = file
    if not groups:
        raise FileNotFoundError(f"no Exodus file at {path}, and no {path.name}.e-s.* files beside it")
    if len({size for _, size in groups}) > 1:
        raise ValueError(f"{path} matches runs with different processor counts; name one file, or clear out the old run")

    steps = []
    for (group_iteration, size), ranks in sorted(groups.items(), key=lambda item: -1 if item[0][0] is None else item[0][0]):
        if len(ranks) != size:
            missing = sorted(set(range(size)) - set(ranks))
            raise ValueError(f"{path}: files of processors {missing} (of {size}) are missing")
        files = [ranks[rank] for rank in range(size)]
        with _open(files[0]) as ds:
            times = np.ma.filled(ds.variables["time_whole"][:], 0.0) if "time_whole" in ds.variables else []
        if len(times):
            steps += [Step(files, i, float(time), group_iteration) for i, time in enumerate(times)]
        else:
            steps.append(Step(files, None, 0.0, group_iteration))
    return steps
