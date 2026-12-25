"""Write small Exodus files for the tests, in the layout that Moris uses."""

import netCDF4
import numpy as np


def write(path, coords, blocks, *, side_sets=(), times=(), nodal=None, elemental=None, globals_=None, node_ids=None):
    """blocks: (name, type, zero-based connectivity). side_sets: (name, elements, sides), zero-based.

    nodal: {name: (steps, nodes)}. elemental: {name: [(steps, elements) or None, ...] per block}.
    """
    coords = np.asarray(coords, dtype=float)
    with netCDF4.Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as ds:
        def names(variable, dimension, values):
            ds.createDimension(dimension, len(values))
            var = ds.createVariable(variable, "S1", (dimension, "len_name"))
            for i, value in enumerate(values):
                var[i] = np.array(list(value.ljust(64, "\0")), dtype="S1")

        ds.createDimension("len_name", 64)
        ds.createDimension("time_step", None)
        ds.createDimension("num_dim", coords.shape[1])
        ds.createDimension("num_nodes", len(coords))
        ds.createVariable("time_whole", "f8", ("time_step",))[:] = np.asarray(times, dtype=float)
        for axis in range(coords.shape[1]):
            ds.createVariable("coord" + "xyz"[axis], "f8", ("num_nodes",))[:] = coords[:, axis]
        ds.createVariable("node_num_map", "i4", ("num_nodes",))[:] = np.arange(1, len(coords) + 1) if node_ids is None else node_ids

        names("eb_names", "num_el_blk", [block[0] for block in blocks])
        for i, (_, kind, conn) in enumerate(blocks, 1):
            conn = np.asarray(conn)
            ds.createDimension(f"num_el_in_blk{i}", conn.shape[0])
            ds.createDimension(f"num_nod_per_el{i}", conn.shape[1])
            var = ds.createVariable(f"connect{i}", "i4", (f"num_el_in_blk{i}", f"num_nod_per_el{i}"))
            var.elem_type = kind
            var[:] = conn + 1
        if side_sets:
            names("ss_names", "num_side_sets", [side_set[0] for side_set in side_sets])
        for i, (_, elems, sides) in enumerate(side_sets, 1):
            ds.createDimension(f"num_side_ss{i}", len(elems))
            ds.createVariable(f"elem_ss{i}", "i4", (f"num_side_ss{i}",))[:] = np.asarray(elems) + 1
            ds.createVariable(f"side_ss{i}", "i4", (f"num_side_ss{i}",))[:] = np.asarray(sides) + 1
        if nodal:
            names("name_nod_var", "num_nod_var", list(nodal))
            for i, values in enumerate(nodal.values(), 1):
                ds.createVariable(f"vals_nod_var{i}", "f8", ("time_step", "num_nodes"))[:] = values
        if elemental:
            names("name_elem_var", "num_elem_var", list(elemental))
            for i, per_block in enumerate(elemental.values(), 1):
                for b, values in enumerate(per_block, 1):
                    if values is not None:
                        ds.createVariable(f"vals_elem_var{i}eb{b}", "f8", ("time_step", f"num_el_in_blk{b}"))[:] = values
        if globals_:
            names("name_glo_var", "num_glo_var", list(globals_))
            ds.createVariable("vals_glo_var", "f8", ("time_step", "num_glo_var"))[:] = np.column_stack(list(globals_.values()))


def hex_grid(nx, ny, nz, size=(1.0, 1.0, 1.0)):
    """Coordinates and HEX8 connectivity of a box. The first index runs fastest."""
    axes = [np.linspace(0, length, n + 1) for n, length in zip((nx, ny, nz), size)]
    z, y, x = np.meshgrid(axes[2], axes[1], axes[0], indexing="ij")
    k, j, i = np.meshgrid(range(nz), range(ny), range(nx), indexing="ij")
    base = (i + (nx + 1) * (j + (ny + 1) * k)).ravel()
    up, back = (nx + 1) * (ny + 1), nx + 1
    corners = [0, 1, back + 1, back]
    conn = np.column_stack([base + c for c in corners] + [base + up + c for c in corners])
    return np.column_stack([x.ravel(), y.ravel(), z.ravel()]), conn


def cantilever(path, steps=4):
    """A beam fixed at x = 0 that bends down a little more at each time step."""
    coords, conn = hex_grid(12, 2, 3, (4.0, 0.6, 1.0))
    x, z = coords[:, 0], coords[:, 2] - 0.5
    load = np.arange(steps)[:, None] / (steps - 1)
    shape = x**2 * (12 - x) / 128
    slope = (24 * x - 3 * x**2) / 128
    write(path, coords, [("beam", "HEX8", conn)], times=np.arange(steps) * 0.5,
          side_sets=[("fixed", np.flatnonzero(coords[conn].max(axis=1)[:, 0] < 0.34), [3] * 6)],
          nodal={"Node_Id": np.tile(np.arange(len(coords)) + 1.0, (steps, 1)),
                 "UX": 0.05 * load * z * slope, "UY": 0 * load * x, "UZ": -0.05 * load * shape},
          globals_={"compliance": 1.0 + np.arange(steps)})
