"""A short description of an Exodus file. Needs the optional netCDF4 package."""

import math
from pathlib import Path

MAX_FILES = 5
MAX_VALUES = 50_000_000
MAX_NAMES = 100


def _names(dataset, variable: str) -> list[str]:
    if variable not in dataset.variables:
        return []
    rows = dataset.variables[variable][:MAX_NAMES]
    return [b"".join(row.filled(b"") if hasattr(row, "filled") else row).split(b"\0")[0].decode("utf-8", "replace").strip() for row in rows]


def describe(path: Path) -> dict:
    """Counts, names, and the range of each nodal field at the last time step."""
    try:
        import netCDF4
    except ImportError:
        return {"error": "netCDF4 is not installed, so the file was not read"}

    try:
        with netCDF4.Dataset(str(path)) as dataset:
            sizes = {name: len(dimension) for name, dimension in dataset.dimensions.items()}
            steps, nodes = sizes.get("time_step", 0), sizes.get("num_nodes", 0)
            fields = {}
            for index, name in enumerate(_names(dataset, "name_nod_var"), 1):
                variable = dataset.variables.get(f"vals_nod_var{index}")
                if variable is None or not steps or not nodes or nodes > MAX_VALUES:
                    continue
                values = variable[steps - 1]
                low, high = float(values.min()), float(values.max())
                # JSON has no NaN or infinity.
                fields[name] = {
                    "min": low if math.isfinite(low) else str(low),
                    "max": high if math.isfinite(high) else str(high),
                }
            return {
                "dimension": sizes.get("num_dim"),
                "nodes": nodes,
                "elements": sizes.get("num_elem", 0),
                "time_steps": steps,
                "blocks": _names(dataset, "eb_names") or sizes.get("num_el_blk", 0),
                "side_sets": _names(dataset, "ss_names") or sizes.get("num_side_sets", 0),
                "nodal_fields": fields,
            }
    except (OSError, RuntimeError, ValueError, IndexError) as error:
        return {"error": f"could not be read as Exodus: {error}"}
