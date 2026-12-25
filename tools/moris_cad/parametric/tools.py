"""Tools for agents. Every function takes and returns file paths and plain JSON values."""

from pathlib import Path

from .errors import CycleError, FeatureError, ParameterError, ParametricError
from .model import Model
from .optimized import read_values
from .table import build_table, read_rows


def _failure(error):
    result = {"status": "failed", "error": str(error)}
    if isinstance(error, FeatureError):
        result |= {"feature": error.feature_id, "features": error.status}
    elif isinstance(error, ParameterError):
        result["dimension"] = error.name
    elif isinstance(error, CycleError):
        result["cycle"] = error.path
    return result


def _rebuild(model, path, output, as_mesh):
    build = model.rebuild(as_mesh=as_mesh)
    saved = model.save(output or path, build)
    return {"status": "ok", "design": str(saved), **build.report()}


def parametric_rebuild(design: str, output: str = "", as_mesh: bool = False) -> dict:
    """Rebuild a design from its dimensions and feature history, and save it.

    Saves to `output`, or over `design` if `output` is empty. `as_mesh` writes the
    finished part as one mesh instead of a Boolean tree of solids. If a feature
    fails, nothing is saved and the result names the feature and the reason.
    """
    try:
        return _rebuild(Model.load(design), design, output, as_mesh)
    except (ParametricError, OSError) as error:
        return _failure(error)


def parametric_set_dimensions(design: str, values: dict, output: str = "") -> dict:
    """Change named dimensions and rebuild, such as `{"wall_t": "3 mm", "rib_t": "wall_t * 0.6"}`.

    A plain number is in the design's units. Nothing is saved if the rebuild fails.
    """
    try:
        model = Model.load(design)
        for name, value in values.items():
            model.set(name, value)
        return _rebuild(model, design, output, False)
    except (ParametricError, OSError) as error:
        return _failure(error)


def parametric_list_dimensions(design: str) -> dict:
    """List every dimension with its value, unit, expression, bounds and what it depends on."""
    try:
        model = Model.load(design)
        model.parameters.refresh()
        dimensions = {name: {**entry, "kind": model.parameters.kind(name),
                             "depends_on": model.parameters.depends_on(name)}
                      for name, entry in model.parameters.table.items()}
        return {"status": "ok", "units": model.design["units"], "dimensions": dimensions,
                "features": [{key: f.get(key) for key in ("id", "type")} for f in model.features]}
    except (ParametricError, OSError) as error:
        return _failure(error)


def parametric_design_table(design: str, table: str, folder: str) -> dict:
    """Build one variant per row of a CSV or JSON table in `folder/<row name>/design.json`."""
    try:
        rows = build_table(Model.load(design), read_rows(table), Path(folder))
        failed = sum(row["status"] != "ok" for row in rows)
        return {"status": "failed" if failed else "ok", "failed": failed, "variants": rows}
    except (ParametricError, OSError, ValueError) as error:
        return _failure(error)


def parametric_apply_optimized(design: str, values: str, output: str = "",
                               names: list[str] | None = None) -> dict:
    """Read optimized design variables back into the design and rebuild it.

    `values` is a JSON file of dimension names and values, or a Moris
    `ADV_Alg_*_Iter_*.hdf5` file. For the latter, `names` gives the dimension of
    each entry, in case it does not follow the order of the links in `solids`.
    """
    try:
        model = Model.load(design)
        applied = model.apply_optimized(read_values(values, model, names))
        return {**_rebuild(model, design, output, False), "applied": applied}
    except (ParametricError, OSError) as error:
        return _failure(error)


TOOLS = {
    "parametric_rebuild": parametric_rebuild,
    "parametric_set_dimensions": parametric_set_dimensions,
    "parametric_list_dimensions": parametric_list_dimensions,
    "parametric_design_table": parametric_design_table,
    "parametric_apply_optimized": parametric_apply_optimized,
}
