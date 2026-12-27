"""Read optimized dimension values written by Moris or by another tool."""

import json
from pathlib import Path

from .errors import ParametricError


def read_values(path, model, names=None, tolerance=1e-6):
    """Return `{dimension: value}` from a JSON file or a Moris ADV file.

    JSON may be `{"hole_r": 0.21}` or a design file. A Moris `ADV_Alg_*_Iter_*.hdf5`
    file has the names if the input gave them. Otherwise `names` gives the dimension
    of each entry. Without both, the entries are taken to follow the links in `solids`, with one
    entry per dimension if the Moris input shares one `Design_Variable` between its
    uses, or one per use if it does not. The stored bounds must agree with the design.
    """
    path = Path(path)
    if path.suffix.lower() in (".hdf5", ".h5"):
        return _read_advs(path, model, names, tolerance)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ParametricError(f"{path.name} is not valid JSON: {error}") from None
    if not isinstance(data, dict):
        raise ParametricError(f"{path.name} must hold dimension names and values")
    if isinstance(data.get("parameters"), dict):
        if data.get("units", "m") != model.design["units"]:
            raise ParametricError(f"{path.name} uses other units than the design")
        return {name: data["parameters"][name].get("value")
                for name in model.design_variables() if name in data["parameters"]}
    return data


def _read_advs(path, model, names, tolerance):
    try:
        import h5py
    except ImportError:
        raise ParametricError("reading Moris ADV files needs h5py (pip install h5py)") from None
    with h5py.File(path, "r") as file:
        try:
            values, low, high = (file[key][()].ravel().tolist()
                                 for key in ("ADVs", "LowerBounds", "UpperBounds"))
        except KeyError:
            raise ParametricError(f"{path.name} is not a Moris ADV file") from None
        if not names and "ADVNames" in file:
            stored = file["ADVNames"][()].ravel()[0]
            names = (stored.decode() if isinstance(stored, bytes) else str(stored)).split(",")

    if not names:
        uses = model.link_order()
        shared = list(dict.fromkeys(uses))
        names = shared if len(shared) == len(values) else uses
        if len(names) != len(values):
            raise ParametricError(
                f"{path.name} has {len(values)} values, but the design has {len(shared)} linked "
                f"design variables with {len(uses)} uses; pass the names in order")
    elif len(names) != len(values):
        raise ParametricError(
            f"{path.name} has {len(values)} values, but {len(names)} names were given")
    variables, found = model.design_variables(), {}
    for index, name in enumerate(names):
        if name not in variables:
            raise ParametricError(f"'{name}' is not a design variable")
        bounds = variables[name]
        slack = tolerance * (bounds["max"] - bounds["min"])
        if abs(low[index] - bounds["min"]) > slack or abs(high[index] - bounds["max"]) > slack:
            raise ParametricError(f"entry {index} of {path.name} has other bounds than '{name}'")
        if name in found and abs(found[name] - values[index]) > slack:
            raise ParametricError(
                f"Moris moved the uses of '{name}' apart ({found[name]:g} and {values[index]:g}), "
                "so one dimension cannot describe the result")
        found.setdefault(name, values[index])
    return found
