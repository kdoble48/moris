"""Reads the parts of ``design.json`` that a case needs, with ``$param`` references resolved."""

from __future__ import annotations

import json
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

from .errors import CaseError


class Variable(float):
    """A dimension that the optimizer may change. It counts as its first value; arithmetic gives plain numbers."""

    def __new__(cls, name: str, value: float, low: float, high: float) -> Variable:
        self = super().__new__(cls, value)
        self.name, self.low, self.high = name, float(low), float(high)
        return self


@dataclass(frozen=True)
class Domain:
    """The background grid."""

    origin: tuple[float, ...]
    size: tuple[float, ...]
    elements: tuple[int, ...]
    initial_refinement: int
    interface_refinement: int

    @property
    def upper(self) -> tuple[float, ...]:
        return tuple(o + s for o, s in zip(self.origin, self.size))

    @property
    def cell(self) -> tuple[float, ...]:
        """Edge lengths of the smallest cells."""
        level = 2 ** (self.initial_refinement + self.interface_refinement)
        return tuple(s / n / level for s, n in zip(self.size, self.elements))


@dataclass(frozen=True)
class Design:
    """A resolved design. ``data`` is the original document with every ``$param`` replaced by its value."""

    data: dict
    folder: Path
    dimension: int
    domain: Domain
    # The design variables by name, if they were asked for. ``data`` holds them where the document refers to them.
    variables: dict[str, Variable] = field(default_factory=dict)

    @property
    def name(self) -> str:
        return self.data["name"]

    @property
    def units(self) -> str:
        return self.data["units"]

    @property
    def solids(self) -> dict[str, dict]:
        return {solid["id"]: solid for solid in self.data["solids"]}

    @property
    def csg(self) -> str | dict:
        """The CSG tree. Without one, all solids are joined."""
        return self.data.get("csg") or {"op": "union", "args": list(self.solids)}


def load_design(source: str | Path | Mapping, folder: str | Path | None = None, variables: bool = False) -> Design:
    """Load a design from a path or an already parsed document. ``folder`` is what mesh paths are relative to.

    ``variables`` keeps the parameters marked with ``design_variable`` as :class:`Variable` instead of plain numbers.
    """
    if isinstance(source, Mapping):
        document, base = source, Path(folder or ".")
    else:
        path = Path(source)
        try:
            document = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise CaseError(f"cannot read design {path}: {error}") from error
        base = Path(folder) if folder else path.parent
    if not isinstance(document, Mapping) or document.get("schema") != "moris-cad/1":
        raise CaseError("the design must have \"schema\": \"moris-cad/1\"")
    for key in ("name", "units", "dimension", "solids", "domain"):
        if not document.get(key):
            raise CaseError(f"the design has no {key!r}")
    parameters = document.get("parameters", {})
    values = {name: entry["value"] for name, entry in parameters.items()}
    found = _variables(parameters) if variables else {}
    values.update(found)
    data = _resolve({key: value for key, value in document.items() if key != "parameters"}, values)
    dimension = data["dimension"]
    if dimension not in (2, 3):
        raise CaseError(f"dimension must be 2 or 3, not {dimension!r}")
    ids = [solid["id"] for solid in data["solids"]]
    if len(set(ids)) != len(ids):
        raise CaseError("solid ids must be unique")
    return Design(data, base.resolve(), dimension, _domain(data["domain"], dimension), found)


def _variables(parameters: Mapping[str, Mapping]) -> dict[str, Variable]:
    """The parameters that the optimizer may change."""
    found = {}
    for name, entry in parameters.items():
        if not entry.get("design_variable"):
            continue
        if "min" not in entry or "max" not in entry or not entry["min"] <= entry["value"] <= entry["max"]:
            raise CaseError(f"design variable {name!r} needs a min and a max, with its value between them")
        if "," in name:
            raise CaseError(f"design variable {name!r}: the name must not contain a comma")
        found[name] = Variable(name, entry["value"], entry["min"], entry["max"])
    for name, entry in parameters.items():
        # The case has the value of an expression, so the dimension would stay where it is.
        used = sorted(set(re.findall(r"[^\W\d]\w*", str(entry.get("expr") or ""))) & set(found))
        if used:
            raise CaseError(f"dimension {name!r} is computed from design variable {used[0]!r}, which a case cannot follow")
    return found


def _resolve(node: object, values: Mapping[str, float]) -> object:
    if isinstance(node, Mapping):
        if set(node) == {"$param"}:
            if node["$param"] not in values:
                raise CaseError(f"unknown parameter {node['$param']!r}")
            return values[node["$param"]]
        return {key: _resolve(value, values) for key, value in node.items()}
    if isinstance(node, list):
        return [_resolve(value, values) for value in node]
    return node


def vector(value: object, dimension: int, what: str) -> tuple[float, ...]:
    """The first ``dimension`` entries of ``value`` as floats."""
    if not isinstance(value, (list, tuple)) or len(value) < dimension:
        raise CaseError(f"{what} needs {dimension} numbers")
    try:
        return tuple(entry if isinstance(entry, Variable) else float(entry) for entry in value[:dimension])
    except (TypeError, ValueError) as error:
        raise CaseError(f"{what} needs {dimension} numbers") from error


def _domain(data: Mapping, dimension: int) -> Domain:
    size = vector(data.get("size"), dimension, "domain.size")
    elements = tuple(int(entry) for entry in vector(data.get("elements"), dimension, "domain.elements"))
    if min(size) <= 0 or min(elements) < 1:
        raise CaseError("domain.size and domain.elements must be positive")
    return Domain(vector(data.get("origin"), dimension, "domain.origin"), size, elements,
                  int(data.get("initial_refinement", 0)), int(data.get("interface_refinement", 0)))
