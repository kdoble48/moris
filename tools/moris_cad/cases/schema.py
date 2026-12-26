"""Reads the parameter names and enums that Moris defines, straight from its source.

``projects/PRM/src`` builds every parameter list in small factory functions. This module parses those
functions, so a generated case can be checked against the checkout it will run on, without a build.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

from .errors import CaseError
from .model import Case, Enum

# (module, submodule) -> factory function. A block's `type` picks the switch case inside the factory.
FACTORIES = {
    ("OPT", None): "create_opt_problem_parameter_list",
    ("OPT", "ALGORITHMS"): "create_optimization_algorithm_parameter_list",
    ("HMR", None): "create_hmr_parameter_list",
    ("HMR", "LAGRANGE_MESHES"): "create_lagrange_mesh_parameter_list",
    ("HMR", "BSPLINE_MESHES"): "create_bspline_mesh_parameter_list",
    ("XTK", None): "create_xtk_parameter_list",
    ("GEN", None): "create_gen_parameter_list",
    ("GEN", "GEOMETRIES"): "create_level_set_geometry_parameter_list",
    ("FEM", "PROPERTIES"): "create_property_parameter_list",
    ("FEM", "CONSTITUTIVE_MODELS"): "create_constitutive_model_parameter_list",
    ("FEM", "STABILIZATION"): "create_stabilization_parameter_parameter_list",
    ("FEM", "IWG"): "create_IWG_parameter_list",
    ("FEM", "IQI"): "create_IQI_parameter_list",
    ("FEM", "COMPUTATION"): "create_computation_parameter_list",
    ("SOL", "LINEAR_ALGORITHMS"): "create_linear_algorithm_parameter_list",
    ("SOL", "LINEAR_SOLVERS"): "create_linear_solver_parameter_list",
    ("SOL", "NONLINEAR_ALGORITHMS"): "create_nonlinear_algorithm_parameter_list",
    ("SOL", "NONLINEAR_SOLVERS"): "create_nonlinear_solver_parameter_list",
    ("SOL", "TIME_SOLVER_ALGORITHMS"): "create_time_solver_algorithm_parameter_list",
    ("SOL", "TIME_SOLVERS"): "create_time_solver_parameter_list",
    ("SOL", "SOLVER_WAREHOUSE"): "create_solver_warehouse_parameterlist",
    ("SOL", "PRECONDITIONERS"): "create_preconditioner_parameter_list",
    ("MSI", None): "create_msi_parameter_list",
    ("VIS", None): "create_vis_parameter_list",
}

# The factory for a geometry without a field type.
SURFACE_MESH_FACTORY = "create_surface_mesh_geometry_parameter_list"

_INSERT = re.compile(r'\.\s*insert(?:_enum)?\s*(?:<[^>()]*>)?\s*\(\s*"([^"]+)"')
_CALL = re.compile(r"\b(create_\w+|insert_\w*parameters)\s*\(")
_CASE = re.compile(r"\bcase\s+\(?\s*([\w:]+)\s*\)?\s*:(?!:)")


@dataclass
class _Function:
    always: str
    cases: dict[str, str] = field(default_factory=dict)


def find_moris_root(start: str | os.PathLike | None = None) -> Path | None:
    """The Moris checkout: ``start``, else ``$MORISROOT``, else the checkout this file is in."""
    if start is not None:
        root = Path(start)
        if not (root / "projects/PRM/src").is_dir():
            raise CaseError(f"{root} is not a Moris checkout: projects/PRM/src is missing")
        return root.resolve()
    candidates = [Path(os.environ["MORISROOT"])] if os.environ.get("MORISROOT") else []
    candidates += Path(__file__).resolve().parents
    return next((path for path in candidates if (path / "projects/PRM/src").is_dir()), None)


def _strip_comments(text: str) -> str:
    pattern = re.compile(r'"(?:\\.|[^"\\])*"|//[^\n]*|/\*.*?\*/', re.S)
    return pattern.sub(lambda match: match[0] if match[0].startswith('"') else " ", text)


def _block(text: str, start: int) -> tuple[str, int]:
    """The text between the brace at ``start`` and its partner, and the position after it."""
    depth = 0
    for match in re.compile(r'"(?:\\.|[^"\\])*"|[{}]').finditer(text, start):
        if match[0] == "{":
            depth += 1
        elif match[0] == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1 : match.start()], match.end()
    raise CaseError("unbalanced braces in a Moris header")


def _split_switch(body: str) -> _Function:
    switch = re.search(r"\bswitch\s*\([^{]*\{", body)
    if not switch:
        return _Function(body)
    inside, end = _block(body, switch.end() - 1)
    function = _Function(body[: switch.start()] + body[end:])
    labels = list(_CASE.finditer(inside))
    for position, label in enumerate(labels):
        # A case without `break` or `return` falls through, so read on until one is found.
        text = ""
        for follower in range(position, len(labels)):
            stop = labels[follower + 1].start() if follower + 1 < len(labels) else len(inside)
            text += inside[labels[follower].end() : stop]
            if re.search(r"\b(break|return)\b", text):
                break
        function.cases[label[1].split("::")[-1]] = text.split("default", 1)[0]
    return function


class Schema:
    """Parameter names and enum values of one Moris checkout."""

    def __init__(self, root: Path):
        self.root = root
        self._functions: dict[str, _Function] = {}
        self._enums: dict[str, set[str]] = {}
        for path in sorted((root / "projects/PRM/src").glob("fn_PRM_*")):
            if path.suffix in (".hpp", ".cpp"):
                text = _strip_comments(path.read_text(errors="replace"))
                self._read_functions(text)
                self._read_enums(text)
        for path in sorted((root / "projects/PRM/ENM/src").glob("*.hpp")):
            if "macros" not in path.name:
                self._read_enums(_strip_comments(path.read_text(errors="replace")))

    def _read_functions(self, text: str) -> None:
        for match in re.finditer(r"\b(create_\w+|insert_\w+)\s*\(([^;{}()]*)\)\s*\{", text):
            body, _ = _block(text, match.end() - 1)
            self._functions[match[1]] = _split_switch(body)

    def _read_enums(self, text: str) -> None:
        for match in re.finditer(r"\benum\s+(?:class\s+)?(\w+)[^{;]*\{([^}]*)\}", text):
            self._add_enum(match[1], match[2])
        for match in re.finditer(r"\bENUM_MACRO\s*\(\s*(\w+)\s*,([^)]*)\)", text):
            self._add_enum(match[1], match[2])

    def _add_enum(self, name: str, values: str) -> None:
        names = (value.split("=")[0].strip() for value in values.split(","))
        self._enums.setdefault(name, set()).update(value for value in names if value)

    def names(self, factory: str, kind: str | None = None) -> set[str]:
        """Every parameter name that ``factory`` inserts for the switch case ``kind``."""
        if factory not in self._functions:
            raise CaseError(f"projects/PRM/src has no function {factory}; this Moris version is not supported")
        return self._names(factory, kind, set())

    def _names(self, factory: str, kind: str | None, seen: set[str]) -> set[str]:
        function = self._functions.get(factory)
        if function is None or factory in seen:
            return set()
        text = function.always + function.cases.get(kind or "", "")
        found = set(_INSERT.findall(text))
        for called in _CALL.findall(text):
            found |= self._names(called, kind, seen | {factory})
        return found

    def has_case(self, factory: str, kind: str) -> bool:
        """Whether ``factory`` or anything it calls has a switch case ``kind``."""
        pending, seen = [factory], set()
        while pending:
            name = pending.pop()
            function = self._functions.get(name)
            if function is None or name in seen:
                continue
            seen.add(name)
            if kind in function.cases:
                return True
            pending += _CALL.findall(function.always)
        return False

    def enum_values(self, name: str) -> set[str]:
        """The values of an enum such as ``IWG_Type``."""
        return self._enums.get(name, set())


@lru_cache(maxsize=4)
def load_schema(root: Path) -> Schema:
    """Parse the checkout at ``root`` once."""
    return Schema(root)


def check_names(case: Case, schema: Schema) -> list[str]:
    """Problems with parameter names, types and enum values. Empty when all exist in Moris."""
    problems = []
    for block in case.blocks:
        surface_mesh = block.submodule == "GEOMETRIES" and block.type is None
        factory = SURFACE_MESH_FACTORY if surface_mesh else FACTORIES[(block.module, block.submodule)]
        kind = block.type.value if block.type else None
        if kind and not schema.has_case(factory, kind):
            problems.append(f"{block.label}: {factory} has no case {kind}")
        known = schema.names(factory, kind)
        for name, value in block.parameters.items():
            if name not in known:
                problems.append(f"{block.label}: {factory} has no parameter {name!r}")
            problems += _check_enum(f"{block.label}.{name}", value, schema)
        if block.type:
            problems += _check_enum(block.label, block.type, schema)
    return problems


def _check_enum(where: str, value: object, schema: Schema) -> list[str]:
    if isinstance(value, Enum) and value.value not in schema.enum_values(value.enum):
        return [f"{where}: {value.enum} has no value {value.value}"]
    return []
