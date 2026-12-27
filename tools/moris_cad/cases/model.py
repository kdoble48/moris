"""A Moris input as data: parameter blocks plus the C++ functions they refer to."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

MODULES = ("OPT", "HMR", "XTK", "GEN", "FEM", "SOL", "MSI", "VIS", "MORISGENERAL")


@dataclass(frozen=True)
class Enum:
    """A C++ enum value, such as ``fem::IWG_Type::STRUC_LINEAR_BULK``."""

    scope: str
    value: str

    @property
    def enum(self) -> str:
        return self.scope.split("::")[-1]


@dataclass(frozen=True)
class Vec:
    """A ``Vector< T >`` value. ``type`` is ``real``, ``uint`` or ``std::string``."""

    type: str
    values: tuple


@dataclass(frozen=True)
class Pair:
    """A ``std::pair< std::string, std::string >`` value."""

    first: str
    second: str


@dataclass
class ParameterBlock:
    """One parameter list. ``submodule`` is None for a module's general list."""

    module: str
    submodule: str | None = None
    parameters: dict[str, object] = field(default_factory=dict)
    type: Enum | None = None

    @property
    def label(self) -> str:
        return self.module + (f".{self.submodule}" if self.submodule else "")


@dataclass
class Case:
    """Everything needed to write one input file."""

    name: str
    template: str
    dimension: int
    blocks: list[ParameterBlock] = field(default_factory=list)
    functions: list[str] = field(default_factory=list)
    # Own function -> the function in Moris that does the same, and its parameters. For input without a compiler.
    built_in: dict[str, tuple[str, str]] = field(default_factory=dict)
    # Objective and constraints as formulas of the criteria, if they can be written like that.
    formulas: dict[str, str] = field(default_factory=dict)
    legacy_fem: bool = True
    warnings: list[str] = field(default_factory=list)
    regions: list[dict] = field(default_factory=list)
    phases: dict[int, str] = field(default_factory=dict)
    outputs: list[dict] = field(default_factory=list)
    # Names of the numbers in the "IQI values" line of the Moris log, in order.
    criteria: list[str] = field(default_factory=list)
    # The dimensions that an optimization changes, in the order of the vector of design variables.
    design_variables: list[dict] = field(default_factory=list)
    # File name in the output directory -> source path of files the run reads.
    files: dict[str, str] = field(default_factory=dict)
    # File name in the output directory -> content of files that are written for this case.
    contents: dict[str, str] = field(default_factory=dict)
    # Paths of the mesh files of the design, which must not be overwritten.
    sources: list[str] = field(default_factory=list)

    def add(self, module: str, submodule: str | None = None, *, type: Enum | None = None,
            **parameters: object) -> ParameterBlock:
        """Append a parameter block and return it."""
        block = ParameterBlock(module, submodule, parameters, type)
        self.blocks.append(block)
        return block

    def find(self, module: str, submodule: str | None = None) -> list[ParameterBlock]:
        """All blocks of one submodule, in order."""
        return [block for block in self.blocks if (block.module, block.submodule) == (module, submodule)]


_NAMED = {"PROPERTIES": "property_name", "CONSTITUTIVE_MODELS": "constitutive_name",
          "STABILIZATION": "stabilization_name", "IQI": "IQI_name"}
_REFERENCES = {"properties": "PROPERTIES", "leader_properties": "PROPERTIES", "follower_properties": "PROPERTIES",
               "leader_constitutive_models": "CONSTITUTIVE_MODELS", "stabilization_parameters": "STABILIZATION"}
FUNCTION_KEYS = ("value_function", "field_function_name", "sensitivity_function_name", "TSA_Output_Criteria")


def check_references(case: Case) -> list[str]:
    """Problems with names that one block uses and another should define."""
    defined = {key: {block.parameters[name] for block in case.find("FEM", key)} for key, name in _NAMED.items()}
    functions = set(re.findall(r"^(\w+)\(", "\n".join(case.functions), re.M))
    problems = []
    for block in case.blocks:
        for name, value in block.parameters.items():
            if name in _REFERENCES and block.module == "FEM":
                used = [item.split(",")[0].strip() for item in str(value).split(";") if item.strip()]
                problems += [f"{block.label}.{name}: {item} is not defined" for item in used
                             if item not in defined[_REFERENCES[name]]]
            if name in FUNCTION_KEYS and value and value not in functions:
                problems.append(f"{block.label}.{name}: function {value} is not defined")
            if name in ("IQI_Names", "IQI_types"):
                used = value.values if isinstance(value, Vec) else str(value).split(",")
                problems += [f"{block.label}.{name}: {item} is not defined" for item in used
                             if item not in defined["IQI"]]
    return problems
