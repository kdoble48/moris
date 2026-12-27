"""Functions for the MCP server and other tools."""

from __future__ import annotations

import json
import shlex
from dataclasses import asdict

from .build import build_case as _build_case
from .build import compile_case as _compile_case
from .errors import CaseError
from .materials import LIBRARY
from .templates import DESCRIPTIONS, Options


def list_case_templates() -> dict:
    """List the analysis templates, their options with defaults, and the built-in materials in SI units."""
    return {"templates": DESCRIPTIONS, "options": asdict(Options()),
            "materials": {name: asdict(material) for name, material in LIBRARY.items()}}


def build_analysis_case(template: str, design_path: str, output_dir: str, options_json: str = "{}",
                        material: str = "", moris_root: str = "", xml: bool = False) -> dict:
    """Write a complete Moris input for a design file.

    template is one from list_case_templates. options_json is a JSON object with options to change. material
    replaces the material named in the design. moris_root is the checkout to check parameter names against. xml writes an
    XML file, which Moris runs without a compiler, and fails if the case needs functions of its own.
    Returns the files, the run command, the side sets used for each region, and warnings to show the user.
    """
    try:
        options = json.loads(options_json or "{}")
    except json.JSONDecodeError as error:
        raise CaseError(f"options_json is not JSON: {error}") from error
    if not isinstance(options, dict):
        raise CaseError("options_json must be a JSON object")
    return _build_case(template, design_path, output_dir, options, material or None, moris_root or None, xml)


def compile_analysis_case(output_dir: str, compiler_command: str) -> dict:
    """Compile a case that build_analysis_case wrote.

    compiler_command is the compiler with the flags and include paths Moris was built with.
    """
    return {"library": str(_compile_case(output_dir, shlex.split(compiler_command)))}


TOOLS = {
    "list_case_templates": list_case_templates,
    "build_analysis_case": build_analysis_case,
    "compile_analysis_case": compile_analysis_case,
}
