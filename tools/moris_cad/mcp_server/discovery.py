"""Finds the tools that other areas offer through `moris_cad.<area>.tools`."""

import importlib
import importlib.util
import pkgutil
from collections.abc import Callable
from dataclasses import dataclass, field

import moris_cad


@dataclass
class Discovered:
    tools: dict[str, Callable] = field(default_factory=dict)
    # Which area each tool came from.
    areas: dict[str, str] = field(default_factory=dict)
    # Area, or area and tool name, to the reason it was left out.
    skipped: dict[str, str] = field(default_factory=dict)


def discover(found: Discovered, reserved: set[str]) -> None:
    """Add every area's TOOLS to `found`. Names in `reserved` belong to this server."""
    for area in sorted(module.name for module in pkgutil.iter_modules(moris_cad.__path__) if module.ispkg):
        if area == "mcp_server":
            continue
        name = f"moris_cad.{area}.tools"
        try:
            if importlib.util.find_spec(name) is None:
                continue
            tools = importlib.import_module(name).TOOLS
            entries = list(tools.items())
        except (Exception, SystemExit) as error:  # any fault in an area must not stop the server
            found.skipped[area] = f"{type(error).__name__}: {error}"
            continue
        for tool, function in entries:
            if not isinstance(tool, str) or not callable(function):
                found.skipped[f"{area}.{tool}"] = "TOOLS must map names to functions"
            elif tool in reserved or tool in found.tools:
                owner = found.areas.get(tool, "mcp_server")
                found.skipped[f"{area}.{tool}"] = f"the name is already used by {owner}"
            else:
                found.tools[tool] = function
                found.areas[tool] = area
