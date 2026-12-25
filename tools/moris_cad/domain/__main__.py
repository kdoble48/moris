"""Command line: ``python -m moris_cad.domain propose|check|xml|preview design.json``."""

from __future__ import annotations

import argparse
import json
import sys

from . import tools


def main(arguments=None) -> int:
    parser = argparse.ArgumentParser(prog="python -m moris_cad.domain", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    def command(name, text, memory=True):
        sub = commands.add_parser(name, help=text, description=text)
        sub.add_argument("design", help="design.json")
        if memory:
            sub.add_argument("--memory-gb", type=float, default=8.0, help="refuse grids above this (8)")
            sub.add_argument("--memory-model", help="calibrated memory model (JSON)")
        return sub

    sub = command("propose", "propose a grid")
    sub.add_argument("--cell", type=float, help="cell size at the surface")
    sub.add_argument("--order", type=int, choices=(1, 2, 3), help="B-spline order")
    sub.add_argument("--save", action="store_true", help="write the grid into the design file")
    command("check", "check the grid in the design file")
    sub = command("xml", "write the mesh generator input")
    sub.add_argument("output", help="XML file to write")
    sub = command("preview", "show the grid in a Blender file", memory=False)
    sub.add_argument("blend", help=".blend file to write")
    sub.add_argument("--image", help="PNG file to render")

    a = parser.parse_args(arguments)
    try:
        if a.command == "propose":
            result = tools.propose_grid(a.design, a.memory_gb, a.cell, a.order, a.save, a.memory_model)
        elif a.command == "check":
            result = tools.check_grid(a.design, a.memory_gb, a.memory_model)
        elif a.command == "xml":
            result = tools.write_meshgen_xml(a.design, a.output, a.memory_gb, a.memory_model)
        else:
            result = tools.preview_grid(a.design, a.blend, a.image)
    except (ValueError, OSError, MemoryError, ImportError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(json.dumps(result, indent=2))
    return 1 if result.get("status") == "refused" else 0


if __name__ == "__main__":
    sys.exit(main())
