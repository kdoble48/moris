"""Command line: PYTHONPATH=tools python -m moris_cad.measure <command> design.json"""

import argparse
import json
import sys
from pathlib import Path

from manifold3d import ManifoldError

from . import tools
from .design import DesignError


def _reference(text):
    """A solid id, or JSON for a point, Boolean tree or face patch."""
    return json.loads(text) if text[:1] in "[{" else text


def main(arguments=None):
    parser = argparse.ArgumentParser(prog="python -m moris_cad.measure", description="Measure and check a design.")
    commands = parser.add_subparsers(dest="command", required=True)

    def command(name, text):
        sub = commands.add_parser(name, help=text, description=text)
        sub.add_argument("design")
        sub.add_argument("--set", action="append", default=[], metavar="NAME=VALUE", help="try a parameter value")
        sub.add_argument("--output", metavar="FILE", help="also save the result as JSON")
        return sub

    command("properties", "Volume, area, mass and inertia.").add_argument("--solid", type=_reference)
    sub = command("distance", "Shortest distance between two solids, points or face patches.")
    sub.add_argument("first", type=_reference)
    sub.add_argument("second", type=_reference)
    sub = command("thickness", "Thinnest walls, or narrowest gaps.")
    sub.add_argument("--solid", type=_reference)
    sub.add_argument("--gaps", action="store_true")
    command("check", "Check the rules in the design file.")
    sub = command("compare", "Compare the design with a Moris mesh.")
    sub.add_argument("mesh")
    sub.add_argument("--blocks", nargs="+")
    sub.add_argument("--tolerance", type=float, default=0.02)
    sub = commands.add_parser("draw", help="Write a Blender script that draws a saved result.")
    sub.add_argument("result")
    sub.add_argument("script")
    sub.add_argument("--scale", type=float, default=1.0)
    options = parser.parse_args(arguments)

    try:
        if options.command == "draw":
            result = tools.annotation_script(options.result, options.script, options.scale)
        else:
            pairs = (text.partition("=") for text in options.set)
            parameters = {name: float(value) for name, _, value in pairs}
            if options.command == "properties":
                result = tools.measure_properties(options.design, options.solid, parameters)
            elif options.command == "distance":
                result = tools.measure_distance(options.design, options.first, options.second, parameters)
            elif options.command == "thickness":
                result = tools.measure_wall_thickness(
                    options.design, options.solid, options.gaps, parameters=parameters
                )
            elif options.command == "check":
                result = tools.check_design(options.design, parameters=parameters)
            else:
                result = tools.compare_with_mesh(
                    options.design, options.mesh, options.blocks, options.tolerance, parameters
                )
        text = json.dumps(result, indent=2)
        if getattr(options, "output", None):
            Path(options.output).write_text(text + "\n", encoding="utf-8")
    except (DesignError, ManifoldError, OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(text)
    return {"fail": 1, "error": 2}.get(result.get("status"), 0)


if __name__ == "__main__":
    sys.exit(main())
