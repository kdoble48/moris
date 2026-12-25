"""Command line: PYTHONPATH=tools python -m moris_cad.sketch --help"""

import argparse
import json
import sys

from . import tools


def _setting(text: str) -> tuple[str, float]:
    name, _, value = text.partition("=")
    try:
        return name, float(value)
    except ValueError:
        raise argparse.ArgumentTypeError(f"'{text}' is not of the form name=number") from None


def _size(text: str) -> float | dict:
    """A number, or the name of a dimension."""
    try:
        return float(text)
    except ValueError:
        return {"$param": text}


def main(arguments: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="moris_cad.sketch", description="Constrained 2D sketches")
    commands = parser.add_subparsers(dest="command", required=True)

    check = commands.add_parser("check", help="solve a sketch and explain its constraints")
    check.add_argument("sketch")
    check.add_argument("--set", type=_setting, action="append", default=[], metavar="NAME=VALUE")
    check.add_argument("--solved", help="save the solved sketch here")
    check.add_argument("--picture", help="save an SVG picture here")

    for name in ("extrude", "revolve", "outline"):
        command = commands.add_parser(name, help=f"{name} a sketch into a design file")
        command.add_argument("design")
        command.add_argument("id", help="id of the solid in the design")
        command.add_argument("sketch")
        command.add_argument("--tolerance", type=float)
        command.add_argument("--material")
        if name == "extrude":
            command.add_argument("--height", type=_size, required=True)
            command.add_argument("--symmetric", action="store_true")
        if name == "revolve":
            command.add_argument("--axis", required=True, help="id of a line in the sketch")
            command.add_argument("--angle", type=_size, default=360.0)

    remake = commands.add_parser("rebuild", help="change dimensions and remake the solids")
    remake.add_argument("design")
    remake.add_argument("--set", type=_setting, action="append", default=[], metavar="NAME=VALUE")

    options = vars(parser.parse_args(arguments))
    command = options.pop("command")
    if command == "check":
        result = tools.sketch_check(
            options["sketch"], dict(options["set"]), options["solved"], options["picture"]
        )
    elif command == "rebuild":
        result = tools.sketch_rebuild(options["design"], dict(options["set"]))
    else:
        paths = {
            "design_path": options.pop("design"),
            "solid_id": options.pop("id"),
            "sketch_path": options.pop("sketch"),
        }
        result = tools.TOOLS[f"sketch_{command}"](**paths, **options)
    print(json.dumps(result, indent=2))
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
