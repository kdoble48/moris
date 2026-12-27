"""Command line: python -m moris_cad.step {inspect,import,select,export}"""

from __future__ import annotations

import argparse
import json
import sys

from .errors import StepError
from .export import export_step
from .importer import import_step, inspect_step, select_faces
from .tessellate import DEFAULT_ANGLE_DEG
from .units import METRES_PER_UNIT


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="moris_cad.step", description="STEP files for Moris CAD")
    commands = parser.add_subparsers(dest="command", required=True)

    inspect = commands.add_parser("inspect", help="describe a STEP file without writing anything")
    load = commands.add_parser("import", help="write design.json, OBJ files and face maps")
    for command in (inspect, load):
        command.add_argument("step")
        command.add_argument("--units", default="m", choices=METRES_PER_UNIT, help="units of the output")
    load.add_argument("out_dir")
    load.add_argument("--grid-size", type=float, help="background element size, in --units")
    load.add_argument("--tolerance", type=float, help="chord tolerance in --units, instead of --grid-size")
    load.add_argument(
        "--angle", type=float, default=DEFAULT_ANGLE_DEG, help="largest turn between facets, degrees"
    )
    load.add_argument("--analytic", action="store_true", help="store simple bodies as primitives")
    load.add_argument("--overwrite", action="store_true", help="replace an existing design.json")

    select = commands.add_parser("select", help="make a region selector from original CAD faces")
    select.add_argument("faces", help="a .faces.json file")
    select.add_argument("--face", type=int, action="append", help="face id; repeat for several")
    select.add_argument("--surface", help="plane, cylinder, cone, sphere, torus, bspline, ...")
    select.add_argument("--radius", type=float)
    select.add_argument("--normal", type=float, nargs=3)
    select.add_argument("--near", type=float, nargs=3, help="a point; keeps only the closest face that matches")

    export = commands.add_parser("export", help="write a design made of primitives as STEP")
    export.add_argument("design")
    export.add_argument("step")

    args = parser.parse_args(argv)
    try:
        if args.command == "inspect":
            result = inspect_step(args.step, args.units)
        elif args.command == "import":
            result = import_step(
                args.step,
                args.out_dir,
                args.grid_size,
                args.units,
                args.tolerance,
                args.angle,
                args.analytic,
                args.overwrite,
            )
        elif args.command == "select":
            result = select_faces(args.faces, args.face, args.surface, args.radius, args.normal, args.near)
        else:
            result = export_step(args.design, args.step)
    except StepError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
