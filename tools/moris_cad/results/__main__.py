"""Command line: summarize a Moris result, render it, or prepare it for an open Blender."""

import argparse
import json
import sys
from pathlib import Path

from . import colormap, package, tools


def main(arguments: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m moris_cad.results", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, text in (("info", "print steps, blocks, side sets and field ranges"),
                       ("render", "save pictures and a .blend file"),
                       ("code", "write a package and print the Python to run in an open Blender")):
        command = commands.add_parser(name, help=text, description=text)
        command.add_argument("path", help="Exodus file, or the name given to Moris to get all iterations")
        command.add_argument("--displacement", nargs="+", metavar="FIELD", help="displacement components, if not found by name")
        if name == "info":
            continue
        command.add_argument("-o", "--output", type=Path, default=Path("."), help="output folder")
        command.add_argument("--field", help="field to show")
        command.add_argument("--range", nargs=2, type=float, metavar=("MIN", "MAX"), help="color range")
        command.add_argument("--colors", choices=colormap.names(), default="viridis")
        command.add_argument("--displacement-scale", type=float, default=1.0)
        command.add_argument("--show", choices=("blocks", "side_sets"), default="blocks")
        command.add_argument("--view", choices=("iso", "top", "front", "right"))
        command.add_argument("--frames-per-step", type=int, default=10)
        if name == "render":
            command.add_argument("--step", type=int, default=-1, help="step to render, default the last")
            command.add_argument("--all-steps", action="store_true", help="render every step")
    options = parser.parse_args(arguments)

    try:
        header, arrays = package.build(options.path, options.displacement)
        if options.command == "info":
            print(json.dumps(package.summary(header), indent=2))
            return 0
        folder = options.output.resolve()
        folder.mkdir(parents=True, exist_ok=True)
        packed = folder / f"{header['name']}.npz"
        package.save(packed, header, arrays)
        build = {"field": options.field, "value_range": options.range, "colors": options.colors,
                 "displacement_scale": options.displacement_scale, "show": options.show, "view": options.view,
                 "frames_per_step": options.frames_per_step}
        if options.command == "code":
            print(tools.blender_code(str(packed), {**build, "new_scene": True}), end="")
            return 0
        count = len(header["steps"])
        if not -count <= options.step < count:
            raise ValueError(f"no step {options.step}; the result has {count} steps")
        steps = range(count) if options.all_steps else [options.step % count]
        images = {i: str(folder / (f"{header['name']}_{i:04d}.png" if options.all_steps else f"{header['name']}.png")) for i in steps}
        print(json.dumps(tools.run_background(str(packed), images, str(folder / f"{header['name']}.blend"), build), indent=2))
        return 0
    except (OSError, ValueError, RuntimeError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
