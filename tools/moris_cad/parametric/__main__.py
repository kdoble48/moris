"""Command line: `python -m moris_cad.parametric <command> design.json ...`"""

import argparse
import json
import sys

from . import tools


def main():
    parser = argparse.ArgumentParser(prog="python -m moris_cad.parametric")
    commands = parser.add_subparsers(dest="command", required=True)

    def command(name, text):
        sub = commands.add_parser(name, help=text)
        sub.add_argument("design")
        return sub

    command("list", "show the dimensions")
    rebuild = command("rebuild", "rebuild the design")
    rebuild.add_argument("-o", "--output", default="")
    rebuild.add_argument("--as-mesh", action="store_true", help="write the part as one mesh")
    change = command("set", "change dimensions and rebuild")
    change.add_argument("values", nargs="+", metavar="name=value")
    change.add_argument("-o", "--output", default="")
    table = command("table", "build one variant per row")
    table.add_argument("table")
    table.add_argument("folder")
    apply = command("apply", "read optimized values back")
    apply.add_argument("values")
    apply.add_argument("-o", "--output", default="")
    apply.add_argument("--names", nargs="+")
    options = parser.parse_args()

    if options.command == "list":
        result = tools.parametric_list_dimensions(options.design)
    elif options.command == "rebuild":
        result = tools.parametric_rebuild(options.design, options.output, options.as_mesh)
    elif options.command == "set":
        pairs = [item.partition("=") for item in options.values]
        if not all(separator for _, separator, _ in pairs):
            parser.error("write each change as name=value")
        values = {name.strip(): value.strip() for name, _, value in pairs}
        result = tools.parametric_set_dimensions(options.design, values, options.output)
    elif options.command == "table":
        result = tools.parametric_design_table(options.design, options.table, options.folder)
    else:
        result = tools.parametric_apply_optimized(
            options.design, options.values, options.output, options.names)
    print(json.dumps(result, indent=2))
    return 0 if result["status"] == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
