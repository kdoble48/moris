"""``PYTHONPATH=tools python -m moris_cad.regions <command> design.json``"""

from __future__ import annotations

import argparse
import json
import sys

from . import tools


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m moris_cad.regions", description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    check = sub.add_parser("check", help="count the faces each region selects")
    check.add_argument("design")
    plan = sub.add_parser("plan", help="write helper geometries, phase table and side-set names")
    plan.add_argument("design")
    plan.add_argument("--out", default="", help="folder for helper OBJ files and regions_plan.json")
    plan.add_argument("--thickness", type=float, default=0.0, help="helper offset; default 2.5 background elements")
    plan.add_argument("--strategy", choices=["offset_volume", "half_space"], default="offset_volume")
    plan.add_argument("--no-update", action="store_true", help="do not add the helpers to the design file")
    names = sub.add_parser("names", help="print side-set names from a saved plan")
    names.add_argument("plan")
    args = parser.parse_args(argv)
    try:
        if args.command == "check":
            result = tools.check_regions(args.design)
            code = 0 if result["ok"] else 1
        elif args.command == "plan":
            result = tools.plan_region_helpers(args.design, args.out, args.thickness, args.strategy,
                                               update_design=not args.no_update)
            code = 0 if result["accuracy"] in (None, 1.0) else 2
        else:
            result = tools.side_sets_for_regions(args.plan)
            code = 0
    except (ValueError, OSError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2))
    return code


if __name__ == "__main__":
    sys.exit(main())
