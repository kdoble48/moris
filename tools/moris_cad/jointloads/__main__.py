"""Command line: PYTHONPATH=tools python -m moris_cad.jointloads <command> ..."""

import argparse
import json
import sys
from pathlib import Path

from . import tools
from .document import JointsError


def main(arguments=None):
    parser = argparse.ArgumentParser(
        prog="python -m moris_cad.jointloads",
        description="Read the force and moment at each joint of a part from a Moris result.",
    )
    commands = parser.add_subparsers(dest="command", required=True)
    text = "Write the joint loads file of one load case."
    sub = commands.add_parser("export", help=text, description=text)
    sub.add_argument("joints", help="joints file: where each joint holds the part")
    sub.add_argument("--result", required=True, help="Exodus result of the Moris run")
    sub.add_argument("--output", "-o", metavar="FILE", help="joint loads file to write; without it, only the table is printed")
    sub.add_argument("--iteration", type=int, help="optimization iteration to read; default: the last one")
    sub.add_argument("--run-json", metavar="FILE", help="run.json that Moris wrote, for the run status")
    sub.add_argument("--moris-input", metavar="FILE", help="Moris input file, for the fingerprint")
    sub.add_argument("--moris-log", metavar="FILE", help="log that Moris printed, for its version and run time")
    sub.add_argument("--moris-version", help="Moris version, if there is no log")
    sub.add_argument("--run-seconds", type=float, help="run time in seconds, if there is no log")
    sub.add_argument("--tolerance", type=float, help="balance limit as a share; default: from the joints file, or 0.001")
    sub.add_argument("--json", action="store_true", help="print the joint loads as JSON instead of a table")
    text = "Check a joint loads file: schema, status and balance."
    sub = commands.add_parser("check", help=text, description=text)
    sub.add_argument("loads")
    sub.add_argument("--tolerance", type=float, help="your own balance limit as a share; default: the limit in the file")
    text = "Print a joint loads file as a table."
    sub = commands.add_parser("table", help=text, description=text)
    sub.add_argument("loads")
    options = parser.parse_args(arguments)

    try:
        if options.command == "export":
            document = tools.export_joint_loads(
                options.joints,
                options.result,
                options.output,
                iteration=options.iteration,
                run_json=options.run_json,
                moris_input=options.moris_input,
                moris_log=options.moris_log,
                moris_version=options.moris_version,
                run_seconds=options.run_seconds,
                tolerance=options.tolerance,
            )
            print(json.dumps(document, indent=1) if options.json else tools.joint_loads_table(document))
            return 0 if document["status"] == "ok" else 1
        if options.command == "check":
            result = tools.check_joint_loads(options.loads, options.tolerance)
            print(json.dumps(result, indent=1))
            return 0 if result["passed"] else 1
        print(tools.joint_loads_table(json.loads(Path(options.loads).read_text())))
        return 0
    except (JointsError, OSError, json.JSONDecodeError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
