"""Command line: ``python -m moris_cad.cases design.json --template linear_elasticity --out run``."""

from __future__ import annotations

import argparse
import json
import shlex
import sys

from .build import build_case, compile_case
from .errors import CaseError
from .templates import DESCRIPTIONS


def main(arguments: list[str] | None = None) -> int:
    """Run the command line and return the exit code."""
    parser = argparse.ArgumentParser(prog="python -m moris_cad.cases", description="Write a Moris input for a design.")
    parser.add_argument("design", help="path to design.json")
    parser.add_argument("--template", required=True, choices=DESCRIPTIONS)
    parser.add_argument("--out", required=True, help="folder for the case")
    parser.add_argument("--material", help="use this material instead of the design's")
    parser.add_argument("--option", action="append", default=[], metavar="NAME=VALUE", help="template option, as JSON")
    parser.add_argument("--moris-root", help="checkout to check names against (default: $MORISROOT, or this checkout)")
    parser.add_argument("--xml", action="store_true", help="write an XML file, which Moris runs without a compiler")
    parser.add_argument("--compile", metavar="COMMAND", help="also compile, with this compiler and its flags")
    args = parser.parse_args(arguments)
    try:
        manifest = build_case(args.template, args.design, args.out, dict(map(_option, args.option)), args.material,
                              args.moris_root, args.xml)
        if args.compile:
            compile_case(args.out, shlex.split(args.compile))
    except CaseError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(json.dumps(manifest, indent=2))
    return 0


def _option(text: str) -> tuple[str, object]:
    name, separator, value = text.partition("=")
    if not separator:
        raise CaseError(f"--option needs NAME=VALUE, not {text!r}")
    try:
        return name, json.loads(value)
    except json.JSONDecodeError:
        return name, value


if __name__ == "__main__":
    sys.exit(main())
