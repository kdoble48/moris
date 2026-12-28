"""Command line: ``python -m moris_cad.run part.step job.json --out result``."""

from __future__ import annotations

import argparse
import shlex
import sys

from .job import JobError
from .pipeline import run_part
from .report import number


def main(arguments: list[str] | None = None) -> int:
    """Run the command line and return the exit code."""
    parser = argparse.ArgumentParser(prog="python -m moris_cad.run", description="Analyse a STEP part in Moris and write a report.")
    parser.add_argument("step", help="the part, a STEP file")
    parser.add_argument("job", help="the job file: material, loads and supports")
    parser.add_argument("--out", required=True, help="folder for the report and all files")
    parser.add_argument("--processes", type=int, default=1, help="number of MPI processes")
    parser.add_argument("--moris", metavar="COMMAND", help="how to start Moris (default: $MORIS_BIN, or moris)")
    parser.add_argument("--compiler", metavar="COMMAND", help="compiler and flags of Moris, to optimize (default: $MORIS_COMPILER)")
    parser.add_argument("--timeout", type=float, help="time limit for each run of Moris, in seconds")
    parser.add_argument("--overwrite", action="store_true", help="replace the results of an earlier run in the same folder")
    args = parser.parse_args(arguments)
    try:
        report = run_part(args.step, args.job, args.out, command=shlex.split(args.moris) if args.moris else None,
                          compiler=shlex.split(args.compiler) if args.compiler else None, processes=args.processes,
                          overwrite=args.overwrite, timeout=args.timeout, say=lambda text: print(text, flush=True))
    except JobError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    print(_line("Part", report))
    if "geometry" in report.get("optimized", {}):
        print(_line("Unfinished shape, do not use" if report["optimized"]["unfinished"] else "Optimized", report["optimized"]))
    print(f"Report: {args.out}/report.md")
    return 0


def _line(name: str, numbers: dict) -> str:
    return (f"{name}: volume {number(numbers['geometry']['volume']['mesh'])}, largest stress {number(numbers['largest_stress_MPa'])} "
            f"MPa, largest movement {number(numbers['largest_displacement_mm'])} mm, strain energy "
            f"{number(numbers['strain_energy_J'])} J")


if __name__ == "__main__":
    sys.exit(main())
