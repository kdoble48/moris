"""Check a design file: ``python -m moris_cad.core design.json``."""

import argparse
import sys

from .design import DesignError, load_design


def main() -> int:
    parser = argparse.ArgumentParser(prog="moris_cad.core", description="Check a design file.")
    parser.add_argument("design")
    parser.add_argument("--no-files", action="store_true", help="do not look for the mesh files")
    options = parser.parse_args()
    try:
        design = load_design(options.design, check_files=not options.no_files)
    except (DesignError, OSError) as error:
        print(error, file=sys.stderr)
        return 1
    print(f"{design.name}: valid, {len(design.solids)} solids, {len(design.regions)} regions")
    return 0


if __name__ == "__main__":
    sys.exit(main())
