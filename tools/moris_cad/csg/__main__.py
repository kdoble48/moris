"""``PYTHONPATH=tools python -m moris_cad.csg design.json --out build/ [--strategy auto] [--validate]``"""

from __future__ import annotations

import argparse
import json

from .tools import csg_compile, csg_validate


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python -m moris_cad.csg", description="Compile a design's csg tree to Moris GEN parameters.")
    ap.add_argument("design")
    ap.add_argument("--out", default="csg_out")
    ap.add_argument("--strategy", default="auto", choices=["auto", "phase_table", "field_tree"])
    ap.add_argument("--void-phase", default="last", choices=["last", "first"])
    ap.add_argument("--validate", action="store_true", help="also compare with manifold3d")
    a = ap.parse_args(argv)
    result = csg_compile(a.design, a.out, a.strategy, a.void_phase)
    if a.validate:
        result["validation"] = csg_validate(a.design)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
