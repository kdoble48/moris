"""Command line: ``python -m moris_cad.reconstruct result.exo out --blocks 'HMR_dummy_*_p1'``."""

from __future__ import annotations

import argparse
import json
import sys

from .exodus import ReconstructError
from .pipeline import Options, reconstruct
from .tools import list_result_blocks


def main(arguments: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="moris_cad.reconstruct", description=__doc__)
    parser.add_argument("result", help="Exodus file")
    parser.add_argument("output", nargs="?", help="output folder; leave it out to list the blocks")
    parser.add_argument("--blocks", nargs="+", help="names or wildcards of the solid blocks")
    parser.add_argument("--design", help="design.json with marked regions")
    parser.add_argument("--hold", nargs="+", default=[], metavar="SIDE_SET", help="side sets to keep in place")
    parser.add_argument("--field", help="keep only elements where this field reaches the threshold")
    parser.add_argument("--threshold", type=float, default=Options.threshold)
    parser.add_argument("--step", type=int, default=Options.step)
    parser.add_argument("--thickness", type=float, help="extrude a 2D result to this thickness")
    parser.add_argument("--units", help="unit of the coordinates: m, cm, mm, um, in or ft")
    parser.add_argument("--smooth", type=int, default=Options.smooth_iterations, help="smoothing iterations")
    parser.add_argument("--no-shapes", action="store_true", help="do not fit planes and cylinders")
    parser.add_argument("--min-thickness", type=float)
    parser.add_argument("--max-volume-change", type=float, default=Options.max_volume_change, help="fraction")
    parser.add_argument("--max-deviation", type=float, default=Options.max_deviation_elements, help="in elements")
    parser.add_argument("--build-direction", type=float, nargs=3, default=Options.build_direction)
    parser.add_argument("--quads", type=int, metavar="COUNT", help="also write a quad mesh (needs bpy)")
    options = parser.parse_args(arguments)
    try:
        if options.output is None:
            print(json.dumps(list_result_blocks(options.result), indent=2))
            return 0
        report = reconstruct(
            options.result,
            options.output,
            options.design,
            Options(
                blocks=options.blocks,
                field_name=options.field,
                threshold=options.threshold,
                step=options.step,
                units=options.units,
                thickness=options.thickness,
                hold_side_sets=options.hold,
                smooth_iterations=options.smooth,
                fit_shapes=not options.no_shapes,
                min_thickness=options.min_thickness,
                max_volume_change=options.max_volume_change,
                max_deviation_elements=options.max_deviation,
                build_direction=tuple(options.build_direction),
            ),
        )
        if options.quads:
            from .quad_bpy import quad_remesh

            obj = report["files"]["obj"]
            print(json.dumps(quad_remesh(obj, obj.replace(".obj", ".quads.obj"), options.quads)))
    except (ReconstructError, ImportError, OSError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    keys = ("ok", "checks", "triangles", "volume", "deviation", "topology", "warnings", "files")
    print(json.dumps({key: report[key] for key in keys}, indent=2))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
