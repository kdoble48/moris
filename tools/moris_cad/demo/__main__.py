"""Run the demo: ``python -m moris_cad.demo WORKDIR``."""

import argparse
import sys

from .pipeline import SIZE, run_demo


def main() -> int:
    parser = argparse.ArgumentParser(prog="moris_cad.demo", description=__doc__)
    parser.add_argument("workdir")
    parser.add_argument("--hole-radius", type=float, default=SIZE["hole_radius"], help="mm")
    parser.add_argument("--element-size", type=float, default=2.0, help="mm")
    parser.add_argument("--backend", choices=["bpy", "socket"], default="bpy")
    parser.add_argument("--timeout", type=float, help="time limit for Moris in seconds")
    options = parser.parse_args()
    report = run_demo(
        options.workdir,
        hole_radius=options.hole_radius,
        element_size=options.element_size,
        backend=options.backend,
        timeout=options.timeout,
    )

    model, moris, shown = report["model"], report["moris"], report["shown"]
    print(f"Modeled in Blender: {model['triangles']} triangles, {model['expected_volume']:.0f} mm3")
    print(f"Exported: {report['design']}")
    if shown is None:
        print(f"Not meshed: {moris['message']}")
        return 1
    print(f"Meshed by Moris in {moris['seconds']:.0f} s: {shown['elements']} elements in the solid")
    print(f"Volume of the mesh: {shown['volume']:.0f} mm3 ({shown['volume_error']:+.2%})")
    if abs(shown["volume_error"]) > 0.05:
        print("The volume is off by more than 5%, so check the shape. See demo/NOTES.md.")
    print(f"Shown in Blender: {shown['image'] or 'collection Moris result'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
