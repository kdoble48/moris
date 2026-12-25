# Demo: notes

```sh
PYTHONPATH=tools python -m moris_cad.demo WORKDIR
```

The demo models a bracket with two holes in Blender, writes `design.json`, `bracket.obj` and
`meshgen.xml`, meshes the part with Moris, and puts the mesh next to the model in Blender. It
saves `bracket.blend` and `bracket.png`, and compares the volume of the mesh with the exact one.

## Results with Moris

Run on 2026-12-25 with a test build of Moris (no Docker, asserts off), volume error of the mesh:

| Element size | `main` (1cc76be) | `main` with PR 108 | Time |
|---|---|---|---|
| 4 mm | -19.9% | -5.3% | 2 s |
| 3 mm | -13.2% | -2.8% | 3 s |
| 2 mm (default) | -9.3% | -0.9% | 5 s |

**Parts with holes need PR 108.** On `main`, Moris decides wrongly whether points level with a
hole are inside the part, and the mesh loses whole pieces. The run still reports success, which is
why the demo compares volumes and warns above 5%. With PR 108 the error shrinks steadily as the
elements do. What remains is mostly rounding of sharp edges, because the shape is interpolated
between grid points.

## Limits

- The export, grid and Exodus code here is the least the demo needs, so that it runs with `core`
  alone. Features 2, 3 and 10 have the general versions.
- The holes are part of the mesh, so Moris cannot optimize their radius.
- The automated tests use a stand-in for Moris that writes a block-shaped mesh.
