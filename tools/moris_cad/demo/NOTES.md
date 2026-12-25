# Demo: notes

```sh
PYTHONPATH=tools python -m moris_cad.demo WORKDIR
```

The demo models a bracket with two holes in Blender, writes `design.json`, `bracket.obj` and
`meshgen.xml`, meshes the part with Moris, and puts the mesh next to the model in Blender. It
saves `bracket.blend` and `bracket.png`, and compares the volume of the mesh with the exact one.

**Works.** Modeling, export, the grid and the Moris input. Reading an Exodus mesh back into
Blender works on files that the tests write, including hexahedra next to cut elements that are
split into 24 tetrahedra, as XTK does.

**Not tested yet.** Moris itself has not run on this input, because no binary was available. The
tests use a stand-in that writes a block-shaped mesh. The block names (`..._p0` is the solid)
come from reading `cl_XTK_Enriched_Integration_Mesh.cpp`.

**Limits.**

- The export, grid and Exodus code here is the least the demo needs, so that it runs with `core`
  alone. Features 2, 3 and 10 have the general versions.
- The holes are part of the mesh, so Moris cannot optimize their radius.
- The default grid has 4,485 elements of 4 mm. An example in the repository reports about 10 GB
  for 4,913 elements, so try a larger `--element-size` first if memory is short.
