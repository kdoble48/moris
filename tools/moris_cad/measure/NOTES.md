# Measure and check

Measures a `design.json`, checks its design rules, and compares it with the mesh that Moris made.
Runs without Blender. Results are plain JSON, in the units of the design, with mass in kg.

```sh
pip install -r tools/moris_cad/measure/requirements.txt
export PYTHONPATH=tools
python -m moris_cad.measure properties design.json
python -m moris_cad.measure thickness design.json --gaps
python -m moris_cad.measure distance design.json shaft '[0, 0, 5]'
python -m moris_cad.measure check design.json --set hole_r=0.25 --output report.json
python -m moris_cad.measure compare design.json mesh.exo --blocks '*_p1'
python -m moris_cad.measure draw report.json draw.py   # then run draw.py in Blender
python -m pytest --import-mode=importlib tools/moris_cad/measure
```

The exit code is 0 for a pass, 1 for a failed rule or comparison, and 2 for an error. Agents get
the same functions, plus angle, radius and interference, through `TOOLS` in `tools.py`.

## Added to the design file

Both keys are optional.

```json
"materials": {"steel": {"density": 7850}},
"checks": [
  {"id": "walls", "type": "min_thickness", "value": 0.1},
  {"id": "fit", "type": "min_clearance", "value": 0.01, "solids": ["shaft", "housing"]},
  {"id": "light", "type": "max_mass", "value": 12.0},
  {"id": "print", "type": "fits_in_box", "size": [0.2, 0.2, 0.2], "any_order": true}
]
```

- Density is always in kg/m^3. Without it, mass is `null` and `max_mass` is an error.
- Each rule returns `pass`, `fail` or `error`, with the measured value, a message and a location.
  A rule that cannot be evaluated is an `error` and never a pass.
- `solid` limits a rule to a solid id or a Boolean tree. Entries in `solids` can be trees too.
- Without `solids`, `min_clearance` measures between separate pieces of the final shape. Parts that
  touch merge into one piece, and that is reported as an error.
- `fits_in_box` compares extents along the axes. `origin` fixes the place of the box.

## Accuracy

- Curved primitives are measured as facets with 128 segments per turn. Each result states its
  `tolerance`, which was at most 0.4% of the volume for the primitives in the tests. Rules allow for
  it, so a wall of exactly the limit passes.
- Mesh solids are taken as they are. Open or inside-out meshes are refused with a position.
- Distances are exact for the facets. They agree with `manifold3d` to 1e-15 on random pairs. Two
  spheres of 32,768 triangles each took about 3 seconds.
- Wall thickness uses rays from about 20,000 surface points, and also from every triangle corner and
  every notch. It is a search, so a thin spot much smaller than `sample_spacing`, away from corners
  and notches, can be missed.
- Two faces count as a wall if they are within 30 degrees of parallel. Knife edges sharper than
  that are reported as thin, and blunter ones are not.
- Thicknesses below one millionth of the part size are ignored. `Dragon.obj` has folds of that size.
  Its slightly larger folds do show up as gaps, so a scanned mesh can report tiny gaps.
- `Dragon.obj`, the largest mesh in the repository, takes about 15 seconds for wall thickness.

## Comparison with a Moris mesh

Moris cuts a background grid, so a wall thinner than a cell can vanish without an error, and total
volume hardly changes. `compare` therefore checks the middle of every wall and every gap against
the mesh elements and lists those that are missing or filled in. It also reports volume per block,
the difference in total volume (limit 2%), and how much of the shape lies outside the grid.

Without `--blocks`, a block counts as solid if more than half of its volume is inside the shape.

### Results on meshes that Moris made

Run with `moris --meshgen` (main 1cc76be, test build) on a 1 m block with extra features.

| Part | Cell size | Volume difference | Result |
|---|---|---|---|
| Block | 0.1 | -2.0% | fails the 2% limit by a hair, nothing lost |
| Block with a 0.03 fin | 0.1 | -3.5% | the fin is reported missing, at the right place |
| Block with a 0.03 fin | 0.025 | -0.3% | pass |
| Block and bore, as two geometries | 0.1 | -1.8% | pass |
| Block and bore, as two geometries | 0.05 | -0.4% | pass |
| Block, fin and 0.03 slot, as two geometries | 0.025 | -0.1% | pass |
| Block with a bore, as one OBJ file | 0.1 | -20.4% | the wall beside the bore is reported missing |
| The same file, with the fix in pull request 108 | 0.1 | -2.6% | nothing lost |
| Block, fin and slot as one OBJ file, with that fix | 0.1 | -2.7% | the fin and the slot are reported, nothing else |

- **The 20% loss is a Moris bug, not a grid limit.** `check_if_node_is_inside_triangles` in
  `fn_SDF_Raycast.cpp` keeps only the last pair of ray crossings, so material in front of a hole
  counts as outside. Pull request 108 fixes it. Without that fix, give holes to Moris as separate geometries.
- Moris cuts off edges and corners inside a cell, so a coarse grid loses about 2% on this block. Use
  a larger `--tolerance` there. Lost walls are reported whatever the tolerance is.
- With the 0.03 slot as a separate geometry and cells of 0.1, Moris itself stopped with an error in
  `compute_ig_cell_bulk_phase`, so there was no mesh to compare.
- Set `MORIS_BIN` to run the test that meshes with Moris. It is skipped otherwise.

## What does not work yet

- 2D designs are refused.
- Elements with mid-side nodes are measured by their corners, so curved elements are approximate.
- The mesh must have the units and the position of the design.
- In a union of two materials, the first solid keeps the overlap. Moris can assign it differently.
- Blender labels turn toward the camera only if the scene has one. They stay visible through the
  part in the viewport, but not in a render.
- `design.py` is a small copy of what `moris_cad.core` does, so that this area did not have to wait
  for it. It follows the same conventions and can be replaced once `core` is merged.

## Continue?

Yes. The rules and the mesh comparison are the most useful parts. Next, run `check` before each Moris run, and
`compare` after it.
