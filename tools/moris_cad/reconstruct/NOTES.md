# Optimized shape to clean CAD

Takes the Exodus result of an optimization and writes a closed solid with flat faces, round holes and sharp
edges, plus a report that says how far it moved from the input.

```
pip install -r tools/moris_cad/reconstruct/requirements.txt          # bpy==5.3.1 only for quads
PYTHONPATH=tools python -m moris_cad.reconstruct result.exo          # list the blocks
PYTHONPATH=tools python -m moris_cad.reconstruct result.exo out --blocks 'HMR_dummy_*_p1' \
    --design design.json --quads 2000
PYTHONPATH=tools python -m pytest tools/moris_cad/reconstruct        # about 70 s in one process
```

Output: `.stl` and `.3mf` in millimetres, `.obj` in design units (only `v x y z` and `f i j k`), `.design.json`
with the marked regions as `face_ids`, and `.report.json`. The exit code is 1 if a limit was missed, 2 for bad input.

## Steps

1. **Extract** the boundary of the chosen blocks. Cut and uncut elements, and refinement levels, do not share all
   nodes, so overlapping opposite faces are cancelled by area and hanging nodes are stitched.
   Parts that touch only at an edge or a point are separated.
2. **Smooth** with Taubin steps, then restore the volume. Marked faces stay on their design plane or cylinder.
   Their outline may slide within it. Marked areas that are neither are pinned; later merging can still move those
   by about 0.05 elements.
3. **Fit** planes and cylinders, move the surface onto them, and put edges and corners on the intersections.
4. **Merge** triangles with `manifold3d`, keeping the borders between fitted shapes.
5. **Check** and export.

## Measured

Element size is `h`. "True error" is the distance from the known exact shape at face centres.

| Input | Triangles | Volume change | Largest deviation | True error, largest |
|---|---|---|---|---|
| Stepped sphere, noise 0.15 h | 3,892 to 2,804 | 0.0 % | 0.91 h | 0.41 h |
| Stepped bracket, noise 0.15 h | 11,444 to 522 | +0.7 % | 1.11 h | 0.33 h |
| Bracket cut like Moris cuts it | 19,400 to 374 | +0.9 % | 0.40 h | 0.03 h |

Default limits: 2 % volume and 1.5 h deviation. The deviation limit was 1.0 h at first. It was raised because a stray
cube on a sharp edge sticks out by 1.41 h, so removing it always broke the lower limit. Set a lower
`max_deviation_elements` for cut meshes. Deviation and wall thickness are sampled, not proven bounds.

The bracket hole (radius 0.25) comes back as 0.2495 from cubes of 0.05, and 0.2485 from the cut mesh of 0.1.

## Limits

- **No Moris result was used.** The cut meshes come from `tests/shapes_for_tests.py`, which imitates how XTK splits
  cells. Repository files `sandwich.e` and `frf_background.exo` were also read. The OBJ was not loaded by Moris.
- **Thin parts fail.** With walls 4 elements thick, the stepped bracket changed volume by 5 % and had
  near-zero-thickness spots. The `component` block of `frf_background.exo`, less than one element thick, lost 28 %.
  Both are reported as `ok: false`. Use `fit_shapes=False` or a finer result.
- **Holes in stepped input are not always recognized.** One noisy bracket with a hole radius of 6 elements got flat
  strips instead of a cylinder and still passed the limits, so read the `shapes` list. Cut meshes did not show this.
- Only planes and cylinders are fitted. Cones, spheres and fillets stay as smoothed triangles.
- The result is a triangle solid, not STEP. `shapes` in the report has what a STEP writer would need.
- Quadriflow sometimes leaves holes, so up to six seeds are tried; check `watertight`. Quads soften sharp edges.
- Pieces and pores of up to 8 element volumes are removed, with a warning.
- Time: 5 to 30 s for 4,000 to 20,000 triangles, mostly shape fitting. 2D results are refused.
- `box` selectors need `min` and `max`, and `sphere` selectors `center` and `radius`; the contract does not define them.

## Continue?

Yes. Cut meshes are what Moris writes, and they work best. Next: run it on a real optimization result, then write
the fitted shapes as STEP with the code of feature 9.
