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
   Their outline may slide along a sharp edge, but not across a larger flat face. Outer faces that end at the
   design's `domain` box are held flat too (3D). Marked areas that are neither are pinned; later merging can still move those
   by about 0.05 elements.
3. **Fit** planes and cylinders, move the surface onto them, and put edges and corners on the intersections.
   If that makes the surface cross itself and the smoothed one does not, the smoothed one is used, with a warning.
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

## On real Moris meshes

`moris --meshgen` (main, 1cc76be, a build without asserts) meshed these parts, and the cleanup ran on its output. No
extraction problem showed up, also where cut and uncut elements or two refinement levels meet.

| Part, element size 0.1 to 0.26 | Volume from Moris | Cleaned | Exact | Triangles |
|---|---|---|---|---|
| Sphere, two element sizes | 4.152 | 4.151 | 4.189 | 15,824 to 1,768 |
| Half sphere (two geometries) | 2.098 | 2.101 | none computed | 6,598 to 724 |
| Turned box | 0.6533 | 0.6720 | 0.6720 | 9,472 to 12 |
| L shape | 1.2541 | 1.2800 | 1.2800 | 18,928 to 20 |
| L shape minus a cylinder, radius 0.25 | 1.1778 | 1.2038 | 1.2016 | 20,218 to 388 |

- **Moris cuts sharp edges off**, which lost 2 to 3 % of the volume here. Fitting puts them back, so the last three
  parts miss the 2 % volume limit although they are closer to the exact part. The report says `ok: false` and explains
  it. Raise `--max-volume-change` if the part should have sharp edges.
- The hole came back with radius 0.246. It was meshed as a second geometry.
- The same part as one OBJ with a hole is meshed wrongly by main (volume 0.943 instead of 1.202), because of the
  raycast bug that PR 108 fixes. The cleanup cannot repair that.
- The cleaned box, L shape and sphere were loaded back into Moris as OBJ files. The box and the L shape gave the same
  element counts as the originals and the same volume within 0.002 %.

## On real optimized shapes

Two cantilevers that Moris optimized for stiffness. The 2D one is extruded to a 0.2 thick plate.

| Case | Triangles | Volume change | Largest deviation | Self-intersections | Pieces |
|---|---|---|---|---|---|
| 2D | 3,264 to 496 | -0.4 % | 0.42 h | 0 | 1 |
| 3D, 24 x 12 x 6 elements | 20,042 to 6,938 | +0.01 % | 0.38 h | 0 | 1 |

The fixed wall and the load patch kept their exact position and size in both.

**3D.** The outer faces come back flat and sharp. The free surfaces inside are smooth triangles without fitted shapes,
because fitting made the surface cross itself, so the fallback of step 3 was used. That is why the triangle count
stays high there. The inner web is under one element thick (0.14 h at the thinnest sampled spot), so neither the
analysis nor this result can be trusted for its thickness. One loose speck was removed. The mesh holds 4,723 nearly
flat tetrahedra, which first left 46 open edges; the extraction now counts coincident sides with their direction.
An optimized crank arm had a hole of 0.002 cells where Moris had left out a cut element. Holes of less than 0.05 cells are pulled
together to one point; larger ones are still refused.

**2D.** Four tiny pores were filled. 2D results need
`--thickness`. The outline is smoothed as curves (`plate.py`) and extruded once, because smoothing an extruded triangle
mesh gave self-intersections.

## Limits

- **Only two optimized shapes were used**, and no plane or cylinder was fitted to a free surface in either.
- Outlines of 2D results are smoothed lines. No arcs are fitted, and `face_ids` selectors were not tried on them.
- **Thin parts fail.** With walls 4 elements thick, the stepped bracket changed volume by 5 % and had
  near-zero-thickness spots. The `component` block of `frf_background.exo`, less than one element thick, lost 28 %.
  Both are reported as `ok: false`. Use `fit_shapes=False` or a finer result.
- **Holes in stepped input are not always recognized.** One noisy bracket with a hole radius of 6 elements got flat
  strips instead of a cylinder and still passed the limits, so read the `shapes` list. Cut meshes did not show this.
- Only planes and cylinders are fitted. Cones, spheres and fillets stay as smoothed triangles.
- The result is a triangle solid, not STEP. `shapes` in the report has what a STEP writer would need.
- Quadriflow sometimes leaves holes, so up to six seeds are tried; check `watertight`. Quads soften sharp edges.
- Pieces and pores of up to 8 element volumes are removed, with a warning.
- Time: 5 to 30 s for 4,000 to 20,000 triangles, mostly shape fitting. A 2D result takes about 1 s.
- `box` selectors need `min` and `max`, and `sphere` selectors `center` and `radius`; the contract does not define them.

## Continue?

Yes. Cut meshes are what Moris writes, and they work best. Next: optimize a 3D part on a finer grid, so that its walls
are several elements thick, then write the fitted shapes as STEP with the code of feature 9.
