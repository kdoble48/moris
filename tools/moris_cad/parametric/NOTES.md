# Named dimensions and design history

A design file can carry named dimensions, expressions between them and an ordered feature list.
Changing a dimension rebuilds the part, its `solids` and `csg`, and the Blender objects.

```sh
pip install -r tools/moris_cad/parametric/requirements.txt
export PYTHONPATH=tools
cp tools/moris_cad/parametric/examples/plate.json plate.json
python -m moris_cad.parametric rebuild plate.json
python -m moris_cad.parametric set plate.json "hole_r=5 mm" bolts=8
python -m moris_cad.parametric table plate.json sizes.csv variants
python -m moris_cad.parametric apply plate.json ADV_Alg_0_Iter_20.hdf5
```

In Blender, or with `bpy`:

```python
from moris_cad.parametric import Model, build_bpy
build_bpy.sync(Model.load("plate.json"))
build_bpy.enable_live_updates()     # optional: rebuild when a dimension is edited
```

## In the design file

Everything is stored in `design.json`, under keys that other tools can ignore.

- `parameters.<name>` gains `kind` (`length`, `angle`, `number`, `count`), `expr` for a computed
  dimension and `unit` for the unit that was typed. `value`, `min` and `max` stay plain numbers in
  the design's units, with angles in radians.
- `history` holds `features`, `result` (the last feature unless set), `segments` per circle, and
  `generated`, the solids written by the last rebuild.

| Feature | Fields |
|---|---|
| `primitive` | `kind` and `params` as in the contract, but no `plane` |
| `extrude` | `profile` (list of `[x, y]`), `height`, `origin`, `axis`, `x_axis` |
| `boolean` | `op`, `target`, `tools` |
| `pattern` | `pattern` (`linear` or `circular`), `target`, `count`, then `direction` and `spacing`, or `axis`, `center` and `angle` |
| `mirror` | `target`, `point`, `normal`, `keep_original` |
| `transform` | `target`, `translate`, `axis`, `angle`, `center`, `scale` |

Any value can be a number, an expression such as `"wall_t * 0.6"`, or `{"$param": "wall_t"}`. Any
feature can have `"suppressed": true`.

Expressions know units. A plain number counts as a length in design units only when it is the
whole result, so `wall_t + 3` is an error and `wall_t + 3 mm` is not. Angles always need a unit.

## What works

- A failed feature is named with its reason, later features are marked as skipped, and the file on
  disk is left as it was. Dimension loops are reported with the full path.
- Patterns, mirrors and moves keep primitives as primitives, with `$param` links on their sizes.
  Extrusions and tilted boxes or ellipsoids become OBJ files, because the contract cannot orient
  them. `--as-mesh` writes the finished part as one mesh.
- In Blender, features are live Boolean, Array and Mirror modifiers. Moves and the merging of
  overlapping copies use geometry nodes. Objects are updated in place, so materials and added
  modifiers stay. Dimensions are custom properties of the empty `MORIS_DIMENSIONS`.
- Blender's volume agrees with manifold3d to 1e-4 for every feature type in the tests.

## Tried in Moris

With the scratch test build of `main` (1cc76be), `moris --meshgen` meshed the example plate (six holes,
32 segments per circle). Each solid went in as its own OBJ file, with a phase map for the Boolean.

| Plate | Expected volume | 31 x 31 x 6 grid | 62 x 62 x 12 grid |
|---|---|---|---|
| holes of radius 4 mm | 97003 mm3 | 96124 (-0.9%) | 96829 (-0.2%) |
| holes of radius 6 mm | 93258 mm3 | 92446 (-0.9%) | 93088 (-0.2%) |

The same plates written as one mesh with `--as-mesh`, in mm3:

| Plate | Build | 31 x 31 x 6 grid | 62 x 62 x 12 grid |
|---|---|---|---|
| holes of radius 4 mm | `main` | 81023 (-16.5%) | 81473 (-16.0%) |
| holes of radius 4 mm | #108 | 95228 (-1.8%) | 96666 (-0.3%) |
| holes of radius 6 mm | `main` | 69225 (-25.8%) | 71305 (-23.5%) |
| holes of radius 6 mm | #108 | 91124 (-2.3%) | 92854 (-0.4%) |

On `main`, a refined grid does not help, because Moris loses points inside parts with holes. #108
(tested at deef5e3) fixes that. Until it is merged, do not use `--as-mesh` for parts with holes or
hollows. The inputs were written by hand, because writing them is feature 10's job.

## Limits

- No full optimization was run: the test build has no gradient optimizer. The ADV reader was checked
  on files written with Moris' own HDF5 functions, not on the result of a run.
- An ADV file has no names. Without `--names`, entries are assumed to follow the links in `solids`,
  one per dimension or one per use. The count and bounds are checked, but two dimensions with equal
  bounds could be swapped without notice. Whoever writes the Moris input should also write the names.
- Moris only sees direct `$param` links. If a design variable also acts through an expression, a
  pattern position or a mesh, the rebuild warns that its sensitivities are incomplete.
- Live updates were tested by tagging the object from a script, not by typing in Blender's window.
  Running through `mcp-for-blender` was not tested.
- Dragging an object is not turned into a dimension. `sync` puts it back and says so.
- Circles are polygons inscribed in the true circle. With 64 segments, a hole's area is 0.16% small.
- No fillets, chamfers, shells, revolves or holes inside a profile. 3D only.

## Design variables in Moris

Checked with a 2D analysis of two holes, both with radius 0.23 between 0.1 and 0.4:

| Moris input | Design variables | Volume gradient |
|---|---|---|
| bounds typed for each hole | 2 | -1.461, -1.454 |
| one `Design_Variable` object set on both | 1 | -2.915 |

- **Bounds typed for each hole make separate variables.** `Design_Variable` ignores its name argument,
  so nothing ties them together. The input writer should create one object per dimension and reuse it.
  This works today and needs no change in Moris.
- **Ids repeat, and variables then merge without a message.** The id is a `char` and every instance
  uses one up, constants included. In the test, the second hole was given a new variable with bounds
  0.05 to 0.3, made just as the id came round again after 246 more instances. Moris kept only the
  first variable and used it for both holes. Models with many geometries can hit this, and an `int` id
  would fix it. This is not changed here.
- A pattern of n holes gives n + 1 geometries, and a phase table grows as 2^(n+1). Use the field
  tree from feature 5, or `--as-mesh` once #108 is in.

## Continue?

Yes. The model is small, and the format fits in the contract without changing it. Next steps, in order:
have the Moris input writer (feature 13) reuse one `Design_Variable` per dimension and write the names,
widen the id in Moris, and accept solved sketches from feature 8 as extrude profiles.
