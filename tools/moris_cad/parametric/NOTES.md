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

## Limits

- **Nothing here has been run through Moris.** The ADV reader follows
  `Algorithm::write_advs_to_file`, and its test file is written by the test.
- An ADV file has no names. Without `--names`, entries are assumed to follow the links in `solids`,
  one per use. The count and bounds are checked, but two dimensions with equal bounds could be
  swapped without notice. Whoever writes the Moris input should also write the names.
- Moris only sees direct `$param` links. If a design variable also acts through an expression, a
  pattern position or a mesh, the rebuild warns that its sensitivities are incomplete.
- Live updates were tested by tagging the object from a script, not by typing in Blender's window.
  Running through `mcp-for-blender` was not tested.
- Dragging an object is not turned into a dimension. `sync` puts it back and says so.
- Circles are polygons inscribed in the true circle. With 64 segments, a hole's area is 0.16% small.
- No fillets, chamfers, shells, revolves or holes inside a profile. 3D only.

## Found in Moris on the way (from reading the code, not changed)

- `Design_Variable` ignores its name argument and takes a new id for every instance. A dimension
  that sizes six holes therefore becomes six independent variables unless the input reuses one
  `Design_Variable` object. The reader rejects a result in which they moved apart.
- That id is a `char`, and constants use one up too, so ids repeat after 256 instances. Two design
  variables with the same id would silently share a value. Large patterns make this likely.
- A pattern of n holes gives n + 1 geometries, and a phase table grows as 2^(n+1). Use the field
  tree from feature 5, or `--as-mesh`.

## Continue?

Yes. The model is small, and the format fits in the contract without changing it. Next steps, in order:
write ADV names next to the Moris input (feature 13), accept solved sketches from feature 8 as extrude
profiles, and fix design variable identity in Moris so that one dimension is one variable.
