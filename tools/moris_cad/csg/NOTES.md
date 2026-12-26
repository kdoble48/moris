# moris_cad.csg: Boolean tree to Moris phases

Feature 5 of the Moris CAD roadmap. Exploration slice, not production code.

```
PYTHONPATH=tools python -m moris_cad.csg design.json --out build/ [--strategy auto|phase_table|field_tree] [--validate]
PYTHONPATH=tools python -m pytest tools/moris_cad/csg/tests

# with a Moris binary (see moris_run.py for the two variables)
MORIS_BIN=... MORIS_INPUT_FLAGS="..." PYTHONPATH=tools python -m moris_cad.csg.moris_run design.json work/
```

## What it does

| Step | File | Status |
| --- | --- | --- |
| Blender Boolean modifier stack to `solids` + `csg` | `modifiers_bpy.py` | works, tested in windowless `bpy` 5.3.1 |
| Tree checks, flattening, inside/outside and material evaluation | `tree.py` | works |
| (a) One geometry per solid, phase table or generated phase function | `compiler.py` | **runs in Moris** |
| (b) Field tree of `COMBINED_FIELDS` / `SCALED_FIELD`, one geometry per material | `compiler.py` | **runs in Moris** for one and for several materials |
| Output: JSON, a complete C++ input file, a meshgen `<Geometries>` block | `emit.py` | C++ and XML both run in Moris |
| Comparison with `manifold3d` | `validate.py` | works |
| Run in Moris and compare the mesh with the tree | `moris_run.py`, `check_moris_mesh.py` | works |
| Agent tools `csg_compile`, `csg_validate`, `csg_from_blender` | `tools.py` | works |

## Test results

65 tests: 38 need no Moris, 27 need a Moris binary or Blender and are skipped without them.

Without Moris:
* 24 random trees of 1 to 6 solids (all nine kinds, tilted axes, OBJ meshes, shared operands, nesting,
  three materials): zero mismatches against `manifold3d` at every sampled point farther than 1 % of the
  scene diagonal from any surface, for both strategies, and per-material volumes within tolerance.
* A Blender scene (rotated cube, cylinder cut used twice, a sphere that is itself cut, two materials):
  the extracted tree gives the same volume as Blender's own exact Boolean result to 1e-4.

In Moris (test build of main 1cc76be: no STK, PETSc or GCMMA, asserts off; `moris --meshgen`): every
element of the output mesh is compared with the tree at its centroid, skipping centroids within 2 % of
the scene diagonal of a surface.
* Phase table as meshgen XML (two spheres and a plane, two materials): 0 of 10 114 elements wrong.
* Bracket (box, cylinder OBJ, sphere, two materials) as C++ input: 0 wrong for both strategies; steel
  volume 7.015 and 7.001 against 6.995 exact.
* 8 random trees (no torus) for each strategy: 16 of 16 correct. The field tree runs use one material.
* 24 overlapping spheres, one material, field tree, 16 elements per axis: correct.
* Closer than 2 % to a surface the mesh and the exact shape differ, as expected from linear cuts on a
  coarse grid: 2.7 % of all elements (one geometry per solid) and 3.9 % (field tree) on the box, ellipsoid
  and sphere design below.

## Answer to the open question: two geometries on the same surface

Yes. It used to stop XTK with "Cut_Integration_Mesh::add_cell_to_cell_group() - Cell Index out of bounds",
"undefined template ID 541" or a segmentation fault, for two reasons that are fixed in Moris:
* An edge was tested for a cut with a rounded position. A node almost on the surface could make all three
  edges of a triangle look cut. The test now compares the sides of the two end nodes.
* The minimum or maximum of object-file fields can change sign inside a cell with the same sign at all
  corners. Such a cell was not cut, its neighbor was, and their shared faces did not match. Both are cut now.

Checked in Moris with random designs, 14 elements per axis:
* 14 object-file solids listed on the same surface as the combined field: all ran, 0 elements wrong
  (3 of 14 failed before).
* 13 field trees with three materials: all ran (3 failed before). 7 were exact, and 6 had 2 to 21 wrong
  elements of 2 385 to 7 217, all in features of about one cell. The same 6 designs have 0 wrong
  elements with 20 and with 28 elements per axis.

`auto` still picks one geometry per solid for several materials, since it resolves thin features better on a
coarse grid. The helper geometries of object files keep an isocontour far away, so they cut nothing.

## What Moris required (all found by running it, none visible from simulation)

1. **A level-set geometry cannot wait for its dependencies.** `Design_Factory`
   (`projects/GEN/src/ADV/cl_GEN_Design_Factory.cpp`) defers plain fields, but a level-set geometry whose
   dependencies are not built falls into the `else` branch: "GEN does not recognize geometry type:
   level_set". `GEN::PROPERTIES` is read after `GEN::GEOMETRIES`, so helper fields must be in
   `GEN::GEOMETRIES`, before their users. (My first version put them in `PROPERTIES`; it failed.)
2. **Then `phase_table` cannot be used.** `Geometry_Engine::create_phase_table`
   (`cl_GEN_Geometry_Engine.cpp`, about line 2017) sizes the table by the number of lists in
   `GEN::GEOMETRIES`, helper fields included. The C++ output therefore defines a phase function and sets
   `phase_function_name`. For one geometry per solid the function walks the tree, so there is no 2^n
   table at all. The explicit table is kept for meshgen XML, where every list is a geometry.
3. **An object-file field ignores its `name`** and is named after its file path
   (`Signed_Distance_Field` passes `aObjectPath` as the name), so dependencies use the path.
4. **An object-file field is only evaluated when a geometry owns it.** `Combined_Fields` and
   `Scaled_Field` do not forward `reset_nodal_data`, so an object file inside a field tree is read before
   it is filled ("Mat::operator(): index out of bounds"). Such solids are also listed as geometries.
5. **A `.so` must define every module.** `Library_IO::load_parameters_from_shared_object_library`
   clears each module the `.so` has no function for, so `moris --meshgen input.so mesh.xml` fails in the
   HMR reader unless the `.so` has (empty) `HMRParameterList`, `XTKParameterList`, and the rest. The
   generated input file includes them.
6. **Many surfaces in the same coarse cells crash XTK.** Six overlapping spheres as six geometries:
   segmentation fault in `Cut_Integration_Mesh::get_subphase_bulk_phase` at 16 elements per axis, correct
   at 32. Twelve spheres needed 64. The single-material field tree of 24 spheres ran at 16.
7. **A torus OBJ loses volume before PR 108** unless its axis is x (1.05 instead of 1.42, no error).
   A build with PR 108 meshes it correctly, and the test expects that. `MORIS_WITHOUT_PR108=1` switches
   the test to the old behavior for builds of plain 1cc76be.
8. Meshgen XML knows only single geometries, and its 3D ellipsoid branch reads the semi-diameters from
   the `Point` tag, so XML is emitted only for spheres, planes and object files.
9. The `phase_table` string is parsed in quadratic time (`string_to_matrix` in
   `projects/MRS/IOS/src/fn_Parsing_Tools.hpp`); see the table below.

Suggested small C++ fixes, not made here because the files belong to no brief of mine: let
`Design_Factory` defer a level-set geometry like a field; count only geometries in `create_phase_table`;
forward `reset_nodal_data` in `Combined_Fields` and `Scaled_Field`; pass the name to
`Signed_Distance_Field`; do not clear modules a `.so` leaves out.

## Choosing between the two

| | One geometry per solid | Field tree |
| --- | --- | --- |
| Geometries in Moris | one per solid | one per material (plus object files, which cut nothing) |
| Phase logic | table of 2^n for XML, generated function for C++ | first material that is inside |
| Mesh | cut along every solid's whole surface | cut along the result only |
| Several materials | safe | safe; shapes about one element thick can get a few elements of the wrong material |
| Many overlapping solids | XTK needs a fine grid | fine on a coarse grid (one material) |
| Dimensions as design variables | each solid separate | only the winning field has sensitivities |

`auto`: up to 8 solids, one geometry per solid (also valid as XML; 256 entries can be read by eye). Above
8 solids with one material, the field tree. Above 8 solids with several materials, one geometry per
solid with the phase function, and a warning to use a fine grid.

### Size of the explicit table

`bench/phase_table_parse.cpp` is the Moris parsing loop in a standalone program (g++ -O2, not inside
Moris). `bench/measure_compile.py` times this package.

| Solids | Entries | Table string | Moris parse (standalone) | Compile here |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 256 | 0.5 kB | < 0.1 ms | 1 ms |
| 12 | 4 096 | 8 kB | 0.5 ms | 5 ms |
| 16 | 65 536 | 131 kB | 0.11 s | 0.07 s |
| 18 | 262 144 | 524 kB | 1.6 s | 0.8 s |
| 20 | 1 048 576 | 2.1 MB | 69 s | no table written |

No explicit table is written above 18 solids. With the phase function, 499 solids compile in 0.1 s as one
geometry per solid and in 7 s as a field tree (2 geometries, about 2 300 helper fields). Neither was run
in Moris at that size.

## Choices made here

* **Material rule.** A union takes the material of the first argument that contains the point; an
  intersection or difference takes the material of its first argument.
* **Phase numbering.** Materials in order of first use, void last (`void_phase="first"` flips it).
* Solids that cannot change the result are dropped; materials that never occur get no phase; table
  entries where two solids with disjoint bounding boxes are both "inside" are counted as infeasible.
* Cylinder, capsule, cone and torus are written as tessellated OBJ files; a box is the maximum of six
  planes. Feature 15 can replace the OBJ stand-ins.
* Primitive conventions follow `tools/README.md` of feature 1. `top_radius` on a cone is an addition.

## Not done or unknown

* Only `--meshgen` was run. A full analysis or optimization with these geometries was not.
* The test build has asserts off; a debug build may stop earlier in the cases that crashed.
* Min/max fields have kinks and `Combined_Fields` returns sensitivities of the winning field only
  (feature 16). No blend radius in the tree yet.
* 2D designs are refused. `$param` values become numbers, so design-variable bounds are not carried over.
* Very deep trees (about 900 levels) would hit Python's recursion limit.
* Solid meshes from Blender are not checked for being closed (feature 2's check).

## Continue?

Yes. Both outputs now run in Moris and give the right phases, and running them exposed nine concrete
Moris behaviors that any tool emitting geometry will hit. Next: the five small C++ fixes above (they
remove most of the workarounds), a debug-build run of the three XTK crashes with minimal inputs for an
issue, loading through `moris_cad.core`, and design-variable bounds.
