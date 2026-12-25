# moris_cad.csg: Boolean tree to Moris phases

Feature 5 of the Moris CAD roadmap. Exploration slice, not production code.

```
PYTHONPATH=tools python -m moris_cad.csg design.json --out build/ [--strategy auto|phase_table|field_tree] [--validate]
PYTHONPATH=tools python -m pytest tools/moris_cad/csg/tests      # 40 tests, about 75 s
```

## What it does

| Step | File | Status |
| --- | --- | --- |
| Blender Boolean modifier stack to `solids` + `csg` | `modifiers_bpy.py` | works, tested in windowless `bpy` 5.3.1 |
| Tree checks, flattening, inside/outside and material evaluation | `tree.py` | works |
| (a) Phase table, one geometry per solid | `compiler.py` | works in simulation |
| (b) Field tree of `COMBINED_FIELDS` / `SCALED_FIELD`, one geometry per material | `compiler.py` | works in simulation |
| Output as JSON, as a C++ `GENParameterList` function, as a meshgen `<Geometries>` block | `emit.py` | written and checked for names, **not compiled or run in Moris** |
| Comparison with `manifold3d` | `validate.py` | works |
| Agent tools `csg_compile`, `csg_validate`, `csg_from_blender` | `tools.py` | works |

"Works in simulation" means: `simulate_moris` evaluates the emitted parameter lists the way the Moris
sources say they are evaluated (sphere, plane, superellipsoid, scaled field, min/max, geometry order,
phase table index) and the result is compared with `manifold3d`. No Moris binary was available, so
nothing here has been run through Moris itself. That is the first thing to do next.

## Validation result

* 24 random trees of 1 to 6 solids (all nine kinds, tilted axes, OBJ meshes, shared operands, nesting,
  three materials): zero mismatches against `manifold3d` at every sampled point farther than 1 % of the
  scene diagonal from any surface, for both strategies, and per-material volumes within sampling error.
* Trees of 12 solids (both strategies) and 40 solids (field tree) reproduce the direct evaluation at
  20 000 points each.
* A Blender scene (rotated cube, cylinder cut used twice, a sphere that is itself cut, two materials):
  the extracted tree gives the same volume as Blender's own exact Boolean result to 1e-4.

## Choices made here

* **Material rule.** A union takes the material of the first argument that contains the point; an
  intersection or difference takes the material of its first argument. Solids that are only subtracted
  need no material.
* **Phase numbering.** Materials in order of first use, void last. One solid then gives `0,1`, which is
  Moris' default table. `void_phase="first"` flips it.
* **Solids that cannot matter** (for example `b` in `a | (a & b)`) are dropped, which halves the table.
  Materials that never occur get no phase. Table entries where two solids with disjoint bounding boxes
  are both "inside" are counted as infeasible, and a material that only lives there is reported as empty.
* **Kinds without a Moris field** (cylinder, capsule, cone, torus) are written as tessellated OBJ files.
  A box is exact: the maximum of six planes. Feature 15 can replace the OBJ stand-ins.
* Primitive conventions follow `tools/README.md` of feature 1. `top_radius` on a cone is an addition here.

## Findings in Moris that shaped the output

1. **Helper fields must not be in `GEN::GEOMETRIES`.** `Geometry_Engine::create_phase_table`
   (`projects/GEN/src/cl_GEN_Geometry_Engine.cpp`, about line 2017) takes the number of geometries from
   `aParameterLists( 1 ).size()`, the number of *parameter lists* in the geometry submodule. A plain field
   there is counted as a geometry, so the table size check in `Phase_Table` fails or the bit weights shift.
   The compiler puts helper fields in `GEN::PROPERTIES`, built with `prm::create_field_parameter_list`.
   The geometry engine appends that submodule to the geometry lists before the design factory runs, and
   a list without `design_type` only makes a field.
2. **Geometry indices follow build order, not list order.** `Design_Factory`
   (`projects/GEN/src/ADV/cl_GEN_Design_Factory.cpp`) sweeps the lists repeatedly and builds a geometry
   once its dependencies exist. A geometry with dependencies (a box, any combined field) is therefore
   numbered after later geometries without any. Because geometry 0 is the top bit of the table index,
   a wrong order silently swaps materials. `design_factory_order` reproduces the loop and the table is
   written in that order; the generated C++ sets `print_phase_table` so a run can confirm it.
3. **The phase table string is parsed in quadratic time.** `string_to_matrix`
   (`projects/MRS/IOS/src/fn_Parsing_Tools.hpp`) copies the rest of the string after every value.
4. **Meshgen XML cannot hold a field tree.** `cl_Library_IO_Meshgen.cpp` knows `pre_defined`,
   `image_file` and `object_file` only, and its 3D ellipsoid branch reads the semi-diameters from the
   `Point` tag. So XML is emitted only for a phase table of spheres, planes and object files, with a
   `PhaseMap`; everything else needs the C++ input file (or feature 13's answer on generic XML).

## Where the phase table stops being practical

`bench/phase_table_parse.cpp` is the Moris parsing loop in a standalone program (g++ -O2, this container,
not inside Moris). `bench/measure_compile.py` times this package.

| Solids | Entries | Table string | Moris parse (standalone) | Compile here |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 256 | 0.5 kB | < 0.1 ms | 1 ms |
| 12 | 4 096 | 8 kB | 0.5 ms | 5 ms |
| 14 | 16 384 | 33 kB | 5 ms | 14 ms |
| 16 | 65 536 | 131 kB | 0.11 s | 0.07 s |
| 18 | 262 144 | 524 kB | 1.6 s | 0.6 s |
| 20 | 1 048 576 | 2.1 MB | 69 s | not allowed |

Each two more solids cost roughly 15 to 40 times more parse time, so 22 solids would take most of an hour
and 24 about a day, long before the 500-geometry cap or the 32-bit entry index (31 solids) matter. The
field tree for 499 solids compiles in 5 s to 2 geometries and about 2 300 helper fields.

**Rule used by `auto`:** phase table up to 8 solids (256 entries, still printable and checkable by eye),
field tree above; a phase table is refused above 18 solids. Reasons to prefer the table while it is
small: every solid stays its own geometry, so each surface is cut once, no two geometries share a
surface, and each solid's dimensions stay separate design variables. Reasons to prefer the field tree:
size grows linearly, and only the surface of the result is cut, not the parts of tool solids that lie
in void or inside material.

## What does not work, or is unknown

* **Not run in Moris.** In particular unverified: a plain field list inside `GEN::PROPERTIES`, the
  `Vector< real >` form of `sdf_object_offset` in the C++ output, and `SIGNED_DISTANCE_OBJECT` as a
  dependency of a combined field.
* **Field tree with several materials** puts two geometries on the surface where two materials meet
  (and where a material meets void, each geometry has its own surface, which is fine). How XTK treats
  exactly coincident interfaces is untested; the compiler warns. A gray-coded set of selector fields may
  avoid it and is worth a look.
* Min/max fields have kinks, and `Combined_Fields` returns sensitivities of the winning field only.
  Feature 16 (smooth Booleans) addresses that; the tree here has no blend radius yet.
* 2D designs are refused. `$param` values are resolved to numbers, so design-variable bounds are not yet
  carried into the Moris parameters.
* Very deep trees (about 900 levels) would hit Python's recursion limit.
* Solid meshes from Blender are not checked for being closed; that is feature 2's check.
* Reachability uses bounding boxes only. A sampled or exact overlap test would find more empty entries.

## Continue?

Yes. The logic is cheap, exact in simulation, and it exposed two ordering traps that would otherwise
show up as wrong materials. Next steps, in order: run both outputs through a Moris build and compare
the printed phase table and cell phases with `simulate_moris`; settle the coincident-interface question;
switch to `moris_cad.core` for loading; carry design-variable bounds through; use feature 15's fields.
A small C++ fix would remove the two traps at the source: count only lists with `design_type ==
"geometry"` in `create_phase_table`, and number geometries by list position in `Design_Factory`.
