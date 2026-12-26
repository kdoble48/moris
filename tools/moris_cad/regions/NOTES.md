# Loads and supports painted on faces (roadmap feature 6)

Status: exploration slice. The Python side works and is tested, and the
predicted side-set names were **confirmed in real `moris --meshgen` runs** (see
"Checked in Moris" below). No analysis with boundary conditions on these sets
was run.

## What it does

1. In Blender, mark faces as `moris:<kind>:<id>` (for example
   `moris:fixed:clamp`) with a material slot, a Boolean face attribute or a
   vertex group. Kinds: `fixed`, `displacement`, `force`, `traction`, `pressure`,
   `temperature`, `heat_flux`, `contact`.
2. `paint_bpy.export_regions` writes them into `design.json` as `regions`, and
   `paint_bpy.apply_regions` paints a design's regions back onto an object.
3. `plan_regions` builds one helper geometry per region, the phase table and
   the side-set names Moris will produce, and checks the result by sampling.

```
PYTHONPATH=tools python -m moris_cad.regions check design.json
PYTHONPATH=tools python -m moris_cad.regions plan design.json --out helpers
PYTHONPATH=tools python -m moris_cad.regions names helpers/regions_plan.json
PYTHONPATH=tools python -m pytest tools/moris_cad/regions/tests     # 20 tests, about 30 s
MORIS_BIN=/path/to/moris PYTHONPATH=tools python -m pytest tools/moris_cad/regions/tests/test_moris_run.py
```

Agent tools are in `tools.py` (`TOOLS`). `blender_export_regions_code` and
`blender_apply_regions_code` return Python text for a Blender MCP server's
"execute code" tool, so nothing but that one capability is assumed.

## How Moris names side sets (line numbers at commit 1cc76be)

| Fact | Where |
| --- | --- |
| Interface side set is `iside_b0_<p0>_b1_<p1>`. The geometry index argument is asserted and then ignored, so the name depends on the two **bulk phases only**. | `projects/XTK/src/cl_XTK_Enriched_Integration_Mesh.cpp:2439-2449`, `get_interface_side_set_name` |
| One such set is declared for every ordered pair p0 != p1, and its cells are the p0 side. | same file `:5261-5289` `declare_interface_side_sets`, `:5356-5381` `create_interface_side_sets_from_interface_double_side_set` |
| Double side set is `dbl_iside_p0_<p0>_p1_<p1>`, declared for p0 < p1 only. | same file `:2454-2462`, `:4203-4207` |
| Facets between two subphases of the **same** bulk phase get no interface cluster (`tLeaderBulkPhase < tFollowerBulkPhase`). | same file `:4337` |
| A domain side set `SideSet_<k>` is split into `_c` (cut cells) and `_n` (uncut), and each by phase: `SideSet_<k>_n_p<phase>`, `SideSet_<k>_c_p<phase>`. | same file `:5062-5084`, used at `:3083-3087` |
| `SideSet_<k>`, k = 1..6, comes from HMR. In 3D: 1 = y min, 2 = x max, 3 = y max, 4 = x min, 5 = z min, 6 = z max. | `projects/HMR/src/cl_HMR_Database.cpp:1410`, `projects/HMR/src/cl_HMR_Background_Mesh_3D.hpp:1259-1420` |
| Phase-table entry = sum of 2^(n-1-i) x bit(i), bit = 1 on the positive side. | `projects/GEN/src/cl_GEN_Phase_Table.cpp:89` |
| Contact pair name is `ncss\|<leader set>\|<follower set>`. | `projects/FEM/INT/src/CORE/cl_FEM_Model_Initializer_Phasebased.cpp:1480` |
| Meshgen XML reads `object_file` geometries and `PhaseMap`. | `projects/MRS/IOS/src/cl_Library_IO_Meshgen.cpp:836-879`, `:895-926` |

Consequence: the faces a user paints do not exist in the cut mesh, and a patch
of a body's surface has no name of its own. It can only be addressed if the
phase on one side of it differs from the phase next to the rest of the surface.

Moris already does this by hand.
`projects/EXA/structure/linear/Thick_Pressure_Vessel/Pressure_Vessel_3D_Immersed.cpp`
uses two spheres and three planes with the identity phase table. The vessel is
phase 15 (binary 01111), and its supports are `iside_b0_15_b1_11`, `_13`, `_14`
(lines 77-79): the vessel's interface with the phase where exactly one plane's
sign is flipped. `test_phase_table_bit_order_matches_moris` reproduces these
numbers. This feature automates that construction.

## Checked in Moris

Run with the test builds from the project's shared folder (main 1cc76be without
STK, PETSc or GCMMA, asserts off), `moris --meshgen`, linear elements, no
refinement, element size about 0.1. `moris_check.run_check` writes the XML,
runs Moris and reads the side sets from `foreground_mesh.exo`;
`tests/test_moris_run.py` repeats it when `MORIS_BIN` is set.

| Case | Predicted set | In the mesh | Area, mesh / painted | Farthest facet from the patch |
| --- | --- | --- | --- | --- |
| Bar, whole end face `clamp` | `iside_b0_0_b1_2` | yes | 0.534 / 0.600 | 0.028 |
| Bar, part of the top face `push` | `iside_b0_0_b1_3` | yes | 0.234 / 0.250 | 0.022 |
| Plate with hole, end face `clamp` | `iside_b0_0_b1_2` | yes | 0.535 / 0.600 | 0.033 |
| Plate with hole, part of an end face `push` | `iside_b0_0_b1_3` | yes | 0.163 / 0.188 | 0.030 |
| Plate with hole, hole wall `bore` | `iside_b0_0_b1_4` | yes | 1.056 / 1.130 | 0.027 |
| Body flush with the domain, whole face `wall` | `SideSet_4_c_p0` (`_n_p0` empty) | yes | 0.810 / 1.000 | 0 |
| Body flush with the domain, part of a face `pad` | `SideSet_2_c_p2` (`_n_p2` empty) | yes | 0.387 / 0.500 | 0 |

- Every predicted name exists, and no region phase meets a phase it should
  not. Nothing in the prediction had to be corrected.
- The areas are 77 to 94 percent of the painted area. The loss is at the
  patch's edges: the `object_file` route samples a signed distance at grid
  nodes, which rounds every sharp edge of the body by a fraction of an element.
  The body's whole surface loses the same share (7.06 of 7.60 for the bar), so
  this is the route's resolution, not the helper. It should shrink with the
  element size; that was not measured.
- A body face that is flush with the domain boundary loses most (0.9 x 0.9
  instead of 1 x 1). Let such a body stick out of the domain instead.
- The hole-wall helper was only 0.12 thick, below the two-element warning, and
  still worked.
- **The plate with a hole only works with the ray-cast fix from the
  geometry-query work (PR 108).** On plain main the drilled body itself is
  meshed wrong, with no error: a pocket of void appears inside the plate, 0.66
  of its 7.10 surface is up to 0.25 away from the true surface, and `clamp` gets
  0.323 of 0.600. `test_bracket_with_hole` reports that as an expected failure
  on such a build.
- Grid planes were kept off the body's flat faces by shifting the domain
  origin. Planes lying exactly on faces were not tried.

## The mapping

For each region one **helper geometry** is appended after the design's own
geometries. The phase table is extended so that void inside helper k becomes a
new bulk phase `void_at_<id>`, while every other phase ignores the helper.

- Region set: `iside_b0_<solid>_b1_<void_at_id>`; double side set
  `dbl_iside_p0_<lo>_p1_<hi>`.
- Inside the solid the helper's surface separates equal bulk phases, so it
  makes no interface set (line 4337). XTK still cuts cells along it.
- A body's remaining free surface is `iside_b0_<solid>_b1_<void>`. The whole
  surface is the list in `plan["surface_sets"]`. XTK has a `union_side_sets`
  parameter (`projects/PRM/src/fn_PRM_XTK_Parameters.hpp:134`) that could merge
  them again; not tried.
- A patch on a **domain face** has no void behind it. If it is everything the
  body has on that face, no helper is needed: `SideSet_<k>_n_p<solid>` and
  `SideSet_<k>_c_p<solid>`. If it is only part of it, the helper has to split
  the **solid** instead. That costs a second material phase with the same
  material and a continuity condition on `dbl_iside_p0_<solid>_p1_<new>`; the
  plan says so in a warning. This is the weakest case.
- `contact` regions with `"pair": "<other region>"` get
  `ncss|<this set>|<pair set>`.

Example, one body and two regions: geometries `[body, helper_clamp,
helper_push]`, phase table `0,0,0,0,2,2,3,1`, sets `iside_b0_0_b1_2` and
`iside_b0_0_b1_3`. With k regions on n base geometries the table has 2^(n+k)
entries, which stays small for a handful of regions (16 regions on one body is
131072 entries; beyond that a phase function would be needed).

### Helper kinds tried

| Helper | Result |
| --- | --- |
| **Offset volume** (default): the patch copied outward and inward, closed by a wall. Written as OBJ. | Works for flat, cylindrical and free patches. Sampled accuracy 1.0 in every test. |
| **Half-space** (`strategy="half_space"`): a `plane` moved into the body. | Only for a flat end face, and it also claims a band as wide as its depth on every neighboring face (`test_half_space_helper_has_a_band`). Its advantage is that the meshgen XML has it as a `pre_defined` geometry. |
| **Fitted cylinder or sphere** | Only fitted and reported (`fit.py`), and used to cap the offset below the radius of curvature. As helpers they would end flush with the body's faces, which makes coincident surfaces, so they were not built. |

Two details of the offset volume matter:

- Vertices move along the **body's** vertex normal, not the patch's. On a
  sharp edge the wall then follows the bisector of the two faces instead of
  lying in the neighboring face. Coincident surfaces are the classic failure of
  cut-cell meshing.
- The wall is built in two bands that share the original boundary edge. A
  single band is a twisted quad where neighbors move in different directions,
  and it missed 7 of 107 painted samples in the first version.

The plan checks each helper against its own body and the other bodies, and
halves its thickness (up to five times) when it reaches faces outside the
patch: a wall thinner than the offset, a gap narrower than it, or a tight
curve. It warns when the result is thinner than two background elements.

### Against selecting facets by position after meshing

| | Helper geometry | Select by position |
| --- | --- | --- |
| Needs C++ changes | No: geometries and a phase table are ordinary input. | Yes. I found no XTK parameter that builds a side set from a position test, and FEM takes set names only. The other route is a property function that is zero off the patch, which needs a compiled `.so` and does not suit Dirichlet conditions. |
| Names known before the run | Yes | Only if the new code names them |
| Cost | One more geometry per region: 2^k table growth, extra cut cells, extra subphases and enrichment near the helper | None in the mesh |
| Accuracy at the patch boundary | Exact with `surface_mesh` geometries. Smeared to about one element with the meshgen `object_file` route, which samples a signed distance on grid nodes. | One facet, since facets do not follow the patch boundary |
| Thin parts | Fine | Distance alone also picks the far side of a plate thinner than the tolerance; facet normals are needed (`test_thin_plate_position_selection_needs_normals`) |
| Shape optimization | A helper built from the initial shape goes stale when the surface moves | Same problem, but can be re-evaluated each iteration |

Voxel stand-in for the cut mesh (30^3 grid, plate with hole, helper thickness
0.1, `emulate.voxel_test`): the clamp face has area 0.600 by both methods. The
partial patch `push` (area 0.188) has 0.180 with the helper and 0.380 by
position with a tolerance of 0.75 cell diagonals, because cell faces sit up to
a cell away from the true surface. On a real cut mesh facets lie on the
surface and the tolerance can be tiny, so this number overstates the gap.

My reading: helpers are the way to get this working today with no C++ change.
Position selection inside XTK is the better long-term answer for many small
regions and for shape optimization, and `select_by_position` is the reference
for it.

## What works

- Three ways of painting, read from the evaluated mesh, so paint survives a
  Boolean modifier. World transforms are applied (tested). A negative scale
  flips the triangle order to keep normals outward (not tested).
- Round trip: paint, export, clear, apply, and the same triangles are painted.
- Matching to an existing OBJ by position, independent of triangle order; a
  file that does not match the object is refused.
- Selectors `plane`, `box`, `sphere`, `face_ids`. Export stores a plane or box
  selector when it picks exactly the painted triangles, since `face_ids` do not
  survive a re-export.
- Helper volumes are watertight (also checked with `manifold3d`).
- Unknown keys in `design.json` are kept. Planning twice does not stack helpers,
  and `solids` is never changed.

## What does not work, or is unverified

- No finite element run: the sets exist in the mesh, but no load or support
  was applied to them, and a finer grid, refinement and higher-order elements
  were not tried.
- Helper volumes are often concave (the helper for a hole wall is a tube). The
  feature 2 thread reported that `check_if_node_is_inside_triangles` in
  `projects/GEN/SDF/src/fn_SDF_Raycast.cpp` on main loses inside points for
  concave parts, so such helpers depend on that being fixed (feature 18).
- 3D only. Only `mesh` solids can carry regions; primitives are refused.
- The default phase model is "first listed solid wins, the rest is void". A
  design with a `csg` tree needs the base table from feature 5, passed as
  `base=`; the two were not run together. Without it, a design that has a `csg`
  tree gets a warning, because cut-outs are ignored.
- Overlapping regions: the first one wins, with a warning.
- The check is by sampling, so a defect smaller than the sample spacing can
  pass. Samples within a few percent of the helper thickness from the patch
  boundary are not scored.
- No boundary-condition input is generated. The plan gives set names, kind and
  value for feature 13 to use.
- Vertex-group paint is read through a Python loop over vertices, which will
  be slow on large meshes.

## Additions to the design file

All optional, all ignored by code that does not know them:

- region `pair` (contact partner), region `painted_with`.
- `box` selector keys: `min` and `max`, or `center` and `size`.
- top-level `region_helpers`: the helper volumes, each with `id`, `kind`,
  `helper_for` and `file` or `params`. They are deliberately not in `solids`:
  without a `csg` tree a design means "join all solids", and an independent
  review found that a unit cube with one painted load then measured 1.198.
- top-level `regions_plan`: path of the saved plan.

## Should this continue?

Yes. The gate set in the first version of these notes, a real mesh with the
predicted sets, is passed. Next: apply a load and a support on the sets in a
full run (with feature 13), join with feature 5's phase table, measure how the
area loss falls with element size, and move the helper with the surface during
shape optimization. Position selection in C++ remains the better answer for
many small regions.
