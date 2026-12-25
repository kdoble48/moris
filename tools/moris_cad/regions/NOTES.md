# Loads and supports painted on faces (roadmap feature 6)

Status: exploration slice. The Python side works and is tested. **Nothing here
has been run against a Moris binary**: no binary or image was available in
this container, so the side-set names are predictions from reading the source,
checked only against the names used in the repository's own examples.

## What it does

1. In Blender, mark faces as `moris:<kind>:<id>` (for example
   `moris:fixed:clamp`) with a material slot, a Boolean face attribute or a
   vertex group. Kinds: `fixed`, `displacement`, `traction`, `pressure`,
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
- Unknown keys in `design.json` are kept. Planning twice does not stack helpers.

## What does not work, or is unverified

- **Not run in Moris.** Unknown: whether XTK is robust where a helper wall
  crosses the body's surface at a sharp edge, and how badly the signed-distance
  route rounds a helper that is 2.5 elements thick.
- Helper volumes are often concave (the helper for a hole wall is a tube). The
  feature 2 thread reported that `check_if_node_is_inside_triangles` in
  `projects/GEN/SDF/src/fn_SDF_Raycast.cpp` on main loses inside points for
  concave parts, so such helpers depend on that being fixed (feature 18).
- 3D only. Only `mesh` solids can carry regions; primitives are refused.
- The default phase model is "first listed solid wins, the rest is void". A
  design with a `csg` tree needs the base table from feature 5, passed as
  `base=`; the two were not run together.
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
- helper solids carry `helper_for: <region id>` and are not referenced by `csg`.
- top-level `regions_plan`: path of the saved plan.

## Should this continue?

Yes, with one gate first: run the generated `<Geometries>` block for the
bracket through `moris --meshgen` and read the side-set names and areas from
the Exodus file. That is about an hour once the image exists, and it decides
between helper volumes and position selection in C++. After that: join with
feature 5's phase table, feed feature 13, and move the helper with the surface
during shape optimization.
