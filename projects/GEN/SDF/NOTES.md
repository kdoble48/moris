# Fast geometry queries on surface meshes (roadmap feature 18)

## What changed

- `cl_SDF_BVH.*` is a bounding volume hierarchy over the facets of an `sdf::Object`: triangles in 3D, line segments in 2D. It holds its own copy of the facet coordinates and depends only on `moris_typedefs.hpp` and the standard library. All queries are `const`.
- `raycast_point()` and `compute_distance_to_facets()` in `fn_SDF_Raycast.*` now use the tree. The previous implementations are kept as `raycast_point_legacy()` and `compute_distance_to_facets_legacy()`, because the tests compare against them.
- `compute_ray_facet_intersections()` is new. It intersects a ray in any direction with the facets in global coordinates.
- `gen::Surface_Mesh_Geometry::compute_intersection_local_coordinate()` uses it. It no longer shifts, rotates, scales and resets the whole surface mesh for every cut edge. `transform_surface_mesh_to_local_coordinate()` is left in place but is no longer called.
- An edge that crosses the surface an even number of times is reported as not intersected, because both of its nodes are on the same side.
- `raycast_point()` returns `UNSURE` for a point on a facet, which GEN already maps to `Geometric_Region::INTERFACE`.
- `sdf::Object` caches the tree (`get_bvh()` builds it on first use). `rotate()`, `scale()`, `shift()` and `reset_coordinates()` drop it. Code that moves facet vertices in another way must call `Object::invalidate_bvh()`.

## How rays through edges and vertices are handled

A line is counted as crossing a triangle if, seen along the line, the line is on the same side of all three edges. If the line passes exactly through an edge or a vertex, the tie is broken as if the line was moved by an infinitesimal amount in a fixed direction. The edge test gives bit-identical results for the two triangles that share an edge, so a crossing through a shared edge or vertex is counted exactly once, and a line that only touches the surface is counted zero or two times. In 2D the same is done with the side of the line each vertex lies on. This follows the idea of Woop, Benthin and Wald, "Watertight Ray/Triangle Intersection" (2013).

So for a closed surface a single cast along a coordinate axis decides. The old code returned "unsure" in these cases and rotated the whole object by a random angle until a cast succeeded, with no bound on the number of tries.

`BVH::get_region()` is deterministic and always returns:

1. Point on a facet (within `1e-12` of the model size): `ON_SURFACE`. `raycast_point()` returns `UNSURE` for it. `sdf::Core::raycast_mesh()` counts such a node as outside.
2. Cast along x. Count crossings in front of and behind the point. If the total is even, the count in front decides.
3. If the total is odd, the surface is not closed along that line. Try y, z, then four fixed oblique directions.
4. If no direction is consistent, the winding number decides.

`BVH::compute_winding_number()` is available on its own for surfaces with gaps. It is a direct sum over all facets, so it costs as much as one old raycast.

## Results

The comparisons and the timing table are from a standalone build of the real SDF sources (see "How this was tested"), `-O2`, one core. The same tests and benchmark were then run in a real MORIS build in the project's Docker image, with the same outcome and similar times.

Inside/outside against the old code, 0 mismatches in all cases:

| Mesh | Points |
|---|---|
| `tetrahedron.obj` (existing test mesh) | 5000 random |
| `rhombus.obj` (existing test mesh, 2D) | 5000 random |
| Sphere, 528 triangles | 3000 random |
| Torus, 1024 triangles | 3000 random |
| Block with a square hole, 32 triangles | 3000 random, also checked against the exact answer |
| Circle and five-pointed star polygons (2D) | 3000 random each |

The tree also agrees with the winding number on all of these, and with a loop over all facets on 2000 random lines, rays and segments in 2D and in 3D.

Scaling on a torus, microseconds per query:

| Triangles | Build [ms] | Point, old | Point, new | Speedup | Cut edge, old | Cut edge, new | Speedup |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 0.07 | 1.5 | 0.57 | 3 | 186 | 0.36 | 520 |
| 1,024 | 0.29 | 4.9 | 0.78 | 6 | 749 | 0.44 | 1,700 |
| 4,096 | 1.5 | 21 | 0.94 | 23 | 3,170 | 0.50 | 6,300 |
| 16,384 | 7.3 | 176 | 1.2 | 150 | 13,400 | 0.63 | 21,000 |
| 65,536 | 29 | 909 | 1.7 | 550 | 81,900 | 0.94 | 87,000 |
| 262,144 | 120 | 11,800 | 2.8 | 4,300 | 358,000 | 1.4 | 250,000 |

The old cost grows linearly with the number of triangles, the new cost with its logarithm. "Cut edge, old" is the shift, rotate, scale, cast, reset sequence of `Surface_Mesh_Geometry`, reproduced in the test.

Run the benchmark with `SDF-test "[SDF_BVH_benchmark]"`. It is hidden from the default test run.

## Full MORIS runs

`moris --meshgen` with a surface mesh geometry on a regular grid, built without Docker with the project's `native-build` script (test build, asserts off):

| Case | `main` | This branch |
|---|---|---|
| `rhombus.obj`, 2D, 21 x 21 cells of 0.1 | crashes in XTK ("UNDEFINED TEMPLATE ID") | runs, inside area 0.4982, exact 0.5 |
| Sketch outline with holes, 2D (from the sketch thread) | crashes | runs |
| `tetrahedron.obj`, 3D, 12 x 12 x 12 cells of 0.1 | aborts | runs, inside volume 0.1166, exact 0.1179 |

| Cube with faces at quarter-cell positions, 3D | not run | runs, inside volume 0.1236, exact 0.125 |

The remaining difference is at corners and sharp edges that fall inside one cell. The total area and volume are exact.

Two changes were needed for this, on top of the faster queries:

- An edge with two crossings (a corner or thin wall between two nodes) was reported as intersected although both nodes are on the same side. The decomposition has no template for that. Such edges are now not intersected, as for a level set.
- Nodes that the decomposition creates on the surface were classified as inside or outside by raycast, more or less at random. Cells next to the surface then went to the wrong side: the rhombus lost 11% of its area. They are now reported as on the interface.

A third change came from the independent review: a grid edge that only touches a sharp edge of the surface hits two facets at one point. The two hits were merged into one before the even/odd count, so the edge looked cut although both of its nodes are outside, and the cube case stopped in XTK. `compute_ray_facet_intersections()` now has `aKeepDuplicates`, and the cut decision uses it. `ut_SDF_BVH` checks 72 such segments on a cube.

## Bugs found in the old code

1. `check_if_node_is_inside_triangles()` overwrote its result in every loop pass, so only the last pair of intersections counted. Points inside a concave part or a part with a hole were reported as outside. Fixed with a `break` (also reported by the Blender export thread). The drilled block test covers it.
2. `compute_distance_to_facets()` in 3D erased entries from its lists while looping over them, and looked up the bounding box of the wrong facet. It dropped valid intersections and kept some behind the point. The legacy function is unchanged. The new one does not have the problem.
3. The edge transformation in `Surface_Mesh_Geometry` applied the matrix whose columns are the new basis vectors, instead of its transpose, and for edges along x it cast along y. The result is only right if that matrix is symmetric. In the test, the code as written agrees with its intended result on 142 of 300 edges in 2D and on 107 of 300 in 3D. The one existing test edge is in the lucky half. The new code does not transform anything. This was found with a copy of the transformation in the SDF test, not by running GEN.

## What is not done

- XTK and the workflow tests were not built or run, only `SDF-test` and `GEN-test`.
- The full runs above were only checked through total area and volume, not looked at in ParaView, and only on three small cases.
- An edge with three or more crossings uses the first one. An edge with two crossings is ignored, so features thinner than a cell are lost without a warning.
- The old check for multiple crossings in `compute_intersection_local_coordinate()` was inverted (it stopped the run when the third crossing was beyond the edge). It is removed.
- No threading was added. The queries are ready for it. The loops that call them (`Core::raycast_mesh`, the GEN intersection node queue) still write shared state.
- The winding number is not accelerated. A hierarchical evaluation (Barill et al., "Fast Winding Numbers for Soups and Clouds", 2018) could reuse the tree.
- The signed distance computation in `cl_SDF_Core.cpp` (`calculate_udf`, `sweep`) still loops over triangles its own way. A nearest-facet query on the tree would replace it.
- The tree is split at the median. A surface area heuristic would give faster queries for meshes with very uneven triangle sizes.
- ArborX is not used and not needed.
- Points closer to the surface than about `1e-12` of the model size count as on the surface. This tolerance is not a parameter yet.

## Should this continue?

Yes. The change is self-contained, removes the main cost for detailed CAD meshes, and makes surface mesh geometries run through XTK at all. The next steps in order: run the XTK and workflow tests, add a full-run regression case for a 2D and a 3D surface mesh to the examples, warn about features thinner than a cell, then thread `Core::raycast_mesh`.

## How this was tested

**In MORIS, Docker image `moris:deps` (GCC 11, Trilinos 15.1.1), warnings as errors:** `configure-moris build_opt -DBUILD_MAIN=OFF -DBUILD_GEN=ON -DBUILD_SDF=ON -DMORIS_USE_TESTS=ON`, then `ninja SDF-test GEN-test`.

- `SDF-test`: all 6 test cases pass (359 assertions), including `ut_SDF_Core` and the new `ut_SDF_BVH`.
- `GEN-test`: 19 of 23 test cases pass, including both surface mesh cases. The 4 that fail are level set and field tests that stop with "Linear_Solver_Amesos::solve_linear_system - solver not implemented", a solver the image does not have. They do not use a surface mesh.

**Standalone, before the image existed.** MORIS itself needs Trilinos and more, so the SDF library and its tests were first built on their own:

- Ubuntu 24.04, g++ 13, packages `libarmadillo-dev libopenmpi-dev libboost-dev`.
- Flags `-std=c++17 -O2 -DMORIS_USE_32BIT -DMORIS_USE_ARMA -DF77ADD_`, include paths of all `projects/*/src` folders, `include/` for Catch, and a generated `paths.hpp`.
- Compiled: `cl_SDF_BVH`, `cl_SDF_Object`, `cl_SDF_Facet`, `cl_SDF_Triangle`, `cl_SDF_Line`, `cl_SDF_Facet_Vertex`, `fn_SDF_Raycast`, the SDF `test_main`, `ut_SDF_BVH`, `ut_SDF_Raycast`, `ut_SDF_Triangle`, `ut_SDF_Line`, `ut_SDF_Object`, plus `cl_MTK_Cell`, `cl_Logger`, `cl_GlobalClock`, `cl_Communication_Tools`, `cl_Communication_Manager` and `cl_Git_info`.
- Linked with `-larmadillo -llapack -lblas -Wl,--unresolved-symbols=ignore-all`. The ignored symbols are MTK and parameter list code that the tests include but do not call.
- Result: all test cases pass, including the existing raycast, triangle, line and object tests. `ut_SDF_Core` was not built there because it needs an MTK mesh.
