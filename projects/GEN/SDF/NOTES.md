# Fast geometry queries on surface meshes (roadmap feature 18)

## What changed

- `cl_SDF_BVH.*` is a bounding volume hierarchy over the facets of an `sdf::Object`: triangles in 3D, line segments in 2D. It holds its own copy of the facet coordinates and depends only on `moris_typedefs.hpp` and the standard library. All queries are `const`.
- `raycast_point()` and `compute_distance_to_facets()` in `fn_SDF_Raycast.*` now use the tree. The previous implementations are kept as `raycast_point_legacy()` and `compute_distance_to_facets_legacy()`, because the tests compare against them.
- `compute_ray_facet_intersections()` is new. It intersects a ray in any direction with the facets in global coordinates.
- `gen::Surface_Mesh_Geometry::compute_intersection_local_coordinate()` uses it. It no longer shifts, rotates, scales and resets the whole surface mesh for every cut edge. `transform_surface_mesh_to_local_coordinate()` is left in place but is no longer called.
- `sdf::Object` caches the tree (`get_bvh()` builds it on first use). `rotate()`, `scale()`, `shift()` and `reset_coordinates()` drop it. Code that moves facet vertices in another way must call `Object::invalidate_bvh()`.

## How rays through edges and vertices are handled

A line is counted as crossing a triangle if, seen along the line, the line is on the same side of all three edges. If the line passes exactly through an edge or a vertex, the tie is broken as if the line was moved by an infinitesimal amount in a fixed direction. The edge test gives bit-identical results for the two triangles that share an edge, so a crossing through a shared edge or vertex is counted exactly once, and a line that only touches the surface is counted zero or two times. In 2D the same is done with the side of the line each vertex lies on. This follows the idea of Woop, Benthin and Wald, "Watertight Ray/Triangle Intersection" (2013).

So for a closed surface a single cast along a coordinate axis decides. The old code returned "unsure" in these cases and rotated the whole object by a random angle until a cast succeeded, with no bound on the number of tries.

`BVH::get_region()` is deterministic and always returns:

1. Point on a facet (within `1e-12` of the model size): `ON_SURFACE`. `raycast_point()` maps this to `OUTSIDE`, as the old 3D code did.
2. Cast along x. Count crossings in front of and behind the point. If the total is even, the count in front decides.
3. If the total is odd, the surface is not closed along that line. Try y, z, then four fixed oblique directions.
4. If no direction is consistent, the winding number decides.

`BVH::compute_winding_number()` is available on its own for surfaces with gaps. It is a direct sum over all facets, so it costs as much as one old raycast.

## Results

All numbers are from a standalone build of the real SDF sources (see "How this was tested"), `-O2`, one core.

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

## Bugs found in the old code

1. `check_if_node_is_inside_triangles()` overwrote its result in every loop pass, so only the last pair of intersections counted. Points inside a concave part or a part with a hole were reported as outside. Fixed with a `break` (also reported by the Blender export thread). The drilled block test covers it.
2. `compute_distance_to_facets()` in 3D erased entries from its lists while looping over them, and looked up the bounding box of the wrong facet. It dropped valid intersections and kept some behind the point. The legacy function is unchanged. The new one does not have the problem.
3. The edge transformation in `Surface_Mesh_Geometry` applied the matrix whose columns are the new basis vectors, instead of its transpose, and for edges along x it cast along y. The result is only right if that matrix is symmetric. In the test, the code as written agrees with its intended result on 142 of 300 edges in 2D and on 107 of 300 in 3D. The one existing test edge is in the lucky half. The new code does not transform anything. This was found with a copy of the transformation in the SDF test, not by running GEN.

## What is not done

- **Not compiled or run inside MORIS.** There was no MORIS build in the container. `cl_GEN_Surface_Mesh_Geometry.cpp` and `cl_SDF_Core.cpp` were only checked with `g++ -fsyntax-only` against stubbed Trilinos headers. `ut_GEN_Intersection_Surface_Mesh` was not run. The CMake changes were not run.
- No threading was added. The queries are ready for it. The loops that call them (`Core::raycast_mesh`, the GEN intersection node queue) still write shared state.
- The winding number is not accelerated. A hierarchical evaluation (Barill et al., "Fast Winding Numbers for Soups and Clouds", 2018) could reuse the tree.
- The signed distance computation in `cl_SDF_Core.cpp` (`calculate_udf`, `sweep`) still loops over triangles its own way. A nearest-facet query on the tree would replace it.
- The tree is split at the median. A surface area heuristic would give faster queries for meshes with very uneven triangle sizes.
- ArborX is not used and not needed.
- A point on a facet that is seen edge-on by the first cast is found by the distance check, not by the cast. Points closer to the surface than about `1e-12` of the model size but not on it can be classified either way.

## Should this continue?

Yes. The change is small, self-contained and removes the main cost for detailed CAD meshes. The next steps in order: run the GEN and XTK surface mesh tests in the Docker image, decide whether a node on the surface should become `Geometric_Region::INTERFACE` (the tree reports it, `raycast_point()` currently hides it), then thread `Core::raycast_mesh`.

## How this was tested

MORIS itself needs Trilinos and more, so the SDF library and its tests were built on their own:

- Ubuntu 24.04, g++ 13, packages `libarmadillo-dev libopenmpi-dev libboost-dev`.
- Flags `-std=c++17 -O2 -DMORIS_USE_32BIT -DMORIS_USE_ARMA -DF77ADD_`, include paths of all `projects/*/src` folders, `include/` for Catch, and a generated `paths.hpp`.
- Compiled: `cl_SDF_BVH`, `cl_SDF_Object`, `cl_SDF_Facet`, `cl_SDF_Triangle`, `cl_SDF_Line`, `cl_SDF_Facet_Vertex`, `fn_SDF_Raycast`, the SDF `test_main`, `ut_SDF_BVH`, `ut_SDF_Raycast`, `ut_SDF_Triangle`, `ut_SDF_Line`, `ut_SDF_Object`, plus `cl_MTK_Cell`, `cl_Logger`, `cl_GlobalClock`, `cl_Communication_Tools`, `cl_Communication_Manager` and `cl_Git_info`.
- Linked with `-larmadillo -llapack -lblas -Wl,--unresolved-symbols=ignore-all`. The ignored symbols are MTK and parameter list code that the tests include but do not call.
- Result: 205 assertions in 5 test cases pass, including the existing raycast, triangle, line and object tests. `ut_SDF_Core` was not built because it needs an MTK mesh.
