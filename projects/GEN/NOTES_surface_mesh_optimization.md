# Optimizing imported shapes (roadmap feature 17)

Exploration notes. An imported surface mesh (`geometry_type = surface_mesh`, OBJ or STL) can now carry design
variables, and its intersection nodes report sensitivities with respect to them.

## What works

**Shape variables.** Every vertex `x0` of the imported mesh is mapped to

    y = x0 + sum_k w_k(x0) d_k                        free-form control lattice
    x = c + R(theta) diag(s * a) (y - c) + t          stretch, scale, rotation, translation

| Parameter | Meaning | Default |
|---|---|---|
| `translation_x/y/z` | `t` | 0 |
| `rotation_x/y/z` | `theta` in radians, `R = Rz Ry Rx`; 2D uses `rotation_z` only | 0 |
| `uniform_scale` | `s`, about `deformation_center` | 1 |
| `stretch_x/y/z` | `a`, along the reference axes, about `deformation_center` | 1 |
| `deformation_center` | `c`, constant | origin |
| `lattice_cells`, `lattice_min`, `lattice_max` | control lattice box and cells per axis | no lattice |
| `lattice_basis` | `linear` (local, kinks at lattice planes) or `bernstein` (classic FFD, smooth, global) | `linear` |
| `lattice_displacements` | (initial) `d_k`, x-fastest, components of one control point together | 0 |
| `lattice_displacement_lower_bound/upper_bound` | if lower < upper, every `d_k` component is a design variable | constant |

The first four rows are `Design_Variable` parameters, so each can be a constant or a design variable
(`tParameters.set( "translation_x", Design_Variable( -1.0, 0.0, 1.0 ) )`), exactly like `radius` of a sphere.
With everything at its default the vertices are not touched at all, so existing inputs behave as before.

**Sensitivities.** For a background edge `p(xi) = P0 + (1 + xi)/2 (P1 - P0)` that cuts a facet with vertices `V_i`
and (unnormalized) normal `n` at barycentric weights `b_i`:

    d xi / d V_i = 2 b_i n^T / (n . (P1 - P0))
    d xi / d P0  = -(1 - xi) n^T / (n . (P1 - P0))
    d xi / d P1  = -(1 + xi) n^T / (n . (P1 - P0))

Reason: with the weights held fixed, the facet point under the intersection moves by `sum_i b_i dV_i`; any other
motion of the facet at that point is tangential and does not move its plane there to first order.
`Intersection_Node_Surface_Mesh::append_dcoordinate_dadv` chains this with `dV_i / d(variable)` from the map
above and passes parent node sensitivities on, in the same way as the level-set intersection node.

**Where the code is.**

- `src/ADV/cl_GEN_Surface_Mesh_Deformation.hpp`: the map, its derivatives, and the edge-facet intersection with
  its derivatives. No MORIS or third-party include, so it builds and tests on its own.
- `src/ADV/cl_GEN_Surface_Mesh_Geometry.*`: parameters, ADVs, moving the `sdf::Object` vertices, facet lookup.
- `src/PDV/cl_GEN_Intersection_Node_Surface_Mesh.cpp`: sensitivities and ADV IDs.

## Where the derivative is invalid

`Edge_Facet_Intersection::get_derivative_status()` reports these:

- **Intersection on a facet boundary** (an edge or vertex shared by facets). The position is continuous but the
  derivative jumps, so only one-sided derivatives exist; the code returns the one of the facet it finds. The same
  happens over a finite step whenever an intersection crosses to a neighboring facet. The test
  "Surface Mesh Intersection Invalid Derivative" shows a case with one-sided derivatives +1 and -1.
- **Edge parallel to the facet.** `n . (P1 - P0)` goes to zero and the derivative is unbounded. Returned as zero.
- **Intersection on a parent node** (`|xi| = 1`). The next step moves the intersection onto a different edge, and
  the cut topology of the background mesh changes. This is the same limitation the level-set path has.
- **Degenerate facets** (zero area) have no normal.

Also not differentiable, by construction: vertices outside of the lattice box are clamped to the box (continuous,
but with a kink in the deformed shape at the box surface), so keep the part inside of the box. The derivative with
respect to the lattice variables is unaffected, because the weights only depend on the imported positions.

## What was tested, and how

1. **Full GEN test executable** (`GEN-test.exe`, `develop` plus this change, optimized build in the project's
   Docker image with Trilinos 15.1.1, serial). All 11 surface mesh test cases pass: the 7 in
   `test/ut_GEN_Surface_Mesh_Deformation.cpp` and the 4 in `test/ut_GEN_Intersection_Surface_Mesh.cpp`, which
   includes the existing "Engine Surface Mesh Intersections" case. Derivatives of the map, of the edge-facet
   intersection, and of the full chain (design variables to deformed mesh to intersection node coordinates, 2D
   and 3D, rigid motion, scale, stretch, lattice with both bases) match central finite differences.
2. Of the 58 GEN test cases in that build, 50 pass. The 8 that fail (ADV filter, B-spline fields, level-set
   intersections, property) all stop with `Linear_Solver_Amesos::solve_linear_system - solver not implemented`,
   which is the image's Trilinos configuration and not touched by this change.
3. `test/ut_GEN_Surface_Mesh_Deformation.cpp` also builds and passes standalone (g++ 13, only Catch and the new
   header).

4. **One end-to-end optimization**, in a scratch build of this branch with feature 18 (pull request 108) merged
   in and `this->invalidate_bvh();` added at the end of `update_vertex_coordinates()`. The case is a 2 x 1
   plate (40 x 20 elements), fixed on the left and loaded on the right, with an octagonal hole imported from an
   OBJ file whose `translation_x` and `translation_y` are design variables. This goes through `Design_Factory`,
   `Geometry_Engine`, XTK and the PDV host manager.
   - Gradient check with the OPT sweep at two hole positions: the analytic gradient of the strain energy matches
     central finite differences to 6 digits (for example -4.129057e-02 against -4.129051e-02, and 2.2247185e-01
     against 2.2247189e-01).
   - 40 MMA iterations: the strain energy drops from 12.60 to about 11.85 in the first 8 iterations, with the
     hole moving by about 0.2 in both directions, to near the mid-height of the plate. After that the optimizer
     oscillates within about 0.2 % of the objective and does not settle (see item 5 below).

Not run: a debug build with assertions, a 3D optimization, lattice variables in an optimization, and anything in
parallel. `Design_Factory` with lattice ADVs is compiled but has not been run.

## Found on the way (not fixed here, feature 18 owns the function)

`Surface_Mesh_Geometry::compute_intersection_local_coordinate` as it is on `develop`:

- In 2D it returns the first intersection along the whole line through the parents, including ones behind the
  first parent. Edge (0.6, 0) to (0.6, 0.8) against the rhombus scaled by 2 gives -2.25 instead of 0.25.
- In 3D with row vector coordinates (what `Background_Node` holds) it fails the `set_column` assertion in a debug
  build, and returns a wrong value without assertions (0.742 instead of 0.633 for the tetrahedron test edge).

Feature 18 (pull request 108) replaces the body of that function. Because of this, the 3D sections of the new
tests compute the intersection in the test and check the geometry's sensitivities directly; the 2D sections go
through the raycast and the intersection node, with edges that run from outside to inside.

## Remaining work for a full optimization run

1. **Finish the merge with feature 18.** Its branch (pull request 108) is merged into this one, and
   `update_vertex_coordinates()` calls `Object::invalidate_bvh()`. Still to do: switch the 3D test sections to
   the raycast, and let the raycast return the facet index and barycentric weights so that
   `find_intersected_facet()` (a loop over all facets per intersection node) can go.
2. **End-to-end sensitivity check as a unit test** (done once by hand in 2D, see above): `Geometry_Engine` plus `PDV_Host_Manager` with a surface mesh
   that has ADVs, dIQI/dADV against finite differences (the level-set tests in
   `ut_GEN_Intersection_Level_Set.cpp` are the template). This also covers `Design_Factory`.
3. **Background nodes on the surface.** `Geometric_Region::INTERFACE` nodes and parents on the interface get no
   sensitivity; decide whether to perturb or to treat them like the level-set path does.
4. **Several intersections on one edge** (thin features): only the first one is used, and the FIXME in the
   raycast about three or more intersections is still open.
5. **Non-smoothness in practice.** A gradient optimizer will see kinks at every facet boundary crossing, and
   whenever the surface crosses a background node. The hole optimization above shows it: after the first 8
   iterations the objective jitters by about 0.2 % and MMA keeps stepping back and forth. Options:
   move limits tied to the facet size, or averaging the two one-sided derivatives when the status is
   `ON_FACET_BOUNDARY`. Needs experiments.
6. **Keeping the shape valid.** Lattice displacements can fold the surface onto itself; bounds are the only
   protection now. `uniform_scale` and the stretches are redundant if both are variables. Euler angles lose a
   degree of freedom at `rotation_y = +-90 degrees`; fine for small corrections, not for free rotation.
7. **ADV bookkeeping.** Lattice ADVs get room in the `ADV_Manager` by registering throwaway design variable IDs
   in `Design_Factory`. It works because the manager only counts them, but a proper "create N anonymous ADVs"
   call on `ADV_Manager` would be cleaner. This also relies on design variable IDs being `sint` (true on
   `develop`; on `main` they are `char` and would overflow).
8. **Parallel runs.** The surface mesh lives on every processor and its ADVs are primitive ADVs; untested.
9. **Input and output.** The new parameters are not exposed in the mesh generator XML
   (`cl_Library_IO_Meshgen.cpp`) or in `design.json`. `get_design_info()` is still empty; writing the deformed
   mesh per iteration (OBJ) would let Blender show the optimized shape (features 3 and 11).
10. **Worth a look:** `Intersection_Node_Level_Set::append_dcoordinate_dadv` does not multiply the incoming
    `aSensitivityFactor` into the factor it passes to its parents. The surface mesh node does. For intersection
    nodes whose parents are themselves intersection nodes, one of the two is wrong.

## Continue?

Yes. The math is small, exact and cheap, and the hook into the existing sensitivity path needed no change to the
PDV code, and a first end-to-end optimization moves an imported hole the right way with correct gradients. The
real risk is item 5: convergence stalls on the noise of the cut mesh, so items 1 and 5 are next.
