# Crisp CAD edges with a smooth optimized boundary

How to optimize a part whose fixed CAD features keep sharp edges while the free boundary comes out
smooth. A wall flange, a square load block and a pipe in a solid ring are joined by an optimized
web. Case 0 checks the design sensitivities against finite differences. Cases 1 and 2 optimize the
web without and with the {doc}`level-set design variable filter <LevelSet_ADV_Filter>`.

```{exa-summary} projects/EXA/optimization/LevelSet_CAD_Design
```

## The idea

A smooth boundary and a crisp edge ask for opposite things from one level set. The filter removes
everything narrower than its radius, corners included, and even an unfiltered level set cannot hold
a corner inside a cell: MORIS cuts each cell edge once per level set, so the corner is cut off.
The deck gives the two kinds of boundary level sets of their own:

- **CAD faces.** Every smooth face is one level set with an exact field function and no
  `discretization_mesh_index`. It has no design variables, so neither the optimizer nor the filter
  can move it. An edge of the part is where two faces cross. The cells there are cut twice, once by
  each face, and a mesh vertex lands on the corner.
- **Free boundary.** One B-spline level set carries all design variables. `adv_filter_radius` is
  set on this geometry only.
- **Phase table.** It joins them. The first geometry is the most significant bit and 1 is its
  positive side. The table puts the pipe hole first, then the CAD solids, then the web, so the
  optimizer can neither fill the pipe nor remove material from the flange, block or ring.

```{figure} img/LevelSet_CAD_Design_designs.png
:alt: Starting design, and the last designs without and with the filter, with zooms on a corner of the load block and on the ring around the pipe.

Top: the starting design, and the last designs without (case 1) and with (case 2) the filter. Bottom: the marked windows on the cell grid. In the filtered design the corner of the load block is
still square, and the free boundary is smooth instead of ragged.
```

## Problem

| | Case 0: sensitivity check | Cases 1, 2: optimization |
|---|---|---|
| Domain | 2 × 1 plate on [0, 2] × [0, 1] | same |
| Mesh | 16 × 8 cells (h = 1/8), 180 design variables | 80 × 40 cells (h = 1/40), 3444 design variables |
| CAD part | flange x < 0.1013; block x > 1.8287, \|y − 0.5\| < 0.2613; pipe at (0.95, 0.5), radius 0.1313, in a ring of radius 0.2013 | same |
| Free boundary | seeded with a staggered grid of 13 holes, radius 0.15 | same |
| Material | linear elastic, E = 1, ν = 0.3 | same |
| Supports | left edge x = 0 clamped (Nitsche) | same |
| Load | traction (0, −10) on the right edge, y ∈ [0.45, 0.55] | same |
| Optimization | none (SWEEP at the initial design) | minimum strain energy; volume ≤ 0.9729, half the domain without the pipe hole |
| Filter | radius 1.5 h | case 1: off; case 2: radius 4 h |

The CAD dimensions keep every face off the cell edges, because MORIS cannot cut exactly through a
mesh node.

## Setup in MORIS

**Mesh (HMR).** One quadratic Lagrange mesh and one quadratic B-spline mesh, shared by the
displacements and the level set.

**Geometry (GEN).** Five `USER_DEFINED` geometries for the CAD faces (flange face, block face, block
sides, ring, pipe hole), then the web with `discretization_mesh_index` = 0, bounds ±3h and
`adv_filter_radius`. The two block sides share one level set because they are too far apart to meet
in one cell. All six set `use_cell_order_intersection`, so the cut follows the quadratic level set
inside each cell. `phase_table()` in the deck writes the 64 entries of the `phase_table` parameter.

**Physics (FEM).** As in {doc}`LevelSet_ADV_Filter`. The bulk phases are 0 (pipe hole), 1 (material)
and 2 (removed by the optimizer); only phase 1 is analysed.

**Optimization (OPT).** The in-tree `MMA` with `step_size` 0.05, `penalty` 100 and 60 iterations.
The conservative inner loop stays off (`max_inner_its` = 0). With it the holes of the seed do not
merge: cutting the thin member between two holes raises the strain energy, so those steps are
rejected.

## Results

**Sensitivities (case 0).** Analytic and central-difference sensitivities agree for all 180 design
variables, within 5 × 10⁻⁶ of the largest entry for the strain energy and 4 × 10⁻⁹ for the volume.

**Optimization.**

| | Case 1, no filter | Case 2 with filter 2 h | Case 2, filter 4 h |
|---|---|---|---|
| Iterations | 54 (stopped, see below) | 60 | 60 |
| Final volume (limit 0.9729) | 0.9728 | 0.9727 | 0.9729 |
| Final strain energy | 37.26 | 40.73 | 40.66 |
| Ripple of the boundary (cells) | 0.126 | 0.112 | 0.099 |
| Turning of the boundary (degrees per cell of length) | 19.0 | 9.2 | 6.6 |
| Closest mesh vertex to the corners of the load block | 1 × 10⁻¹⁶ | 1 × 10⁻¹⁶ | 1 × 10⁻¹⁶ |

Ripple is the RMS distance of the boundary from its Gaussian-smoothed self (standard deviation one
cell). Turning is the total change of direction along the boundary, measured between points half a cell
apart; it counts real corners too. None of the runs is converged.

Both filtered designs are 9 % more compliant than the unfiltered one, because the thin members that the unfiltered run grows between
the ring and the outline are narrower than the filter allows. The radius of 4 h gives the smoother boundary at the same stiffness as 2 h.

Case 1 stopped in iteration 55, because its ragged boundary left slivers that the mesh cut cannot handle.
It is included for comparison and is not part of the test suite.

## Using it for another part

1. Write one field function per smooth face, negative on the solid side. Faces that meet at an edge
   need separate functions; faces that never share a cell can share one.
2. Add the faces to `GEN::GEOMETRIES` without `discretization_mesh_index`, and the B-spline web last
   with `adv_filter_radius`.
3. Write the phase table: 2ⁿ entries for n geometries.
4. Keep the seed's holes and the members between them wider than the filter radius.

- The corner is exact in 2D, where at most two of the faces cross in one cell. More faces in one
  cell, and 3D parts, are not covered by this example.
- Where the free boundary meets a CAD face it may form an edge of its own. The filter smooths the
  level set of the web, not that junction.
- The limits of the filter apply: one processor, no remeshing and no in-place level-set
  reinitialization during the optimization.

## What the test checks

- **Case 0:** analytic and central-difference sensitivities agree for every design variable, within
  10⁻⁵ of the largest analytic entry, for both criteria.
- **Case 2:** the final design meets the volume limit and its strain energy is at least 20 % below the
  initial one. In the initial and the final design, a mesh vertex lies on both corners of the load
  block (within 10⁻¹⁰).

## Run it

```bash
ctest -R LevelSet_CAD_Design --output-on-failure     # in a build with MORIS_USE_EXAMPLES=ON
```

The two ctests are `LevelSet_CAD_Design_0-1-procs` and `LevelSet_CAD_Design_2-1-procs`. They take
about one and four minutes.
