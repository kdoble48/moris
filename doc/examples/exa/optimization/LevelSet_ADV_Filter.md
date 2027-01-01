# Level-set design variable filter

How the linear filter of the level-set design variables (Kreissl and Maute 2012, Eq. 12) works, why
level-set designs need it, and what it changes in an optimization. The level-set geometry
parameter `adv_filter_radius` turns it on. A second filter, [](#helmholtz-filter), is an option. Cases 0 and 1 check the filtered sensitivities
against finite differences on a plate with a hole. Cases 2 and 3 optimize a cantilever without
and with the filter.

```{exa-summary} projects/EXA/optimization/LevelSet_ADV_Filter
```

## What the filter does

A level-set geometry discretized on B-splines (`discretization_mesh_index` ≥ 0) has one design
variable per B-spline coefficient. Without a filter, each optimizer variable is a coefficient.
With `adv_filter_radius` = $r$ > 0, the optimizer keeps its variables $\psi$ and the design
field uses filtered coefficients

$$
\hat\phi_i = \sum_j F_{ij}\,\psi_j, \qquad
F_{ij} = \frac{\max(0,\; r - \lVert x_i - x_j \rVert)}{\sum_k \max(0,\; r - \lVert x_i - x_k \rVert)},
$$

where $x_i$ are the Greville points of the coefficients (the cell centres for uniform quadratic
B-splines). This is Eq. (12) of Kreissl and Maute (2012), who write the radius as $r_s h$
($r_s$ relative to the element edge length $h$) and filter the nodal values of a finite-element
level set; here the same weights act on the B-spline coefficients, so
`adv_filter_radius` $= r_s h$. Their motivation is the one shown below: "smoothing is
necessary to limit the spatial oscillations of the interface". The weights fall off linearly with distance, reach zero at the radius, and each row
sums to one, so a constant field stays constant and a linear field is reproduced wherever the
filter's neighbourhood is complete. The criteria sensitivities with respect to the optimizer's
variables are $F^\mathsf{T}$ times the sensitivities with respect to the coefficients. The
optimizer's bounds stay on $\psi$; because the weights are non-negative and sum to one,
$\hat\phi$ stays inside the same bounds.

```{figure} img/LevelSet_ADV_Filter_influence.png
:alt: One design variable's share given to its neighbours, and its effect on the design field, without the filter and with filter radii of 1.5 and 2 cells.

How far one design variable reaches. Top row: the design variables sit one per cell centre
(dots); the dashed circle is the filter radius; each coloured dot is the share of the centre
variable (red +) it receives. At radius 1.5 cells the variable keeps 39 % and passes 13 % to
each side neighbour and 2 % to each diagonal one; at 2 cells the shares are 24 %, 12 % and 7 %.
Bottom row: the change of the design field when that one variable changes by 1. Without the
filter it is one quadratic B-spline, reaching 1.4 cells from the centre (white line: 1 % of its
peak). With the filter the same change reaches 2.2 cells, with a half (1.5 cells) or a third (2 cells) of the peak.
```

## Why level-set designs need it

The optimizer moves every coefficient on its own. Even a uniform normal velocity, such as the
volume gradient that shrinks every member equally, is then applied unevenly: each coefficient's
gradient is the integral of its own basis function along the boundary, which depends on where
the boundary crosses the coefficient's support. On a boundary inclined to the grid this
modulation repeats every $h/\sin\theta$, so coefficient-wise steps write ripples into the
design field. A boundary aligned with the grid shows none.

Straight bars at angle $\theta$ to the grid, shrunk by pure volume descent in coefficient space
for one cell of boundary travel (RMS ripple of the boundary, in cells):

| Bar angle | Ripple wavelength | No filter | Filter 1.5 cells | Filter 2.5 cells |
|---|---|---|---|---|
| 0° | none | 0 | 0 | 0 |
| 15° | 4–8 cells | 0.034 | 0.008 | 0.0013 |
| 30° | 2–4 cells | 0.017 | 0.004 | 0.0010 |
| 45° | 1–2 cells | 0.008 | 0.001 | 0.0004 |

With the filter, one variable cannot make a bump narrower than about four cells, so the step
is smooth along the boundary. Barrera, Geiss and Maute (2022) use radius 1.5 cells in 2D and
1.8 cells in 3D.

## Problem

| | Cases 0, 1: sensitivity check | Cases 2, 3: optimization |
|---|---|---|
| Domain | 2 × 1 plate on [0, 2] × [0, 1] | same |
| Mesh | 12 × 6 cells (h = 1/6) | 40 × 20 cells (h = 1/20) |
| Design | one circular hole, centre (1.0, 0.5), radius 0.3; 112 design variables | staggered grid of 13 holes, radius 0.12; 924 design variables |
| Material | linear elastic, E = 1, ν = 0.3; material where the level set is positive | same |
| Supports | left edge x = 0 clamped (Nitsche) | same |
| Load | traction (0, −1) on the right edge | traction (0, −10) on the right edge, y ∈ [0.45, 0.55] |
| Criteria | strain energy and volume | strain energy and volume |
| Optimization | none (SWEEP at the initial design) | minimum strain energy, volume ≤ 1.0 (half the domain) |
| Filter | case 0: off; case 1: radius 1.5 h | case 2: off; case 3: radius 1.5 h |

## Setup in MORIS

**Mesh (HMR).** One quadratic Lagrange mesh and one quadratic B-spline mesh (index 0), on 12 × 6
or 40 × 20 cells. The displacement DOFs and the level set share B-spline mesh 0.

**Geometry (GEN).** One level-set geometry on B-spline mesh 0 (`discretization_mesh_index` = 0).
Cases 0 and 1 use a `CIRCLE` field. Cases 2 and 3 use a `USER_DEFINED` field
`Func_Hole_Grid`, the distance to the nearest of 13 hole centres minus the radius, clipped to
the coefficient bounds ±3h. They also set `use_cell_order_intersection`, so the cut follows the
quadratic level set inside each cell rather than its corner values. Cases 1 and 3 set
`adv_filter_radius` to 1.5 h. `IQI_types` is `IQIBulkStrainEnergy`, `IQIBulkVolume`.

**Cut and enrichment (XTK).** Conformal decomposition, enrichment of mesh 0, ghost
stabilization.

**Physics (FEM).** `STRUC_LIN_ISO` with `STRUC_LINEAR_BULK`, a symmetric Nitsche Dirichlet IWG
on side set 4 (`DIRICHLET_NITSCHE` penalty 100), a Neumann traction on side set 2, and
`GHOST_NORMAL_FIELD` with a `GHOST_DISPL` parameter of 0.01. Criteria: a `STRAIN_ENERGY` IQI
and a `VOLUME` IQI.

**Solver (SOL).** Direct `AMESOS_IMPL` solve with `Amesos_Klu`, one Newton iteration.

**Optimization (OPT).** Cases 0 and 1: `SWEEP` with `finite_difference_type = "all"` and
`finite_difference_epsilons = 1E-6` for every design variable (a single finite-difference mode
skips the analytic gradients). Cases 2 and 3: the in-tree `MMA` algorithm
(`step_size` 0.05, `penalty` 100, 100 iterations), objective strain energy divided by its initial
value, constraint volume / 1.0 − 1. No level-set reinitialization. The conservative inner loop is
off (`max_inner_its` = 0). With it, cutting the thin member between two holes is rejected because
it raises the strain energy, so the holes of the seed do not merge for many iterations. Rounding
then decides when they do, and the final design depends on the build.

## Results

### Sensitivities

| | Case 0, no filter | Case 1, filter 1.5 h |
|---|---|---|
| Design variables with a nonzero volume gradient | 36 | 64 |
| Worst analytic vs central-difference error, objective | 5 × 10⁻⁷ | 8 × 10⁻⁷ |
| Worst analytic vs central-difference error, constraint | 2 × 10⁻⁹ | 5 × 10⁻⁹ |
| Strain energy at the initial design | 23.773 | 22.717 |
| Volume at the initial design | 1.7243 | 1.7568 |

Errors are relative to the largest analytic entry. The filter couples each variable to its
neighbours, so more variables have a nonzero gradient, and the initial design is the filtered
field, so its criteria differ from case 0.

### Optimization

```{figure} img/LevelSet_ADV_Filter_designs.png
:alt: Cantilever starting design with 13 holes, and the final designs after 100 iterations without and with the filter, with zooms on the cell grid.

Top: the starting design. Middle: the final designs after 100 iterations without (case 2) and with
(case 3) the filter. Bottom: the marked window of both final designs on the cell grid. Without
the filter the members have kinked, ragged edges and small stray holes. With the filter the
members are smooth and the layout is simpler.
```

| | Case 2, no filter | Case 3, filter 1.5 h |
|---|---|---|
| Evaluations (100 iterations) | 101 | 101 |
| Final volume (limit 1.0) | 1.0007 | 1.0000 |
| Final strain energy | 30.18 | 32.20 |
| Turning of the boundary (degrees per cell of length) | 29.8 | 8.8 |
| Ripple of the boundary (cells) | 0.191 | 0.112 |

Turning is the total change of direction along the boundary, measured between points half a cell apart. Ripple is the RMS
distance of the boundary from its Gaussian-smoothed self (standard deviation one cell).

At the same volume the filtered design is about 7 % more compliant: the unfiltered run keeps thin
members and small holes that the filter removes. The filtered result is the same to six digits on
two builds of MORIS. The unfiltered one is not, because its path amplifies rounding: its strain energy, turning and
ripple change by up to a fifth from build to build. Neither run is a proven optimum; the example shows the trend.

## Using the filter in a deck

```cpp
aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
aParameterLists.set( "field_function_name", "Func_My_Seed" );
aParameterLists.set( "discretization_mesh_index", 0 );           // the filter acts on B-spline coefficients
aParameterLists.set( "discretization_lower_bound", -3.0 * h );
aParameterLists.set( "discretization_upper_bound", 3.0 * h );
aParameterLists.set( "adv_filter_radius", 1.5 * h );            // physical units; 0 = off (default)
```

- Use at least 1.5 cells in 2D and about 1.8 cells in 3D. A radius below the coefficient spacing
  changes nothing (each coefficient is its own only neighbour). For the final design on a fine
  mesh, a radius of 4 cells gives a visibly smoother boundary; see
  [](#choosing-the-radius).
- Seed the design with holes and members wider than the filter radius. The filter also acts on the
  starting design, and holes that are smaller than the radius disappear from it.
- To keep the edges of a fixed CAD part crisp in a filtered design, describe the part with level
  sets of its own; see {doc}`LevelSet_CAD_Design`.
- Keep the radius in physical units when the mesh is refined.
- In 3D, finish the design on a finer grid; see [](#finish-on-a-finer-grid).
- The filter is a parameter of level-set geometries on a B-spline mesh
  (`discretization_mesh_index` ≥ 0); properties and surface meshes do not have it. A negative
  radius is an error; a radius below the coefficient spacing logs a warning (the filter is then
  the identity).
- The filter works on any number of processors and gives the same filtered field and gradients,
  up to round-off. The order of the design variables does depend on the processor count, so
  match them by ID (`IjklIds` in the `ADV_Alg_*.hdf5` files) when you compare two runs.
- The in-place level-set reinitialization (`reinit_in_place`) writes coefficient values directly
  and is not supported with the filter, nor is remeshing during the optimization (the variables
  ψ belong to the old basis); the workflow stops with an error in both cases.
- Restart files hold the optimizer's variables ψ, so a warm restart continues the filtered run.

(helmholtz-filter)=
## The Helmholtz filter

`adv_filter_type` chooses the filter: `"linear"` (default) is the one described above, `"helmholtz"` solves a small diffusion problem
on the B-spline mesh of the design instead (Lazarov and Sigmund 2011):

$$
(\mathbf{M} + r^2\,\mathbf{K})\,\hat{\boldsymbol\phi} = \mathbf{M}\,\boldsymbol\psi,
$$

where $\mathbf{M}$ and $\mathbf{K}$ are the mass and the stiffness matrix of the B-splines and $r$ is `adv_filter_radius`. The influence of
one variable then fades out smoothly instead of ending at the radius. A constant field stays constant here too.

```cpp
aParameterLists.set( "adv_filter_type", "helmholtz" );
aParameterLists.set( "adv_filter_radius", 1.5 * h / 3.5 );      // smooths about as much as the linear filter with 1.5 h
```

The length $r$ is not the radius of the linear filter: $r = R / (2\sqrt{3}) \approx R / 3.5$ smooths about as much as the linear filter
with radius $R$ (Lazarov and Sigmund 2011). Case 3 with both filters:

| | Linear, $R = 1.5\,h$ | Helmholtz, $r = 1.5\,h / 3.5$ | Linear, $R = 2.5\,h$ | Helmholtz, $r = 2.5\,h / 3.5$ |
|---|---|---|---|---|
| Final volume (limit 1.0) | 1.0000 | 1.0000 | 0.9999 | 1.0000 |
| Final strain energy | 32.20 | 31.71 | 32.19 | 32.19 |
| Turning of the boundary (degrees per background cell of length) | 8.8 | 15.7 | 7.5 | 11.0 |

The Helmholtz filter is no clear gain here. At the smaller length its design is slightly stiffer, at the larger length both are equally
stiff, and its boundary is rougher in both comparisons. Start with the linear filter.

- The design mesh must be uniform, without refinement, with B-splines up to order 3.
- The filter matrix is dense. The run stops with an error above 20,000 coefficients, and setting up the filter needs about 14 GB of
  memory at that number.
- With quadratic B-splines and a small $r$ a few weights are slightly negative, so a filtered coefficient can exceed the optimizer's
  bounds by a few percent.

(choosing-the-radius)=
## Choosing the radius

{doc}`LevelSet_CAD_Design` compares no filter with radii of 2 and 4 cells on a finer mesh. The larger radius gives the smoother
boundary at the same stiffness.

Keep the material under the load fixed, as that example does with its load block. In a test of cases 2 and 3 on 80 × 40 cells with a
radius of 4 cells, the optimizer removed the loaded edge, and with it the load.

(finish-on-a-finer-grid)=
## 3D: finish on a finer grid

In 3D a coarse grid shows on the surface even with the filter: with linear elements every cut is
flat, so a curved wall is a set of facets one cell wide. Running the whole optimization on a fine
grid is slow. Optimize on the coarse grid first and use its design as the seed of a short run on a
finer one:

1. Set `output_mesh_file` in `GEN::GENERAL`. GEN then writes every level set as a nodal field, one
   Exodus file per design.
2. Save the nodal values of the design you want to refine on their regular grid.
3. In the fine deck, return their trilinear interpolation from the `USER_DEFINED` seed field,
   clipped to the coefficient bounds. The rest of the deck stays the same.

```{figure} img/LevelSet_ADV_Filter_fine_finish.png
:alt: A 3D part with a fixed load block and ring, joined by an optimized web, after the coarse run with visible facets and spikes and after the fine run with a smooth web.

A 2 × 1 × 0.5 part with a fixed wall plate, load block and ring. Only half of it is analysed; the
picture mirrors it. Both designs are filtered and drawn with flat facets, without any smoothing
in the picture. This part is not one of the example's cases.
```

| | Coarse run, design 29 | Fine run, 16 steps later |
|---|---|---|
| Cells (half part) | 24 × 12 × 3 | 48 × 24 × 6 |
| Filter radius | 0.167 (2 cells) | 0.125 (3 cells) |
| `step_size` | 0.03 | 0.02 |
| Volume of the half part, both on the fine grid | 0.2453 | 0.2432 |
| Strain energy, both on the fine grid | 2.649 | 2.455 |

The fine run also removed the two loose pieces that the coarse design had. A
small perimeter term (5 % of the initial objective) was added in the fine run only.

## What the test checks

- **Cases 0 and 1, on 1 and on 4 processors:** analytic and central-difference sensitivities agree for every design
  variable, within 10⁻⁵ of the largest analytic entry, for both criteria; the criteria at the
  initial design match reference values.
- **Cases 2 and 3:** the final volume is at its limit (within 0.5 %), and the strain energy matches
  a reference value, within 5 % without the filter and 0.1 % with it.

The filter itself is unit-tested by `GEN-test.exe "[adv_filter]"`: identity when off, constants
preserved, linear fields reproduced away from the edges, $F^\mathsf{T}$ the exact adjoint of
$F$, and the design field equal to an unfiltered field given $F\psi$. For the Helmholtz filter it also checks that a
cosine wave with wave number $k$ is damped by $1 / (1 + r^2 k^2)$.

## Run it

```bash
ctest -R LevelSet_ADV_Filter --output-on-failure     # in a build with MORIS_USE_EXAMPLES=ON
```

The four ctests are `LevelSet_ADV_Filter_<0..3>-1-procs`; cases 0 and 1 take about 5 s each,
cases 2 and 3 about 70 s each.

## References

- Kreissl, S. and Maute, K. (2012). Levelset based fluid topology optimization using the
  extended finite element method. *Structural and Multidisciplinary Optimization* 46(3),
  311–326. [doi:10.1007/s00158-012-0782-8](https://doi.org/10.1007/s00158-012-0782-8).
  The filter is their Eq. (12), applied to nodal level-set values; they attribute the idea to
  Sigmund and Petersson (1998) and Daoud et al. (2005).
- Lazarov, B. S. and Sigmund, O. (2011). Filters in topology optimization based on Helmholtz-type differential equations.
  *International Journal for Numerical Methods in Engineering* 86(6), 765–781.
  [doi:10.1002/nme.3072](https://doi.org/10.1002/nme.3072).
- Barrera, J. L., Geiss, M. J. and Maute, K. (2022). Minimum feature size control in level set
  topology optimization via density fields. *Structural and Multidisciplinary Optimization*
  65(3), 94. [doi:10.1007/s00158-021-03096-7](https://doi.org/10.1007/s00158-021-03096-7).
  The filter is their Eq. (1); they use radius 1.5 h in 2D and 1.8 h in 3D.
