# Module reference

A curated index of the types and keys each module exposes. Authoritative defaults live in
`projects/PRM/src/fn_PRM_<MODULE>_Parameters.hpp` and valid enum values in
`projects/PRM/ENM/src/`; trust those files when they disagree with this page.

## HMR — background mesh

The hierarchical B-spline background mesh. Key parameters: `number_of_elements_per_dimension`,
`domain_dimensions`, `domain_offset`, `pattern_initial_refinement`, `refinement_buffer`,
`staircase_buffer`, and the sub-lists `HMR::LAGRANGE_MESHES` and `HMR::BSPLINE_MESHES` (one
entry per mesh, each with its `order(s)` and `pattern`).

A deck commonly defines two B-spline meshes: one discretizing the DOFs and one discretizing the
level-set design field. Two practical rules:

- The geometry mesh should not have more nodes than the DOF mesh, or the design problem becomes
  ill-conditioned.
- A quadratic B-spline geometry mesh gives a smoother interface than a linear one.

## XTK — immersed cut

| Group | Keys (default) |
|---|---|
| Decomposition | `decompose` (true), `decomposition_type` ("conformal"), `merge_ig_cells` (false), `octree_refinement_level`, `triangulate_all` (false), `ig_element_order` (1) |
| Enrichment | `enrich` (true), `use_SPG_based_enrichment` (false), `basis_rank` ("bspline"), `enrich_mesh_indices` ("0") |
| Ghost | `ghost_stab` (false), `visualize_ghost` (false) |
| Agglomeration | `activate_basis_agglomeration`, `activate_cell_agglomeration` (false), `volume_fraction` |
| Output | `output_path`, `output_file` ("xtk_temp.exo"), `exodus_output_XTK_ig_mesh`, `write_enrichment_fields` |

XTK **produces** the mesh-set names that FEM consumes; see coupling C5 in {doc}`interlinks`.

## GEN — geometry and design

- **Geometry types:** `LEVEL_SET`, `SURFACE_MESH`, `VOXEL`.
- **Field types:** `CONSTANT`, `LINE`, `CIRCLE`, `SUPERELLIPSE`, `PLANE`, `SPHERE`,
  `SUPERELLIPSOID`, `BOX`, `CYLINDER`, `CAPSULE`, `CONE`, `TORUS`, `STRUT`, `SCALED_FIELD`, `COMBINED_FIELDS`, `NODAL_FROM_FILE`,
  `SIGNED_DISTANCE_OBJECT`, `SIGNED_DISTANCE_IMAGE`, `USER_DEFINED`.
- **CAD primitives** (`BOX` to `TORUS`) are exact signed distances with an arbitrary axis, and
  every dimension can be a design variable. The center is halfway along the height, a
  cone's axis points from base to top, and a capsule's height includes both round ends.
  `Design_Variable( lower, initial, upper, "name" )` gives a dimension a name in the results. See
  {doc}`Radius of a cylindrical hole <../examples/exa/optimization/CAD_Cylinder_Hole_Radius>`.
- **Struts:** `STRUT` is a round bar between two points, with round ends that reach past them by the radius. It is the same solid as
  a `CAPSULE`, but `start_*`, `end_*` and `radius` are its parameters. An optimization can move the two ends, and the limits of
  each end keep it inside the material that the strut joins.

  ```{figure} img/strut-shape.png
  :alt: A strut between a wall and a foot, before and after both of its ends move and its radius doubles
  :width: 60%

  The parameters of a strut: `start_*`, `end_*` and `radius`.
  ```

- **Crisp edges:** `crisp_edges` makes the mesh follow the sharp edges of a level set with exact
  fields (boxes, cylinders, cones and their combinations) or of a `SURFACE_MESH`. Limits and
  mesh sizes are in `projects/GEN/doc/Crisp_Edges_NOTES.md`.
- **Named faces:** `named_faces` gives every named group of facets in the `.obj` file of a `SURFACE_MESH` a side
  set of its own, so loads and supports go on CAD faces by name. See
  {doc}`Loads and supports on named CAD faces <../examples/exa/structure/Named_CAD_Faces>`.
- **Field arrays** tile a primitive over a box (`lower/upper_bound_*`, `number_of_fields_*`)
  — the usual way to seed holes in a level-set design.
- **Design variables (ADVs)** enter in one of two ways: a level-set field with
  `discretization_mesh_index` set (its B-spline coefficients are the ADVs, bounded by
  `discretization_lower/upper_bound`), or a GEN property that publishes a PDV type (`LS1`,
  `DENSITY`, `ELASTIC_MODULUS`, …) consumed by FEM properties.
- **`phase_table`** maps each combination of geometry signs to a bulk phase index.
- **`IQI_types`** lists the criteria evaluated for OPT, in index order.

:::{admonition} Design-free geometry in an optimization deck
:class: tip

A geometry that should not carry ADVs (a fixed frame, a static hole) still needs a stored field
in an optimization deck: set `discretization_mesh_index = -1`. The analytic path (`-2`) yields
undefined design gradients for that geometry.
:::

## FEM — physics

Sub-lists are filled bottom-up, and each layer references the earlier ones by name:
`PROPERTIES → CONSTITUTIVE_MODELS → STABILIZATION → IWG → IQI → COMPUTATION`.

**Weak-form integrands (`IWG_Type`, ~63)**, by family:

- *Diffusion:* `SPATIALDIFF_BULK`, Dirichlet/Robin/interface Nitsche variants (symmetric and
  unsymmetric), `_NEUMANN`, `_CONVECTION`, `_RADIATION`, `_GGLS_PC`, `_VW_GHOST`.
- *Linear elasticity:* `STRUC_LINEAR_BULK`, Dirichlet/interface Nitsche variants, `_NEUMANN`,
  `_VW_GHOST`, mixed pressure formulations, Lagrange-multiplier interface variants.
- *Nonlinear elasticity:* `STRUC_NON_LINEAR_BULK_{SE,PF,CAUCHYEPS}`, geometric stiffness,
  Nitsche variants per stress measure.
- *Incompressible and compressible Navier–Stokes, Spalart–Allmaras turbulence.*
- *Contact:* linear Nitsche and penalty variants; nonlinear unbiased variants, in 2D and 3D.
- *Misc:* `TIME_CONTINUITY_DOF`, `GHOST_NORMAL_FIELD`, `L2`, `HJTEST`, `USER_DEFINED`.

A load on a side set is a load per area, unless `load_area_IQI` makes it a total, such as a force in newton: see
{doc}`Total force on a face that changes size <../examples/exa/optimization/Total_Force_On_Moving_Face>`.

**Quantities of interest (`IQI_Type`, ~51):** `VOLUME`, `STRAIN_ENERGY`, `VOLUME_FRACTION`,
`DOF`, `MAX_DOF`, `PROPERTY`, `L2_ERROR_ANALYTIC`, `H1_ERROR_ANALYTIC`, `J_INTEGRAL`,
stress measures (`VON_MISES_STRESS`, `MAX_VON_MISES_STRESS`, `ZIENKIEWICZ_ZHU_VON_MISES_STRESS`,
…), traction and contact quantities, flow quantities (`LIFT_COEFF`, `DRAG_COEFF`,
`MASS_FLOW`, …), `HOMOGENIZED_CONSTITUTIVE`, `MIN_FEATURE_SIZE`, `HEAT_METHOD_PENALTY`.

**Constitutive models (~21):** `DIFF_LIN_ISO`; `STRUC_LIN_ISO`, `STRUC_LIN_MT`,
`STRUC_LIN_ISO_PRESSURE`, `STRUC_LIN_ISO_DAMAGE`; `STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF`,
`STRUC_NON_LIN_ISO_COMPRESSIBLE_NEO_HOOKEAN_{BONET,WRIGGERS}`; incompressible and compressible
fluids; turbulence variants.

**Stabilization parameters (~28):** `DIRICHLET_NITSCHE`, `ROBIN_NITSCHE`, `NITSCHE_INTERFACE`,
`GHOST_DISPL`, `GHOST_VW`, `GHOST_NORMAL_FIELD`, `{LEADER,FOLLOWER}_WEIGHT_INTERFACE`,
SUPG/GGLS/crosswind variants, flow ghost parameters, contact penalties.

## SOL — solvers

The SOL list is a chain of indexed sub-lists: time solvers reference nonlinear solvers, which
reference linear solvers, which reference linear algorithms and preconditioners.

| Layer | Types |
|---|---|
| Linear (DLA) | `AMESOS_IMPL` (direct), `MUMPS_IMPL` (direct, symmetric or single precision), `BELOS_IMPL` (Krylov), `AZTEC_IMPL`, `PETSC`, `EIGEN_SOLVER`, `SLEPC_SOLVER`, `ML` |
| Preconditioner | `NONE`, `IFPACK`, `ML`, `PETSC` |
| Nonlinear (NLA) | `NEWTON_SOLVER`, `NLBGS_SOLVER` (staged multiphysics), `ARC_LENGTH_SOLVER` |
| Time (TSA) | `MONOLITHIC`, `STAGGERED` |
| Sensitivities | `ADJOINT`, `DIRECT` |

The Amesos `Solver_Type` is `Automatic` by default. It takes the first direct solver that Trilinos was built with, from
`Amesos_Mumps`, `Amesos_Pardiso`, `Amesos_Umfpack` and `Amesos_Klu`. A solver that is named, but not in the Trilinos
installation, is an error at the first solve. `Amesos_Klu` is in every installation, but it can take several times longer on
3D models.

Newton robustness options on the nonlinear list include relaxation
(`SolverRelaxationType`), load control (`SolverLoadControlType`), and pseudo-time continuation
(`SolverPseudoTimeControlType`).

## OPT — optimization

Problem keys: `is_optimization_problem`, `workflow` ("HMR_XTK"), `problem` ("user_defined"),
`restart_file`, `finite_difference_type`, `library`.

| Algorithm | Notes |
|---|---|
| `GCMMA` | Svanberg's globally convergent MMA (external library). Keys: `max_its`, `step_size`, `penalty`, `norm_drop`, `asymp_adapt0/b/c` |
| `MMA` | Native in-tree MMA with the same parameter shape as GCMMA. Can also stop when the design has settled ([`settled_window`](workflow.md#stopping-when-the-design-has-settled)) |
| `ROL` | Trilinos ROL: trust region / Lin–Moré for bound constraints, augmented Lagrangian with constraints; `xml_file` passes a full ROL parameter list |
| `LBFGS` | Limited-memory BFGS with bounds |
| `SQP` | SNOPT (requires `MORIS_HAVE_SNOPT`) |
| `SWEEP` | **Not a design run**: evaluates criteria and gradients over ADV perturbations and compares analytic and finite-difference sensitivities |

With ROL, `max_its` bounds only the augmented-Lagrangian outer loop; cap the inner
trust-region iterations as well, or one outer iteration can consume hundreds of forward solves.

## MSI and VIS

**MSI** enables DOF types (`UX`, `UY`, `UZ`, `P`, `TEMP`, `VX`, …) and assigns each to a B-spline
mesh index: `tMsi.set( "UX", 1 )`.

**VIS** writes Exodus output: `File_Name`, `Mesh_Type` (`STANDARD`, `STANDARD_WITH_OVERLAP`,
`FULL_DISCONTINUOUS`, `FULL_DISCONTINUOUS_WITH_OVERLAP`), `Set_Names`, `Field_Names` with matching `Field_Type` (`NODAL`, `ELEMENTAL_AVG`,
`GLOBAL`, …) and `IQI_Names`, and `Save_Frequency`.
