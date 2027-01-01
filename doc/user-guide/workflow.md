# From a new deck to a trustworthy run

An optimization run that fails late is expensive, and many failures are detectable within the
first few iterations. Work through these stages in order.

## 1. Start from an example

Find an example in `projects/EXA/` with the features you need — the same physics, the same kind
of geometry, the same optimizer — and adapt it. The test suite runs most of the
example decks, so they are known to load and run; the {doc}`catalog <../examples/catalog>` lists the tests of each.

## 2. Forward analysis

Check the geometry first. This builds the mesh of the first design and stops, so it takes seconds:

```bash
moris --check-geometry MyDeck.so
```

It lists the volume of each phase and the area of each surface, and warns about terms that act on nothing: a condition on a
set that does not exist does nothing in a run.

It also warns about walls that are too thin for the cells. A wall needs 2 cells across its thickness, or 4 with linear B-splines: below
2 cells a level set loses parts of the wall, and with linear elements a wall with fewer than 4 cells is much too stiff in bending. An
optimization can make walls thinner than in the first design. A wall across a symmetry plane is measured
with half of its thickness. Set `minimum_wall_cells` in the general GEN parameters to get the thin
walls of every design in the log.

Then run the deck as an analysis (`is_optimization_problem = false`) and inspect the output in
ParaView:

- Do the cuts and the phase assignment look right? Write `xtk_temp.exo`
  (`exodus_output_XTK_ig_mesh`) and color by phase.
- Are the boundary conditions on the intended sets?
- Is the solution qualitatively right — load path, deflection direction, magnitudes?

## 3. A few optimization iterations

Run two or three iterations (`max_its`). This catches crashes in the sensitivity analysis before
any time is spent on a sweep. Read the first iteration's criteria printout: are the objective
terms of the expected magnitude relative to their normalizers, and is the initial design near the
constraint?

## 4. Sensitivity sweep

Verify the analytic gradients against finite differences with the `SWEEP` algorithm:

```cpp
tOpt( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::SWEEP );
tOpt.set( "hdf5_path", "sweep.hdf5" );
tOpt.set( "num_evaluations_per_adv", "1" );
tOpt.set( "finite_difference_type", "all" );
tOpt.set( "finite_difference_epsilons", "1e-6" );
tOpt.set( "finite_difference_adv_indices", "0,5,17" );   // optional subset of ADVs
```

The sweep writes the analytic and finite-difference objective and constraint gradients for each
ADV to the HDF5 file; compare them per ADV. Pick ADVs near the interface: ADVs far from it have
zero sensitivity and agree trivially. Any HDF5 reader works for the comparison (`h5py`,
HDFView).

## 5. Production run

Launch the full run and watch the first iterations:

- criteria-gradient norms finite (a `nan` never recovers);
- objective changing between iterations (a frozen objective means the design is not moving);
- no sustained explosion of the objective.

If a run must stop, restart it from the last good `ADV_Alg_0_Iter_N.hdf5` via `restart_file`
instead of starting over.

## Making each design step faster

In a design step with a direct solver, setting up the equations and computing the gradients usually
take longer than solving. The settings below remove work that a linear elastic problem does not
need. All of them are off by default.

| Setting | Where | What it does | When it applies |
|---|---|---|---|
| `is_analytical_sensitivity = true` | `FEM::COMPUTATION` | computes shape derivatives in closed form instead of by finite differences | terms without a closed form keep finite differences |
| `use_moment_fitting = true` | `FEM::COMPUTATION` | replaces the many integration points of a cut cell by a few with fitted weights | bulk terms in cut cells; most useful in 3D |
| `merge_ig_cells = true` | `XTK` | merges the tetrahedra in cut cells where the surface does not need them, which leaves about 25 to 55% fewer integration cells | 3D; the surface and the volumes stay the same |
| `NLA_reuse_jacobian_for_adjoint = true` | `SOL::NONLINEAR_ALGORITHMS` | uses the transposed matrix of the forward solve for the adjoint solve | Newton solver, all degrees of freedom in one system; with `NLA_max_iter = 1` the problem has to be linear |
| `MUMPS_IMPL` | `SOL::LINEAR_ALGORITHMS` | direct solver that keeps its factorization for the adjoint solve | together with the setting above |
| `Symmetry = "positive_definite"` | `MUMPS_IMPL` | factorizes one triangle only, about half the time and memory | symmetric matrix, for example with the symmetric Nitsche method for supports; MORIS checks it |
| `Precision = "single"` | `MUMPS_IMPL` | factorizes in single precision, then corrects the solution to `Refinement_Tolerance` in double precision | large grids |

The number of integration cells sets the cost of cutting the mesh, of the gradients and of the output.
MORIS first splits a cut cell with a fixed pattern of 24 tetrahedra. With `merge_ig_cells`, it then removes
every vertex that is not needed to describe the surface or to match the neighboring cells. The remaining
tetrahedra can be thin and long, which does not matter because they only carry integration points.

![One cut grid cell before and after merging the integration cells](merged-integration-cells.png)

- Wherever two materials, or material and void, meet, every vertex and triangle stays exactly as it was cut. So
  loads, supports, contact and shape derivatives on the surface do not change. The outer sides of the grid stay too.
- A surface of a geometry with the same material on both sides is not kept, because nothing is computed on it. Parts
  that are combined from many geometries therefore save the most. If a material property is a formula that jumps at such
  a surface, integration cells can reach across the jump. Give the two sides different phases instead.
- Inside the material, the same volume has fewer integration points. Terms that the integration rule does not
  integrate exactly, such as a mass term, change slightly.
- The output has fewer points inside cut cells, so plots of the stress look coarser there.

```cpp
aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::MUMPS_IMPL );
aParameterLists.set( "Symmetry", "positive_definite" );
```

After switching a setting on, repeat the sensitivity sweep of step 4 once.

## Tuning GCMMA

| Parameter | Effect |
|---|---|
| `step_size` | the move limit: how far one iteration may move the design |
| `penalty` | how strongly constraint violation is penalized |
| `norm_drop` | the relative-change convergence criterion |
| `max_its` | iteration budget |

A run that oscillates usually needs a smaller `step_size`. A run that stays infeasible needs a
larger `penalty`, or a design start closer to the constraint.

## Coming down to a limit slowly

A design that starts as a full block has to lose much of its material. If the optimizer takes it off in a few large steps, thin places
pinch off before they can grow. The parameter `constraint_step` of the optimization problem sets how fast an amount has to come down:

```cpp
aParameterLists.set( "constraints", "IQIVolume / 0.5 <= 1" );
aParameterLists.set( "constraint_step", 0.01 );    // 1% less volume from design to design
```

While the amount is far above its limit, each design is held against a limit that is this share below its own amount. From there on the
full limit applies, and the log shows both. All inequality constraints need the form *amount / limit ≤ 1* for this. The default is 0, which
asks for the full limit at once. Only `MMA` with `max_inner_its = 0` can use the parameter, because the other algorithms try several
designs in each step. That includes the sweep, so set it to 0 to check the gradients.

## Stopping when the design has settled

`MMA` can end a run before `max_its` once the design has stopped changing. Switch it on with
`settled_window`; it is off (0) by default.

| Parameter | Default | Effect |
|---|---|---|
| `settled_window` | 0 (off) | number of accepted steps the design has to stay settled |
| `settled_objective_change` | 0.002 | allowed spread of the objective (max − min) over the window, relative to its latest value |
| `settled_design_change` | 0.002 | allowed change of the design variables per step: the mean over all variables, as a fraction of their range |
| `settled_feasibility` | 0.001 | largest constraint value of the latest design |

All three limits have to hold. A step that MMA accepted at the `max_inner_its` cap starts the
count again, because such a step is small for another reason than convergence. The count is not kept
across a restart.

Every iteration logs the measured values on a line that starts with `MMA settled check`. To tune
the limits, set a window, run until the objective looks flat, and read them from the log.
A level-set design rarely comes to a full stop: a few variables at the boundary keep moving by the
whole `step_size`, and the objective wobbles by about 0.1%. Limits much tighter than that never
trigger. A window of 10 to 20 steps guards against stopping on a plateau before a hole merges.

## Level-set initialization

Holes in a pure level-set design can merge and split, but they cannot nucleate. The initial hole
pattern therefore limits the reachable topologies:

- Seed densely (a field array of small holes) rather than sparsely.
- Start near the constraint: an infeasible start forces a feasibility march that tends to merge
  holes early.
- Keep perimeter regularization small (≲ 1% of the objective) while the topology forms.
- If two different starts converge to the same design, that design is the optimum of the
  formulation; change the formulation, not the seed.
