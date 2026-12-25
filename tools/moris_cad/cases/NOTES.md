# Analysis case templates

Turns a `design.json` and a material into a complete Moris input. Three templates: `linear_elasticity`,
`heat_conduction` and `compliance_minimization`.

```
PYTHONPATH=tools python -m moris_cad.cases design.json --template linear_elasticity --out run
```

This writes `run/<name>.cpp`, the meshes it reads, and `run/case.json` (run command, side set of every region, names
of the numbers Moris logs, warnings). Compile the `.cpp` with the flags Moris was built with (`--compile "<compiler
and flags>"`), then run `moris ./<name>.so` in that folder. Before writing, every parameter name and enum value is
checked against `projects/PRM/src` of the checkout, so a template that no longer fits Moris fails here, not in a run.

## Is XML alone enough? No

Checked by reading the loader and by running it, on `main` (1cc76be). `develop` has the same loader code.

- **Any XML stops in HMR** with "Number of elements must be a matrix of length 2 or 3". `load_parameters_from_xml`
  creates each module's lists, which already hold one default general list, and then *adds* the list from the XML.
  Moris reads list 0, the default. `Parameter_Receipt.xml` shows both lists. Tried with the receipt of a case that runs
  as `.so`, as Moris wrote it and with quotes and braces removed.
- With that fixed in a scratch copy, the next stops are `pattern_index does not exist` (XML entries in `LAGRANGE_MESHES`
  get the wrong parameter list) and `mode does not exist` (an XML run always switches remeshing on). With both of those
  out of the way it crashed while cutting the grid, and I stopped there.
- From reading only: the linear solver from XML is always Aztec, and it lacks the `preconditioners` parameter that the
  solver setup asks for.
- Functions are *not* the obstacle. Constant loads and materials need none, so XML could cover simple cases once the
  loader is fixed. Position-dependent loads and optimization would still need a `.so`.

So the templates write C++.

## What was run in real Moris

A scratch build of `main` without STK, PETSc, UMFPACK or a gradient optimizer (`tests/test_moris.py`, on when
`MORIS_COMPILER` and `MORIS_BIN` are set):

| Case | Moris | Reference |
|---|---|---|
| `cantilever.json`, tip deflection | 0.1893 mm | 0.1920 mm, beam theory with shear |
| `cantilever.json`, volume and loaded area | 0.0100, 0.0100 | 0.01, 0.01 |
| `heated_bar.json`, temperature at the hot end | 120.0 | 120, exact |
| Cooling fin in mm, tip temperature | 56.82 | 56.73, 1D fin formula |
| L bracket with a hole in mm, volume | 42,923 mm³ | 42,869 mm³ |
| Compliance and volume gradients | match | central differences, to 1e-4 of the largest |

**Optimization.** `short_cantilever.json` ran for 40 iterations with the MMA of `develop` (2564292), from an input generated
against that checkout. The part went from 76% to 50% of the box, which is the limit (area of the output mesh: 0.9997 of
1.0), and its strain energy rose from 18.0 to 19.9, 11% for a third less material. It took about a minute on one core. The
path is not smooth: the energy peaked at 101 around iteration 12, when bars broke, and it was still falling slowly at the
end, so this is not a converged optimum. This run is not in the automated tests.

A 3D cantilever of 24 x 12 x 6 elements also ran for 40 iterations, about 30 minutes on one core with a build beside it. It went from 98% to 50% of
the box, and its strain energy from 8.6 to 13.4, with changes under 1% over the last ten iterations.

## Limits

- **Optimizer.** On `main` the optimization template needs GCMMA, a private library, so a public build of `main` can
  only do the gradient check (`--option algorithm=sweep`). On `develop` it uses the built-in MMA. The template looks at
  the checkout and picks; `case.json` warns when it had to pick GCMMA.
- **Perimeter gradient.** In a sweep with 153 variables, Moris' perimeter gradient was wrong for 5 of them, where the
  free edge meets the protected pad. The term is 5% of the objective by default; set `perimeter_penalty=0` to drop it.
- **Painted mesh faces.** The cut surface only approximates a mesh near its edges. On a coarse grid 89% of a square end
  face was loaded, and the beam bent 11% less. Compare `area_criterion` in the log with `expected_area` in `case.json`.
- **A Moris crash.** The bracket crashed in `construct_subphase_neighborhood` with one grid and ran after the grid
  origin moved by 1 mm. Not investigated; move the grid if it happens.
- One material per case, no gravity or volume heat source, no rotated boxes (use a mesh). Boxes, cylinders and spheres
  were run. Cones, capsules, tori and ellipsoids are only tested in Python.
- 2D results are per unit thickness. `design_variable` parameters are used at their value, not optimized.
  Whoever adds that should create one Moris `Design_Variable` per dimension and pass the same object to every `$param`
  link: typing the bounds at each link makes separate variables (found by the design variable feature, PR 101). Moris'
  ADV files hold no names, so also write the names beside the input, in order of first use.
- A cone's `center` is taken as the middle of its height with the base towards `-axis`. The contract does not say.

## Conventions

- Material data is in SI under `materials.<name>`: `youngs_modulus`, `poisson_ratio`, `density`, `conductivity`.
  Loads are in newton and watt per square design unit, so N/mm² for a design in mm.
- Region values: `fixed` none, or a displacement with `null` for a free direction; `traction` a vector; `pressure` a
  number that pushes; `temperature`; `heat_flux`, positive into the part; `convection` `{"coefficient", "ambient"}`.
- A region may name its own `mesh_set_names`. They are then used as they are.
- Moris resolves relative paths with `$PWD`, so a subprocess must set it along with the working directory.

## Continue?

Yes. The elasticity and heat templates are usable now. Next: fix the XML loader (the first defect is one line), and run
the templates in CI once there is a Moris image.
