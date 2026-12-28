# Analysis case templates

Turns a `design.json` and a material into a complete Moris input. Four templates: `linear_elasticity`,
`heat_conduction`, `compliance_minimization` and `dimension_optimization`.

```
PYTHONPATH=tools python -m moris_cad.cases design.json --template linear_elasticity --out run
```

This writes `run/<name>.cpp`, the meshes it reads, and `run/case.json` (run command, side set of every region, names
of the numbers Moris logs, warnings). Compile the `.cpp` with the flags Moris was built with (`--compile "<compiler
and flags>"`), then run `moris ./<name>.so` in that folder. Before writing, every parameter name and enum value is
checked against `projects/PRM/src` of the checkout, so a template that no longer fits Moris fails here, not in a run.

## XML or C++

With `--xml` the case is `run/<name>.xml`, which Moris runs without a compiler: `moris <name>.xml`. It has the same parameters
and gives the same numbers as the C++ input. It is refused, with the names of the functions, when a case needs functions of
its own:

| Case | XML |
|---|---|
| Loads and supports on named faces of a closed mesh, or on whole sides of the grid | yes |
| `dimension_optimization` with such regions | yes, objective and constraint are formulas |
| Regions selected by position (see "Loads on faces") | no |
| `cylinder`, `cone`, `capsule` and `torus` solids without a design variable | no |
| `compliance_minimization` | no, the first pattern of holes is a function |

Moris reads this format since the `develop` branch of December 2026; older checkouts are refused too. `xml_writer.py` has the
table of element names, and a test compares it with `doc/user-guide/xml-input.md`.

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

## Smooth optimized boundaries

The optimization smooths its boundary by default, with the filter that `develop` has as `adv_filter_radius`: each design
variable is averaged with its neighbours. Only the optimized boundary is filtered. The CAD solids are separate level sets
without design variables, so their corners and bores stay as designed.

| Option | 2D | 3D |
|---|---|---|
| `filter_radius`, in cells (0 is off) | a tenth of the cells across the smaller side, from 1.5 to 4 | 2 (5 with the start `"shape"`) |
| `design_order` | 2, curved | 1, because 2 takes several times longer |
| `step_size` | 0.05 | 0.03 |
| `perimeter_penalty` | 0 | 0.05 (1 with the start `"shape"`) |
| First design | 5 x 2 round holes on 80 x 40 cells, every second column shifted | balls on a plain grid, 4 cells apart, that almost touch |

Members must be wider than the radius of the filter. The settings come from the thread "Make
optimized designs smoother", except the scaling of the 2D radius with the grid, which joins the two grids tested there.

Runs with the MMA of `develop` (2564292), 60 iterations, about 1.5 minutes each on one core, 80 x 40 cells:

| Example | Strain energy | Volume, limit is 1 | Turning of the outline, per cell of length |
|---|---|---|---|
| `short_cantilever`, `filter_radius=0` | 18.33 | 0.9997 | 21 degrees |
| `short_cantilever`, default | 17.87 | 0.9994 | 7.5 degrees |
| `plate_with_hole`, default | 22.99 | 0.8515 of 0.8516 | 5.2 degrees |

In the plate, the square corners of the box are exact and the nodes on the bore lie on its circle. These runs are not in
the automated tests.

**3D is less forgiving.** On a cantilever of 24 x 12 x 6 cells the surface tilts away from its own local average by 11
degrees without a filter and by 8 with the settings above. Shifted holes with a radius of 1.5 cells and a step of 0.02
were as stiff but left it rougher than no filter, at 16. A run from the template with the defaults reached a strain
energy of 13.46 at its best design, the same as that thread's run, against 13.39 without a filter, all at 50% volume.
After about 25 iterations it swings between 13.5 and 15.4, so take the best design that meets the volume, not the
last. The surface is still made of flat facets one cell wide; a finer grid makes them smaller.

## Starting from the part itself

A 3D part made of meshes starts as the part itself, a fifth of a cell thinner at every face. The filter takes more off corners and
thin parts, which grow back within a few designs. The start must not reach beyond a CAD face: it has no gradient there and stays.
A grid of holes needs many steps to grow together, and its traces stay in the shape as ribs and lumps. `start: "holes"` still gives
that start. The start `"shape"` has settings of its own:

| Option | Value | Why |
|---|---|---|
| `volume_step` | 0.01 | The volume limit comes down by 1% per design. At 2 to 4%, thin places broke before they could grow back |
| `filter_radius` | 5 cells | Smooth, thick members. 2 cells left dents, and 3 cells let grooves grow with lips thinner than a cell |
| `stress_weight` | 1 | Adds the 8-norm of the von Mises stress to the objective. The strain energy hardly feels a short thin neck |
| `perimeter_penalty` | 0.5 | Smaller free surface. At 0.2, a groove kept growing along a plate of 4 cells, and the run never settled. At 1, shapes were 2% to 16% softer |
| `max_iterations` | 200 | MMA stops by itself when the objective changes by less than 0.1% over ten designs |

`skin` solves a design that is thinner by that many cells at every free face than the part to be made. The volume limit counts the
part to be made: volume + skin x free surface. Whoever sets it has to grow the result by the same amount. It costs stiffness: with 0.3
cells, a bracket had about 7% more strain energy than without.

The design variables inside the pads start at their upper bound, and a small slope in the objective keeps them there. They do not
change the pads, but low values cut a notch right beside a pad. That saves a little volume and left a joint of 0.7 mm² in one run.

A region of kind `keep` says where material has to stay without a load, such as around a bolt hole. Its `value` is how far from the
selected faces.

## Loads on faces

The kind of a region says what its value is. `case.json` repeats it as `load_type`, so nobody has to guess later.

| Kind | Value | When the loaded area changes |
|---|---|---|
| `force` | the force on the whole region, in newton | the force stays, Moris spreads it over the area it measures |
| `traction`, `pressure` | force per area | the force changes with the area |

Use `force` for a load from a drawing. The area can change because the grid finds a little more or less than the CAD face
has, and in an optimization because the face itself moves. `pressure` is for a fluid or a clamp that acts per area.

Meshes keep their sharp edges (`crisp_edges`, on by default). A `face_ids` region on such a mesh gets a side set of its
own: the case builder writes the region's id as a group into a copy of the mesh, `<solid>_named_faces.obj`, and `named_faces` makes Moris build
`iside_b0_1_b1_0_<id>` from it. No position test is needed, also for curved faces such as bores. The set ends exactly
where the face does if there is a sharp edge around it, more than 40 degrees. Where a face runs into a fillet, the border
is off by a part of a cell, and `case.json` warns.

A position test is still used for the other selectors, for a face that two regions select, for a face on the side of the
grid, and in a checkout without `named_faces`. A mesh that is not closed, or a checkout without `crisp_edges`, falls back to
rounded edges and says so in the warnings.

## Optimizing dimensions

`dimension_optimization` changes the parameters marked with `"design_variable": true` between their `min` and `max`. It
looks for the least strain energy with a volume of at most `volume_limit`, by default the volume of the first design. The
result is the same CAD model with other numbers, not a free shape.

- A solid with such a dimension becomes one Moris shape: box, sphere, cylinder, cone, capsule or torus, in 2D only a
  circle. The point of a `plane` solid can be a design variable too. Other solids are written as in the other templates.
- One parameter is one variable, wherever it is used. Its name is in Moris' design files (`ADVNames`), in `run.json` and,
  with its limits, in `case.json`. `parametric` reads the design files by name.
- Loads and supports keep their place. Put them on a side of the grid or on a face that does not move; `case.json` warns
  about regions on the surface of the part.
- Refused: a dimension that is computed from a design variable, a design variable that no solid uses, ellipsoids, and boxes
  in 2D. Rules between dimensions, such as a minimum wall, are not written yet; choose the limits so that every combination
  is a valid part.

`examples/beam_with_hole.json`, a cantilever with its height, its width, and the position and radius of a cross hole: the
gradients agree with central differences to 2e-6 of the largest. After 10 steps the strain energy is half of the first at the
same volume, with the height and the hole at their upper limits.

## Limits

- **Optimizer.** On `main` the optimization template needs GCMMA, a private library, so a public build of `main` can
  only do the gradient check (`--option algorithm=sweep`). On `develop` it uses the built-in MMA. `main` also
  lacks the smoothing filter. The template looks at the checkout and picks; `case.json` warns about what is missing.
- **Painted mesh faces.** The cut follows a face with sharp edges around it (see "Loads on faces"). It only approximates
  faces that run into a fillet, and every face of a mesh that is not closed. Then compare `area_criterion` in the log with `expected_area`
  in `case.json`, or give the load as a total force.
- **A Moris crash.** The bracket crashed in `construct_subphase_neighborhood` with one grid and ran after the grid
  origin moved by 1 mm. Not investigated; move the grid if it happens.
- One material per case, no gravity or volume heat source, no rotated boxes (use a mesh). Boxes, cylinders and spheres
  were run. Cones, capsules, tori and ellipsoids are only tested in Python.
- 2D results are per unit thickness.
- A cone's `center` is taken as the middle of its height with the base towards `-axis`. The contract does not say.

## Conventions

- Material data is in SI under `materials.<name>`: `youngs_modulus`, `poisson_ratio`, `density`, `conductivity`.
  Loads are in newton and watt per square design unit, so N/mm² for a design in mm.
- Region values: `fixed` none, or a displacement with `null` for a free direction; `force` and `traction` a vector;
  `pressure` a number that pushes; `temperature`; `heat_flux`, positive into the part; `convection`
  `{"coefficient", "ambient"}`. In 2D a `force` is per unit thickness.
- A region may name its own `mesh_set_names`. They are then used as they are.
- Moris resolves relative paths with `$PWD`, so a subprocess must set it along with the working directory.

## Continue?

Yes. The elasticity and heat templates are usable now. Next: run the templates in CI once there is a Moris image.
