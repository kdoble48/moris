# Contact between bodies that turn by large angles

Two elastic bodies with curved surfaces are pressed together and then turned as a pair by 60° and 135°.
Turning a loaded pair does not change its deformation, so the exact answer at each angle follows from the
answer at 0°. The example shows how to use `reference_motion_function` for parts with large known motions,
such as gears.

```{exa-summary} projects/EXA/structure/contact/Struc_Contact_Large_Rotation
```

## Problem

| | |
|---|---|
| Domain | 1.0 × 1.0 square around the origin, 11 × 11 elements, linear interpolation |
| Top body (phase 1) | above y = 0.005 + 0.5 x² |
| Bottom body (phase 2) | below y = −0.005 − 0.5 x² |
| Material | Saint Venant-Kirchhoff, plane strain, E = 1000.0, ν = 0.3 |
| Supports | top and bottom faces, each pushed 0.015 towards the other body and turned with the pair |
| Analysis | quasi-static, large displacement, three time steps at 0°, 60° and 135° |

## Setup in MORIS

**Reference motion (FEM).** `reference_motion_function` in the computation parameter list names a function that
gives a known displacement for each phase and time step:

```cpp
void Func_Reference_Motion(
        Matrix< DDRMat >       &aDisplacement,    // one row per node
        const Matrix< DDRMat > &aCoordinates,     // undeformed, one row per node
        const std::string      &aPhaseName,
        real                    aTime );          // end of the time step
```

The displacement is then u = u_reference + v. The solver only solves for v, while the materials, supports, contact
and output use the total displacement u. A step can thus be much larger than an element, because the solver starts
from bodies that are already in their new position. The function needs phase names, so it only applies to phase-based
FEM parameter lists. The mesh stays in the undeformed position.

**Contact (FEM).** `STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL` with γ = 20 on both surfaces, finite-difference
Jacobian. Each side also loads the other body with the reaction force.

**Contact report (FEM).** `contact_report_file` in the computation parameter list names a csv file that lists the
integration points at which the contact is closed, each time the solution is written to a mesh file: time, phase, point
on the undeformed and on the deformed surface, outward normal of the deformed surface, contact pressure, gap and
integration weight. The contact is integrated on both bodies with half of the pressure on each, so the force on a body is
half the sum over its own points plus half the reaction from the points of the other body. The undeformed points show
where to refine the mesh of a following analysis.
The contact force is half the sum of pressure times weight over both bodies. The sum over one body alone can be far off
on a coarse mesh.

**Solver (SOL).** Newton with `EveryNthIteration` remapping, so rays are traced again in each iteration, and
`NLA_relaxation_strategy = ConstantDamped`. This strategy uses the constant `NLA_relaxation_parameter` and multiplies it
by `NLA_relaxation_damping` each time the residual more than doubles after the third iteration. It returns to the full
value while the residual goes down.

## What the test checks

With R the rotation of a time step and u₀ the displacement at 0°, every node must satisfy u = R (X + u₀) − X.
The largest difference must stay below 10⁻⁶ of the largest deformation. The test also checks that the bodies do touch.
In the contact report, the number of closed points and the contact force must be the same at every angle, and the forces
on the two bodies must agree within 1%.

## Run it

```bash
ctest -R Struc_Contact_Large_Rotation --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`.
