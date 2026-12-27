# Radius of a cylindrical hole

A plate in tension with one round hole. The hole is a `CYLINDER` field and its radius is the only
design variable. The deck first compares the gradients with finite differences, then MMA finds the
radius that gives the smallest strain energy at a given volume of material. The volume limit
alone fixes the answer, so the result can be checked by hand.

```{exa-summary} projects/EXA/optimization/CAD_Cylinder_Hole_Radius
```

## Problem

| | |
|---|---|
| Domain | 2.0 × 1.0 × 0.2 plate, 20 × 10 × 2 elements |
| Hole | `CYLINDER` along z through (1.03, 0.52), `radius` (0.1, 0.2, 0.4) as (lower bound, initial value, upper bound) |
| Material | linear elastic, E = 6.9 × 10¹⁰, ν = 0.33, phase 1 |
| Support | zero displacement on side set 4 (x = 0), unsymmetric Nitsche |
| Load | traction (10⁶, 0, 0) on side set 2 (x = 2) |
| Objective | strain energy, divided by its first value |
| Constraint | volume ≤ 0.4 − π · 0.3² · 0.2, the volume left by a hole of radius 0.3 |

A larger hole always raises the strain energy, so the optimum is the smallest hole that meets the
volume limit. The center is off the mesh nodes, and the cylinder is longer than the plate is thick,
so its flat ends do not cut the plate.

## A dimension with a name

```cpp
aParameterLists.set( "radius", Design_Variable( 0.1, 0.2, 0.4, "hole_radius" ) );
```

The three numbers are the lower bound, the initial value and the upper bound. The name is optional:

- The design files `ADV_Alg_<algorithm>_Iter_<iteration>.hdf5` hold the names in `ADVNames`, separated by commas and in the
  order of the values in `ADVs`. `run.json` has the names and the last values.
- Every parameter with the same name follows the same design variable. The three numbers must then be the same too.
- `restart_file` only accepts a design file with the same names in the same order.

## What the test checks

- At a radius of 0.25, the analytic gradients of the objective and the constraint equal the central
  finite differences to a relative tolerance of 10⁻⁶.
- The last design file has the name `hole_radius`.
- MMA ends at a radius of 0.301037, to a relative tolerance of 10⁻⁴. This is 0.35% above 0.3,
  because the hole in the mesh has flat sides. On a mesh with half the element size, the result is 0.30024.

## Run it

```bash
ctest -R CAD_Cylinder_Hole_Radius --output-on-failure    # in a build with MORIS_USE_EXAMPLES=ON
```

## See also

{doc}`User guide: modules <../../../user-guide/modules>` lists the other shapes.
