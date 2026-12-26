# Stress outputs against exact values

A cube of two materials gets boundary displacements that make the stress constant in each material. Every stress
output then has a value that can be worked out by hand, and the test compares each one with it.

```{exa-summary} projects/EXA/structure/linear/Stress_Measures_Patch_Test
```

## Problem

| | |
|---|---|
| Domain | 2 × 2 × 2 cube, 2 × 2 × 2 elements, linear |
| Interfaces | two parallel planes with normal (1, 0.3, 0.2), 0.1 apart; the first goes through (0.95, 1, 1) |
| Material 1 | E = 1, ν = 0.3, behind the first plane |
| Material 2 | E = 10, ν = 0.3, in the layer and beyond the second plane |
| Supports | displacement given on all six sides |
| Analysis | static |

The displacement is linear on each side of the first plane. Its gradient jumps there by just as much as the traction needs to be
continuous, so the exact stresses are constant. The header of the deck has the formula.

## Setup in MORIS

**Geometry (GEN).** Two `USER_DEFINED` level sets give phase 0 behind the first plane, 1 in the layer and 3 beyond.

**Physics (FEM).** `STRUC_LINEAR_BULK`, `STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE` on the six sides,
`STRUC_LINEAR_INTERFACE_SYMMETRIC_NITSCHE` on both planes, and `GHOST_NORMAL_FIELD`. The second plane has the same material on
both sides. Its leader and follower name the same constitutive model, as many decks do.

**Solver (SOL).** The direct solver `Amesos_Klu`.

## Cases

| `gCaseIndex` | Boundary displacement | What it is for |
|---|---|---|
| 0 | exact | every stress output against its exact value |
| 1 | exact plus a smooth disturbance | one constitutive model named on both sides of the second plane |
| 2 | same as 1 | two identical models instead of one |
| 3 | exact | `MAX_NORMAL_STRESS` only |

## What the test checks

- **Case 0:** the displacement error is below 10⁻¹². In every cell, the normal stress in x, the von Mises stress and the three
  principal stresses equal the exact values within 10⁻¹⁰ of the largest stress component. `JUMP_TRACTION` is zero on both planes
  within the same limit.
- **Cases 1 and 2:** the strain energy of each material equals one stored value within a relative 10⁻⁹. Naming one model
  twice must give the same result as two copies.
- **Case 3:** the average from `MAX_NORMAL_STRESS`, with exponent 1, equals the exact normal stress in x within a relative 10⁻¹⁰.

Each check guards against a bug that once gave a wrong number or stopped the run. The header of the deck lists them.

## Run it

```bash
ctest -R Stress_Measures_Patch_Test --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`.
