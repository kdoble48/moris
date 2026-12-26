# Constant stress across cut cells of different sizes

Two bodies of the same material are tied along an interface that passes through cells of three sizes. The outer
sides get a displacement that is linear in x, so the stress is constant and the exact answer is known. The example
tests the XTK parameter `multilevel_cut_cells`, which allows cut cells on different refinement levels.

```{exa-summary} projects/EXA/structure/linear/Multilevel_Cut_Patch_Test
```

## Problem

| | |
|---|---|
| Domain | 1.0 × 1.0 square around the origin, 8 × 8 elements, refined once for x > 0 and twice for x > 0, y > 0 |
| Interface | case 0: straight line; cases 1 and 2: circle with radius 0.29 |
| Basis | linear in cases 0 and 1, quadratic in case 2 |
| Material | linear elastic, plane strain, E = 1000.0, ν = 0.3 in both bodies |
| Supports | u = A x on all four sides |
| Analysis | static, one solve |

## Setup in MORIS

**Refinement (HMR, GEN).** The user-defined refinement function `Refine` gives the levels. It is assigned to the
geometry with `refinement_function_index`.

**Cutting (XTK).** By default, all cut cells must be on one level, and MORIS refines them until they are.
With `multilevel_cut_cells = true` they stay as they are. Where a small cell meets a larger one, both are cut with the
same points on the shared side: the larger cell is divided into triangles from its corners and from the vertices of the
smaller cells on its sides. The pieces of the bodies and the ghost facets are connected across the change of the size.
The option is available in 2D, on one processor and without `crisp_edges`.

**Physics (FEM).** `STRUC_LINEAR_BULK`, `STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE` on the four sides,
`STRUC_LINEAR_INTERFACE_SYMMETRIC_NITSCHE` between the bodies, and `GHOST_NORMAL_FIELD`.

## What the test checks

- The displacement at every node equals A x within 10⁻¹³.
- The areas of the cut pieces add up to 1.
- The strain energy equals the energy of the exact stress within a factor of 10⁻¹⁰.

A gap or a missing connection where the cell size changes would disturb the constant stress.

## Run it

```bash
ctest -R Multilevel_Cut_Patch_Test --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`.
