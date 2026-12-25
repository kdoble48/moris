# Crisp pocket and free boundary

A plate in tension with a pocket and a free upper boundary. The pocket is a `CYLINDER` field with
`crisp_edges`, so the mesh follows its rim. The free boundary is a B-spline level set. The pocket cuts
through the free boundary, and the example compares the gradients of both with finite differences.

```{exa-summary} projects/EXA/optimization/Crisp_Pocket_Free_Boundary
```

## Problem

| | |
|---|---|
| Domain | 2.0 × 1.0 × 0.2 plate, 20 × 10 × 4 elements |
| Pocket | `CYLINDER` at (1.03, 0.62, 0.211) with a tilted axis, radius 0.2 and height 0.2, 8 design variables |
| Free boundary | circle of radius 0.85 around (1.0, 1.63), on linear B-splines |
| Material | linear elastic, E = 6.9 × 10¹⁰, ν = 0.33, phase 3 |
| Support | zero displacement on side set 4 (x = 0), unsymmetric Nitsche |
| Load | traction (10⁶, 0, 0) on side set 2 (x = 2) |
| Objective | strain energy, divided by its first value |
| Constraint | volume ≤ 0.3 |

The two shapes are separate geometries. The pocket keeps its exact edges, and the free boundary can take any shape.

## What the test checks

The analytic gradients of the objective and the constraint equal the central finite differences to a relative tolerance
of 10⁻⁵, for the 8 variables of the pocket and 4 of the free boundary.

## Run it

```bash
ctest -R Crisp_Pocket_Free_Boundary --output-on-failure    # in a build with MORIS_USE_EXAMPLES=ON
```

## See also

`projects/GEN/doc/Crisp_Edges_NOTES.md` explains `crisp_edges` and its limits.
