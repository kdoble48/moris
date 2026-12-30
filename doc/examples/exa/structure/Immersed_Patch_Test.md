# Constant stress across a very thin layer

A cube is cut by two parallel planes that are only 10⁻⁶ apart. The three pieces have the same material and are tied
together, and the outer faces get a displacement that is linear in x, so the stress is the same everywhere and the
exact answer is known. The example tests that very small and very flat pieces of cut cells are solved and written out
correctly.

```{exa-summary} projects/EXA/structure/linear/Immersed_Patch_Test
```

## Problem

| | |
|---|---|
| Domain | 2.0 × 2.0 × 2.0 cube, 2 × 2 × 2 elements, no refinement |
| Interfaces | two planes with the normal (1.0, 0.3, 0.2), 10⁻⁶ apart, through the center region of the cube |
| Basis | linear |
| Material | linear elastic, E = 1.0, ν = 0.3 in all pieces |
| Supports | u = A x + b on all six faces |
| Analysis | static, one solve |

The exact displacement is

$$
\mathbf{u} = \mathbf{A}\,\mathbf{x} + \mathbf{b}, \qquad
\mathbf{A} = \begin{pmatrix} 10 & 2 & 0 \\ 1 & -5 & 3 \\ 0 & 2 & 4 \end{pmatrix} \cdot 10^{-4} .
$$

## Setup in MORIS

**Geometry (GEN).** Two level-set fields from the function `Geometry_A` and the same field moved by `tDelta`. They
divide the cube into a left part, the thin layer and a right part.

**Cutting (XTK).** `decomposition_type = "conformal"` with ghost stabilization. The option
`deactivate_empty_sets = false` keeps the mesh sets of the fourth, empty combination of the two fields, so that the same
input also works when the planes are moved.

**Physics (FEM).** `STRUC_LINEAR_BULK` in every part, `STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE` on the outer faces,
`STRUC_LINEAR_INTERFACE_SYMMETRIC_NITSCHE` between the parts, and `GHOST_NORMAL_FIELD`.

## What the test checks

- The displacement error, integrated over the cube (L2 norm), is below 10⁻¹².
- The stress σₓₓ equals the exact value in every cell of the output, within 10⁻⁶ of its size.

No piece of a cut cell is left out of the solution, however small it is. The output has very flat cells in the thin
layer, and a wrong or missing value in any of them fails the test.

## Run it

```bash
ctest -R Immersed_Patch_Test --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`.
