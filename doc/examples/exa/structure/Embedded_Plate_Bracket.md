# Thin plate as a surface, held by a solid block

A steel block is fixed to a wall and carries a thin steel plate, rotated about all three axes and loaded straight down.
The plate has no thickness in the mesh. Its stretch, bending and shear stiffness are integrated over a surface that cuts
the background grid. No new element type is needed: the weak forms are written in the deck.

```{exa-summary} projects/EXA/structure/linear/Embedded_Plate_Bracket
```

## Problem

| | |
|---|---|
| Domain | 220 × 140 × 170 mm, cells of 5 × 14 × 10 mm, quadratic B-splines |
| Plate | 80 × 150 × 6 mm; yaw 0.20, pitch 0.35, roll 0.15 rad |
| Block | 60.7 × 100 × 100 mm |
| Material | linear elastic, E = 210,000 MPa, ν = 0.3 |
| Load | 1000 N straight down, spread evenly over the plate |
| Supports | block fixed at the wall, x = 0 |
| Analysis | static, one solve |

## Setup in MORIS

**Geometry and phases (GEN).** Ten `USER_DEFINED` planes bound the plate and the block. `Phase_Index` puts both in
phase 1, so they share one displacement field and the joint carries force and moment. The surface needs grid functions
on one side: a layer 0.3 cells deep below the plate provides them and has only a very soft stiffness.

**Physics (FEM).** The plate, the block and the wall support are `USER_DEFINED` IWGs, whose residual and stiffness are
functions in the deck. The load is `STRUC_LINEAR_NEUMANN` on the plate surface, and `GHOST_NORMAL_FIELD` steadies
the cut cells. The rotation of the plate is the normal derivative of the displacement, $\partial_n u$, so there are no
rotation unknowns. The plate energy per area is

$$
\tfrac{1}{2} \left( t \, \varepsilon : C : \varepsilon + \tfrac{t^3}{12} \, \kappa : C : \kappa
+ \tfrac{5}{6} \, G \, t \, r \, | \gamma |^2 \right)
$$

with the in-plane strain $\varepsilon$ of $u$, the in-plane strain $\kappa$ of $\partial_n u$, the plane stress stiffness $C$ and
the transverse shear $\gamma$. The factor $r = t^2 / ( t^2 + 0.3 h^2 )$ avoids shear locking.

**Solver (SOL).** The direct solver `Amesos_Klu`.

## Results

The table gives the average downward movement of the plate. The reference is the same part with the full 6 mm plate, meshed
outside MORIS with quadratic tetrahedra that follow the surface (`reference.py`): 0.456 and 0.460 mm with elements of 4 and 3 mm.

| Grid | Plate as a surface | Plate as a solid |
|---|---|---|
| 10 mm along x | 0.365 mm | |
| 5 mm along x (default) | 0.400 mm | 0.347 mm |
| 3.5 mm along x | 0.406 mm | |
| 10 mm cubes, 5 mm at the joint (`BRACKET_REFINE=1`) | 0.448 mm | 0.410 mm |

On the default grid both models are too stiff, by 13 % for the surface and 25 % for the solid. The error comes from the joint,
where the smooth grid functions cannot follow the sudden change from block to plate.

## What the test checks

- The workflow returns 0.
- The plate area is 12,000 mm² within 10⁻⁴.
- The average downward movement is 0.399542 mm within 10⁻⁵. This is the value on this grid, not the reference above.

## Run it

```bash
ctest -R Embedded_Plate_Bracket --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`. Three environment variables are for studies: `BRACKET_CELL` sets the cell size along x,
`BRACKET_REFINE=1` refines the joint, and `BRACKET_SOLID=1` meshes the plate as an ordinary solid.

## Limits

- Do not make the cells at the joint much smaller than the plate thickness. The plate meets the block in a line without
  thickness, so the joint then becomes too soft. This was seen in a small prototype outside MORIS.
- Refining only the joint gives a singular matrix. With `BRACKET_REFINE=1` the deck sets the Amesos parameter `AddToDiag`,
  which lets KLU factor it anyway.
