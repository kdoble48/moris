# Topological derivative: a cantilever from a solid plate

The optimizer `TD_SLERP` starts from a plate without any hole. The topological derivative tells it at every point how much
the objective changes when a small hole is put there, and holes open where the material is not needed. No starting pattern
of holes has to be chosen.

```{exa-summary} projects/EXA/optimization/LevelSet_Topological_Derivative
```

## Problem

| | |
|---|---|
| Domain | 2 × 1 plate on [0, 2] × [0, 1], 60 × 30 background cells |
| Start | solid plate |
| Material | linear elastic, plane stress, E = 1, ν = 0.3 |
| Holes | filled with a weak material, E = 0.001 |
| Supports | left edge x = 0 clamped (Nitsche) |
| Load | traction (0, −1) on the right edge, y ∈ [0.45, 0.55] |
| Objective | compliance + 0.5 × area of the material |
| Constraints | none |

The weight 0.5 replaces a limit on the area: a larger weight gives a lighter design.

## How it works

**Topological derivative.** A small hole of area $\pi\varepsilon^2$ at the point $x$, filled with the weak material, lowers the
objective by $\pi\varepsilon^2\, g(x)$ to first order. Where $g$ is positive a hole is better, where it is negative material is better. For linear elasticity $g$ depends only on the stress and the strain at
$x$ and is known in closed form (Amstutz and Andrä 2006). Inside a hole, the same formula with the materials
swapped gives the change of the objective when material is put there.

**Direction.** $g$ is computed in every background cell and smoothed on the mesh of the design:

$$
(\mathbf{M} + \gamma \mathbf{K})\,\tilde{\mathbf{g}} = \mathbf{b},
$$

where $\mathbf{M}$ and $\mathbf{K}$ are the mass and the stiffness matrix of the design mesh, $\mathbf{b}$ holds the values of the background cells and
$\sqrt{\gamma}$ is the smoothing length, here 0.02 (0.6 of a background cell).

**Update.** The coefficients $\phi$ of the level set stay on the unit sphere of the $\mathbf{M}$ norm and turn toward
$\tilde{\mathbf{g}}$:

$$
\phi_{i+1} = \frac{1}{\sin\theta}\left[\sin((1-\kappa)\theta)\,\phi_i + \sin(\kappa\theta)\,\frac{\tilde{\mathbf{g}}}{\lVert\tilde{\mathbf{g}}\rVert}\right],
$$

where $\theta$ is the angle between both. The step $\kappa$ starts at 1 and is halved until the objective does not grow. When
$\theta$ is zero, the level set and the topological derivative have the same sign everywhere, and neither a new hole nor new material can
improve the design to first order.

## Setup in MORIS

**Mesh (HMR).** Linear Lagrange and B-spline meshes on 60 × 30 background cells, without refinement.

**Geometry (GEN).** One level-set geometry on B-spline mesh 0. The start `Func_Solid` returns −1 everywhere; material is where the level
set is negative. The bounds of the coefficients are wide (±100), because the update must not run into them.

**Cutting (XTK).** `deactivate_empty_sets = false` keeps the mesh sets of the holes, which are empty at the start.

**Physics (FEM).** The same linear elasticity in both materials, `STRUC_LINEAR_INTERFACE_SYMMETRIC_NITSCHE` between them and
`GHOST_NORMAL_FIELD` in both. The quantity `TOPOLOGICAL_DERIVATIVE` is written to one field per material with
`field_elemental_normalization = "ip_cell"`, so that the two parts of a cut background cell add up.

**Smoothing (general parameters).** The list `TD_OPERATOR` names the design (`adv_field`), the two fields (`td_field_names`) and γ
(`filter_gamma`).

**Optimization (OPT).** `TD_SLERP` with `theta_tol = 1` degree and at most 20 steps. It has one objective and no constraints.

## Results

```{figure} img/LevelSet_Topological_Derivative_designs.png
:alt: Solid plate, designs after 3, 5 and 7 steps, and the objective, the compliance and the area over the steps.

Top: the solid start and three designs. The first material to go is at the free corners, at the middle of the clamped edge and in the
middle of the plate near the load, where the stress is low. Bottom: the objective and its two parts.
```

| Step | Compliance | Area | Objective | Angle θ (degrees) |
|---|---|---|---|---|
| 0 | 0.509 | 2.00 | 1.509 | 74.0 |
| 1 | 0.509 | 2.00 | 1.509 | 37.0 |
| 2 | 0.517 | 1.84 | 1.440 | 18.1 |
| 3 | 0.631 | 1.57 | 1.415 | 24.7 |
| 4 | 0.667 | 1.47 | 1.400 | 22.2 |
| 5 | 0.699 | 1.23 | 1.313 | 15.6 |
| 6 | 0.674 | 1.24 | 1.292 | 8.5 |
| 7 | 0.653 | 1.28 | 1.291 | 3.8 |

The first step only turns the level set and does not open a hole yet, so the objective stays the same. The run ends
at step 7, because no smaller step lowers the objective: κ was halved down to its limit `kappa_min`. The angle is 3.8 degrees then, so
the run does not reach `theta_tol`.

## Limits

- One objective and no constraints. For a limit on the area or on the stress, use `MMA`.
- 2D and linear elasticity.
- One processor: with several, MORIS stops with an error at the start.

## What the test checks

- The run starts with the solid plate, and the objective is lower at the end.
- The objective and the area at the end match reference values within 0.1 %.

## Run it

```bash
ctest -R LevelSet_Topological_Derivative --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`.

## References

- Amstutz, S. and Andrä, H. (2006). A new algorithm for topology optimization using a level-set method. *Journal of
  Computational Physics* 216(2), 573–588. [doi:10.1016/j.jcp.2005.12.015](https://doi.org/10.1016/j.jcp.2005.12.015).
