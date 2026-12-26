# Methods

## Geometry on a regular grid

A part is described by a function $\phi(x)$ that is negative on one side of its surface, positive on the other,
and zero on it. MORIS cuts the cells of a regular background grid along $\phi = 0$ and integrates over the pieces.
No mesh has to follow the part.

- **CAD shapes** are exact distance functions (box, cylinder, cone, torus) or an imported triangle surface.
- **Free shapes** store $\phi$ as B-spline coefficients. These coefficients are the design variables.
- **Crisp edges** add mesh points on the sharp edges of a part. Without them the cut planes chamfer every edge
  that passes through a cell.
- **Blends** round the joint of two shapes over a length `blend_radius`.

```{figure} img/mesh-pipeline.webp
:alt: Eight stages from reading a CAD part to the named sets for the solver, with the stages changed by the CAD work marked.

From a CAD part to the solver. An optimization repeats stages 4 to 8 at every step.
```

Three terms make the cut cells usable. *Enrichment* gives separate pieces of material in one cell their own
unknowns. The *ghost penalty* ties cells with only a sliver of material to their neighbors. *Nitsche's method*
applies supports weakly on surfaces that cross the grid.

## Optimization

The bolted joint minimizes strain energy, plus a small penalty on surface area, for a limited volume:

$$
\begin{aligned}
\min_s \quad & \frac{U(s)}{U_0} + 0.05\,\frac{P(s)}{P_0} \\
\text{with} \quad & V(s) \le V_{\max}
\end{aligned}
$$

$s$ are the design variables, $U$ is the strain energy, $P$ the area of the free surface and $V$ the volume.
$U_0$ and $P_0$ are reference values from the first design. This package reports **compliance** instead of energy,

$$
C = F\,\delta = 2\,U_{\text{whole part}},
$$

load times deflection of the pin. At 10 kN, 1 J means that the pin moves 0.1 mm. Lower is stiffer.

| Setting | Value | Why |
|---|---|---|
| Optimizer | MMA, 60 steps | Compliance is nearly flat after step 45 |
| Step size | 0.03 of the variable range | Larger steps cut the load off in some light designs |
| Volume limit | tightened by at most 8 % per step | Otherwise the first steps remove the material at the pin |
| Filter radius | 2 cells (1.5 for D and F) | Smooths the free shape; the CAD shapes are not filtered |
| Constraint penalty | 100 | Keeps the volume limit |

Gradients are computed by the adjoint method.

## Contact

Where two bodies touch, the contact pressure $p$ is found from the stress in the body and the gap $g$ together:

$$
p = \max\bigl(0,\; -(\sigma_n(u) + \gamma\,g)\bigr)
$$

$\sigma_n$ is the normal stress at the surface, negative in compression. $g$ is the gap, negative if the bodies overlap.
$\gamma$ grows with stiffness over cell size. When the gap closes exactly, $p$ is the true normal stress. This is why a moderate
$\gamma$ is enough, unlike in a plain penalty method. The term is integrated on both surfaces with half the weight each, so both bodies
are treated alike. There is no friction.

- **Static gear set:** the neutral Nitsche form for small rotations, with $\gamma$ factor 20.
- **Turning gears** (needs PR 127): the form of Mlika and co-workers for large sliding, with factor 5. Each gear gets its known
  rotation as a prescribed motion, and MORIS solves only for the deformation on top of it.
- **Small cells at contacts** (needs PR 128): a coarse solve writes the points where contact is closed. The next deck
  refines around those points.

The gear model is 2D plane strain, so every force is per mm of gear width.

## Solving

Newton's method, with the direct solver MUMPS for each linear system. A direct solver is robust for cut cells, but
in 3D its memory limits the grid size long before time does. {doc}`run-times` has the numbers.
