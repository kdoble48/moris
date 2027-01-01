# Hertzian contact benchmark (nonconformal, small strain)

A 2D frictionless Hertzian-contact setup: an elastic indenter with a parabolic lower boundary
(local radius R = 0.5) is pressed under displacement control into a flat elastic body. Both
bodies and the void gap between them are immersed in one background mesh, and contact is imposed
on the nonconformal interface with the neutral unbiased Nitsche contact IWG. The deck sweeps
three penetration depths against three uniform mesh sizes and writes the full 2D stress tensor of
each body on a discontinuous output mesh. The test compares the contact pressure with the Hertz solution.

```{exa-summary} projects/EXA/structure/contact/Struc_Hertz_Contact
```

```{figure} ../../../../projects/EXA/structure/contact/Struc_Hertz_Contact/doc/hertz_syy_field.png
:alt: Vertical stress in the indenter and the flat body at the contact zone
:width: 85%

Vertical stress $\sigma_{yy}$ in both bodies on the 160 × 160 mesh at δ = 0.005 (case 5), rendered
from the VIS output with the displacement scaled 5×. The compressive bulb under the indenter is
the Hertz pressure; the initial gap is not scaled with the displacement, so the outlines appear to
overlap slightly.
```

## Problem

| | |
|---|---|
| Domain | 1.0 × 1.0 square, N × N elements, linear interpolation |
| Indenter (phase 1) | above the parabola y = 0.5035 + (x − 0.5)², R = 1/(2 · 1.0) = 0.5 |
| Flat body (phase 2) | below the line y = 0.5025 |
| Gap (phase 0) | void band between the two; initial gap 0.001 at x = 0.5 |
| Material | both bodies linear elastic, E = 1000.0, ν = 0.0 |
| Supports | bottom face fixed; top face displaced by (0, −(0.001 + δ)), scaled by the Newton load factor |
| Penetration δ | 0.0025, 0.005 or 0.01 |
| Mesh N | 40, 80 or 160 |
| Analysis | quasi-static, small strain, load-controlled Newton over one time step (time frame 10.0) |

To compare with the Hertz solution, recover the interface normal traction
σ_nn = n_x² σ_xx + 2 n_x n_y σ_xy + n_y² σ_yy with the analytic parabola normal
n = (2(x − 0.5), −1)/√(1 + 4(x − 0.5)²), and compare it to the Hertz distribution
p(x) = p₀ √(1 − (x/a)²). The geometric relation a ≈ √(2Rδ) estimates
a/R ≈ 0.10, 0.14 and 0.20 for the three penetrations. On the flat body the normal is vertical, so there σ_nn = σ_yy. The test and the
[verification section](#verification-against-the-hertz-closed-form) below use this side.

## Setup in MORIS

The deck is adapted from {doc}`Parabolic_Indenter <Parabolic_Indenter>` (geometry) and
{doc}`Struc_Contact_Patch_Test <Struc_Contact_Patch_Test>` (phase-based contact wiring, one
workflow per test case, bulk-only discontinuous output). Mesh, phases, supports, ghost
stabilization and nonconformal settings match those decks.

**Mesh (HMR).** N × N elements on [0, 1]² with N = 40, 80, 160 selected by `gCaseIndex % 3`; one
Lagrange and one B-spline mesh of order `gInterpolationOrder`; no refinement.

**Geometry and phases (GEN).** A `USER_DEFINED` level set `Parabola` with (x₀, y₀, c) =
(0.5, 0.5035, 1.0) and a `LINE` through (0.5, 0.5025) with normal (0, 1); `Phase_Index_Split`
gives phases 1 (indenter), 0 (gap) and 2 (flat body).

**Cut and enrichment (XTK).** Conformal decomposition, enrichment of mesh 0, ghost stabilization
on.

**Physics (FEM).** Phases `PhaseVoid`, `PhaseTop`, `PhaseBottom`, `PhaseAll`. Per body:
`STRUC_LIN_ISO`, `STRUC_LINEAR_BULK`, a symmetric Nitsche support (`DIRICHLET_NITSCHE`, 100.0) on
side ordinal 3 (top) or 1 (bottom), and `GHOST_NORMAL_FIELD` with `GHOST_DISPL` 0.0005. Contact uses
two `STRUC_LINEAR_CONTACT_NORMAL_NEUTRAL_NITSCHE_UNBIASED` IWGs of element type
`NONCONFORMAL_SIDESET`, one per leader body, with a `DIRICHLET_NITSCHE` parameter
`"100.0;1.0"` (γ = `tContactGamma` = 100) in the `NitscheInterface` slot and a finite-difference
Jacobian (3-point central, absolute perturbation 10⁻⁸). Nonconformal settings: `BAR_6`, maximum
ray lengths −0.005 and 0.01. IQIs: `DOF` (UX, UY); per body `NORMAL_STRESS` with
`vectorial_field_index` 0 (σ_xx) and 1 (σ_yy) and `SHEAR_STRESS` with index 2 (σ_xy);
`CONTACT_PRESSURE_REFERENCE` per body (defined, not written); and `GAP` with
`IQI_bulk_type = NONCONFORMAL_SIDESET`, leader `PhaseBottom`, follower `PhaseTop`.

**Solver (SOL).** `Amesos_Umfpack`, no preconditioner. Newton with combined residual/Jacobian
assembly, at most 200 iterations, `NLA_rel_res_norm_drop = 1e-8`, relaxation 1.0, linear load
control (factor 0.1, 10 steps, `NLA_load_control_relres = 1e-2`), remapping with
`MixedNthLoadStepAndResidualChange` (every load step, every 10 iterations, tolerance −10⁻²).
`TSA_Output_Indices = "0,1"` triggers both output meshes.

**Output (VIS).** Two output meshes with distinct `Output_Index`
([coupling C8](../../../user-guide/interlinks.md#c8-output-vis-fem-and-xtk)):

| Index | File | Mesh type | Sets | Fields |
|---|---|---|---|---|
| 0 | `Struc_Hertz_Contact_Case_<i>` | `FULL_DISCONTINUOUS` | bulk sets of both bodies | nodal `UX, UY`; `STRESSBulk<Side><Comp>` (`ELEMENTAL_AVG`) and `STRESSNodal<Side><Comp>` (`NODAL`) for Comp = XX, YY, XY |
| 1 | `Struc_Hertz_Contact_Case_<i>_gap` | `STANDARD` | bulk sets and the two nonconformal contact sets | `GAP` (`FACETED_AVG`) |

A `FULL_DISCONTINUOUS` mesh does not support nonconformal side sets, so the gap is written on a separate mesh.

## Cases

`gCaseIndex = load · 3 + mesh`:

| δ \ N | 40 | 80 | 160 |
|---|---|---|---|
| 0.0025 | 0 | 1 | 2 |
| 0.005 | 3 | 4 | 5 |
| 0.01 | 6 | 7 | 8 |

Each case is its own Catch2 test case with tag `[EXA_Struc_Hertz_Contact_<i>]` and its own ctest,
because ArborX supports one workflow per process.

## What the test checks

- **Force:** the pressure on the flat body, added up along the contact, must be the force that passes through the middle of
  each body, y = 0.75 and y = 0.25, to 10⁻³.
- **Pressure:** the relative $L_2$ error against the Hertz pressure for the same force, as defined below, must be smaller than a quarter
  of a cell divided by the contact half-width $a_H$, because the mesh places the edge of the contact to about a quarter of a cell.

Hertz gives the pressure for a force, not the force for a displacement, which also depends on the size of the two bodies. So the test
cannot tell whether the force belongs to the penetration δ.

The test needs a build with ArborX (`MORIS_HAVE_ARBORX`) and runs on one processor, with one case per process.

## Verification against the Hertz closed form

Where the {doc}`contact patch test <Struc_Contact_Patch_Test>` shows that the immersed Nitsche
contact operator transmits a *constant* stress across a nonconformal interface, this benchmark
asks whether the same operator reproduces a *non-constant, analytically known* field: the
semi-elliptic Hertz pressure, its peak $p_0$ and its contact half-width $a$, with the error
decreasing under mesh refinement. The results below come from the Exodus output of this deck.

**Closed form.** With $E = 1000$ and $\nu = 0$ for both bodies, $E^* = E/2 = 500$ and the
plane-stress/plane-strain distinction does not arise. The line load $P$ is *measured* from the
recovered profile, $P = \int p \, \mathrm{d}x$, and Hertz line contact (Johnson, *Contact
Mechanics*, §4.2) then gives

$$
a_H = 2\sqrt{\frac{PR}{\pi E^*}}, \qquad
p_{0,H} = \sqrt{\frac{P E^*}{\pi R}}, \qquad
p_H(x) = p_{0,H}\sqrt{1 - \left(\frac{x - x_c}{a_H}\right)^2}.
$$

The pressure is read as $p = -\sigma_{yy}$ on the flat bottom body, whose contact normal is
vertical, so $\sigma_{nn} = \sigma_{yy}$ with no projection. In all cases, $a/R$ is at most 0.115, small enough for the Hertz solution.

**Pressure on three meshes** (δ = 0.005). The relative $L_2$ error inside the Hertz contact width is 5 %, 6 % and 3 %. Beside the
contact, where the pressure should be zero, the surface is pulled with 16 %, 4 % and 2 % of the peak pressure.

These errors are not a general accuracy. The contact is centered on a grid line, the best position for linear elements, and the error
is larger where its center lies inside a cell. The 40 × 40 mesh also has only a few nodes in the contact.

```{figure} ../../../../projects/EXA/structure/contact/Struc_Hertz_Contact/doc/hertz_profile.png
:alt: Contact pressure on meshes of 40, 80 and 160 cells per side against the Hertz half-ellipse for the same force.
:width: 80%

Contact pressure on the flat body, against the Hertz solution for the same line load.
```

**All cases.** $a_\mathrm{fit}$ and $p_{0,\mathrm{fit}}$ belong to the half-ellipse that is closest to the computed pressure.

| case | mesh | δ | $a_\mathrm{fit}/a_H$ | $p_{0,\mathrm{fit}}/p_{0,H}$ | $a_\mathrm{fit}/R$ | rel. $L_2$ error |
|---|---|---|--:|--:|--:|--:|
| 0 | 40 × 40 | 0.0025 | 0.892 | 1.031 | 0.047 | 0.203 |
| 1 | 80 × 80 | 0.0025 | 0.975 | 0.993 | 0.051 | 0.094 |
| 2 | 160 × 160 | 0.0025 | 0.986 | 0.997 | 0.051 | 0.042 |
| 3 | 40 × 40 | 0.005 | 0.990 | 0.973 | 0.079 | 0.047 |
| 4 | 80 × 80 | 0.005 | 0.982 | 1.000 | 0.076 | 0.061 |
| 5 | 160 × 160 | 0.005 | 0.988 | 1.002 | 0.076 | 0.029 |
| 6 | 40 × 40 | 0.01 | 0.970 | 0.986 | 0.114 | 0.072 |
| 7 | 80 × 80 | 0.01 | 0.988 | 1.004 | 0.115 | 0.014 |
| 8 | 160 × 160 | 0.01 | 0.987 | 1.005 | 0.114 | 0.021 |

The error is largest in case 0, where $a$ is about one cell, and 1 to 3 % where $a$ is at least four and a half cells.

**Ghost stabilization.** It has to be weak here. With 0.05 instead of 0.0005, it smooths the pressure over several cells, and the error
of case 3 is 27 % instead of 5 %.

## Run it

```bash
ctest -R Struc_Hertz_Contact_ --output-on-failure            # all cases
ctest -R Struc_Hertz_Contact_8-1-procs --output-on-failure   # one case
```

in a build with `MORIS_USE_EXAMPLES=ON`. The ctest names are `Struc_Hertz_Contact_<i>-1-procs`
for i = 0…8. Case 8 (δ = 0.01, 160 × 160), the longest, takes
about 40 s.
