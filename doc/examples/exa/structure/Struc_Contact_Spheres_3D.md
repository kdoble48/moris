# Two spheres pressed together in 3D

Two steel bodies with spherical caps are pressed together without friction. The contact area is small compared with the
bodies, so the contact pressure can be compared with the theory of Hertz. The example shows how to set up contact between
surfaces in 3D.

```{exa-summary} projects/EXA/structure/contact/Struc_Contact_Spheres_3D
```

## Problem

| | |
|---|---|
| Domain | one quarter of the pair, 5 × 5 × 10 mm, 10 × 10 × 20 elements, linear interpolation |
| Bodies | caps of radius 200 mm, 0.0005 mm apart at the center |
| Material | Saint Venant-Kirchhoff, E = 206,000 MPa, ν = 0.3 |
| Supports | symmetry planes x = 0 and y = 0; the outer faces move 0.02 mm towards the other body |
| Analysis | static, large displacement |

## Setup in MORIS

**Contact (FEM).** `STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL` on both surfaces with a finite-difference Jacobian.
The input parameters are the same as in 2D, with two differences:

- The surfaces are made of triangles, so `nonconformal_integration_order` must be a triangle rule, here `TRI_3`.
- The ray lengths should be short, here −0.1 mm and 0.3 mm. Only points within this distance of the other surface are paired,
  so short rays also make the contact search faster.

The parameter γ is 1. The surfaces are cut into flat triangles, and the small gaps and overlaps between them change the
contact pressure in proportion to γ. A small value gives a smoother pressure.

**Integration (FEM).** `use_moment_fitting` replaces the integration points of the many tetrahedra in a cut element by a
few points per element, which makes the assembly faster.

**Contact report (FEM).** `contact_report_file` writes the points at which the contact is closed. In 3D it has columns for
z and for the third component of the normal: `time,phase,X,Y,Z,x,y,z,nx,ny,nz,pressure,gap,weight`.

## What the test checks

The force F follows from the contact report. For two spheres of radius R, Hertz gives the contact radius
a = (3 F R / (8 E\*))^(1/3) with E\* = E / (2 (1 − ν²)), and the largest pressure p₀ = 3 F / (2 π a²). The test checks that

- both bodies feel the same force, within 0.1%,
- the contact area agrees with a, within 5% of the radius,
- the mean pressure in the inner half of the contact agrees with Hertz, within 6%.

The theory assumes bodies that are much larger than the contact. Here the contact is 4.5 mm wide and the bodies are 10 mm
wide, which is one reason for the remaining difference.

## Run it

```bash
ctest -R Struc_Contact_Spheres_3D --output-on-failure
```

in a build with `MORIS_USE_EXAMPLES=ON`.
