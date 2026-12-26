# Verification

Each row compares a MORIS result with something that does not depend on it: a formula, a CAD volume, a balance of
forces, or another program.

## Geometry

| Check | Reference | Difference |
|---|---|---|
| Volume of the spur gear, crisp edges | CAD, 38 500 mm³ | +0.004 % |
| Volume of the pump housing | CAD, 130 568 mm³ | +0.023 % |
| Volume of the heat sink | CAD, 13 485 mm³ | +0.006 % |
| Volume of the connecting rod | CAD, 26 576 mm³ | within 0.004 % |
| Boss with a 4 mm blend | Volume formula of the blend | within 0.01 % |

## Optimization

| Check | Reference | Difference |
|---|---|---|
| Gradients: 2D beam with a slot of circles, 3D boss with a blend, no crisp edges | Finite differences | about 2 × 10⁻⁷ |
| Gradients of CAD dimensions with crisp edges | Finite differences | **up to 30 % off on `develop`**, see {doc}`limits` |
| Joint C from two different starting shapes | Each other | 1.89 J and 1.88 J |
| Joints B, C, D, F on 4.2 mm instead of 8.3 mm cells | The finer grid | 8 to 10 % higher compliance, same order |
| Same joint on 1 and 3 cores | Each other | same values |

## Gears

| Check | Reference | MORIS | Difference |
|---|---|---|---|
| Sun to planet tooth force, static set | Torque balance, 838 N/mm | 821 to 840 N/mm | −2 to +0.2 % |
| Planet to ring tooth force, static set | Torque balance, 838 N/mm | 790 to 832 N/mm | −6 to −1 % |
| Ring torque over sun torque, static set | Tooth counts, 4.714 | 4.707 | −0.15 % |
| Same, full turn (needs PR 127) | 4.714 | 4.684 to 4.745 | ±0.7 % |
| Peak contact compression, 0.016 mm cells | Hertz, 1198 MPa | 1209 and 1218 MPa | +1 and +2 % |
| Peak contact pressure, 0.04 mm cells (needs PR 128) | Hertz, 1156 MPa | 1147 and 1164 MPa | within 0.8 % |
| Tooth forces, 0.6 mm cells, 0 to 18° (needs PR 127) | CalculiX | | within 4 % |
| Tooth forces, 0.08 mm cells at the contact, 6 to 18° (needs PR 128) | CalculiX | | within 5 % |

The peak pressure with 0.04 mm cells is an average over one cell. Single integration points scatter and reach up to
3.3 times the Hertz value.

### Below the surface

```{figure} img/gear-stress-depth.webp
:alt: Stress against depth in both teeth, MORIS dots against exact lines, and two contour pictures.

Compression matches the formula. Von Mises stress and shear read 8 to 10 % high.
```

The Hertz formula assumes endless steel, but the model has only 5 mm per tooth. The same block solved in CalculiX was 8 % high
with 5 mm of steel per tooth, 4 % with 10 mm, 2 % with 20 mm and 0.2 % with 80 mm. The excess comes from
the block size, not from MORIS.

### Where it goes wrong

At the handover, 19.5° into the tooth cycle, one tooth is about to let go:

| Model | Force on the tooth taking over | Force on the tooth letting go |
|---|---|---|
| CalculiX | 693 N/mm | 218 N/mm |
| MORIS, 0.6 mm cells | 717 N/mm | 182 N/mm |
| MORIS, uniform 1.25 mm cells | 788 N/mm | about 29 N/mm |

Do not use 1.25 mm cells for the load sharing near the handover.

## Tests and review

- `develop` at commit 8c1d9c0: all 70 C++ test programs and all 703 Python tests passed.
- Examples: 91 of 103 passed. This run was on the combined pull requests before they were merged, not on that commit. Nine need the GCMMA library, which is not freely available. `ChannelTurbulent2D`
  has an outdated expected value, and `Laplace` on four processes crashes at random. Neither is part of this package.
- The pull requests were reviewed by a second, independent Claude session. **No person has reviewed the code yet.**
