# Technical package

What was built and computed with MORIS on this fork in December 2026: the methods, how they were checked,
the results with their run times, and what the results do not cover.

```{figure} img/joint-front.webp
:alt: Mass against compliance for seven optimized bolted joints, with a picture of design C and the run time.

The main optimization result. Each letter is a finished design; a designer picks one.
```

## The short version

| Question | Answer |
|---|---|
| Can MORIS mesh a CAD part correctly? | Yes for the four showcase parts: the volume is within 0.03 % of CAD with crisp edges on. |
| Can it design a real part? | It gives a useful shape for a bolted joint: 1.53 kg and 1.89 J against 8.22 kg and 0.74 J for the solid block. The shape is not ready to build. |
| Are the gear forces right? | Yes, where a tooth carries steady load: within 5 % of a separate finite element program (CalculiX). Near the handover from tooth to tooth, only with fine cells. |
| Are the contact stresses right? | The peak pressure is within 2 % of the Hertz formula with cells of 0.04 mm or less at the contact. |
| How long does it take? | Seconds to minutes for a mesh, about an hour for one joint design, a few minutes to a few hours for the gears. See {doc}`run-times`. |

## Status

| Part of the work | State | Where the code is |
|---|---|---|
| CAD import, crisp edges, primitives, blends | Done, tested | `develop` |
| Bolted joint: seven designs, one refined | Done, for one load case | `develop` |
| Gears, static set | Done, checked | `develop` |
| Gears, full turn with large motion | Done, coarse cells | [PR 127](https://github.com/kdoble48/moris/pull/127), not merged |
| Gears, small cells only at contacts | Done, checked | [PR 128](https://github.com/kdoble48/moris/pull/128), not merged, builds on 127 |

Results that need an open pull request are marked **needs PR 127** or **needs PR 128** on every page.

## Pages

| Page | What it holds |
|---|---|
| {doc}`methods` | The equations and settings behind the results |
| {doc}`verification` | Each check, the reference it was compared with, and the difference |
| {doc}`bolted-joint` | Load case, seven designs, the finer grid |
| {doc}`gears` | Tooth forces and contact stress of a planetary gear |
| {doc}`cad-geometry` | Volumes, fillets and chamfers |
| {doc}`run-times` | Time, unknowns, cores and memory of every run |
| {doc}`limits` | What not to use the results for |
| {doc}`reproduce` | Input files and commands |
