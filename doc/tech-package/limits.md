# Limits

## Do not build the joint yet

- **One load.** Only 10 kN straight down. No side load, no upward load, no fatigue.
- **Stress was not a limit.** The optimizer only saw stiffness and volume.
- **The bolts are simplified.** The pads are held rigidly. Preload, slip, prying, contact with the wall and bolt stretch are missing.
- **The surface needs work.** It is bumpy, and a few loose specks of material remain. It needs a clean CAD model
  and a check in a separate program.
- **The grid still matters.** Compliance rises 8 to 10 % when the cells are halved.

## Gears

- **2D, one process.** Contact does not work in 3D or in parallel. Helical teeth, crowning and misalignment are out of reach.
- **The full turn is coarse.** Use its torque and force pattern, not its stress.
- **The handover needs fine cells.** See {doc}`verification`.
- **Not checked:** the 2.5 mm full turn against CalculiX, and the contact pressure in whole-tooth CalculiX models.
- Contact reports written by versions of PR 128 before commit 04769a0 read 0.3 to 6 % high.

## Geometry

- Walls thinner than a cell can vanish without a message. Always compare the volume.
- **Optimizing CAD dimensions with crisp edges is not reliable on `develop`.** For boxes, cones and sloped planes, the derivatives of strain energy
  are 1.5 to 30 % off. [PR 129](https://github.com/kdoble48/moris/pull/129) fixes most of this; errors of up to 0.85 % remain on sloped
  planes. The bolted joint is not affected, because it does not use crisp edges.
- Blends are not true fillets, and their radius cannot be a design variable yet.
- Small cells of different sizes along a cut surface (PR 128) work in 2D on one process, and not together with crisp edges.

## Size and speed

- A 3D model of about 150,000 unknowns needs 10 GB. About 330,000 did not fit in 15.6 GB.
- Nothing was run on more than four cores.

## Known bug without an owner

The sweep algorithm looks wrong when only a later variable changes. This has not been investigated.
