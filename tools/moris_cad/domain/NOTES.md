# Grid and refinement assistant

Proposes the Moris background grid for a `design.json`, explains the choice, estimates memory, writes the
input for `moris --meshgen`, and previews the grid in Blender.

```sh
export PYTHONPATH=tools
python -m moris_cad.domain propose design.json --save        # grid, reasons, estimate
python -m moris_cad.domain check design.json                 # problems with the grid in the file
python -m moris_cad.domain xml design.json run/part.xml      # XML plus OBJ files, run Moris in run/
python -m moris_cad.domain preview design.json grid.blend --image grid.png
```

The exit code is 1 when a grid is refused. `tools.py` offers the same four functions to agents.

## Status

Nothing here has been run against Moris, because no binary was available. The XML is checked against the
parser source, and cell counts are checked against a separate brute-force count.

**Recommendation: continue.** The first step is to run a few small grids, compare the cut-cell counts, and
calibrate the memory estimate.

## How the grid is chosen

- **Cell size** is the smallest of: 3 cells across the thinnest wall or narrowest gap (2 cells for order 2),
  facets within 2 % of the smallest radius, and a tenth of the longest side. Walls and gaps are measured on
  the final Boolean result by shooting lines through about 1,500 surface samples.
- **B-spline order** is 2 when the thinnest wall is under a tenth of the part's length, else 1. This is a
  rule of thumb for bending.
- **Interface refinement** is used only when every solid is a sphere or a plane (see below), at the level
  with the lowest memory estimate.
- **Origin** moves by up to half a node spacing, so that grid planes stay away from flat faces. If that is
  not enough, the cells shrink by up to 10 %.
- **Limit**: a grid estimated above the limit (8 GB by default) is refused, with a coarser one that fits.

The proposal adds one key to the contract's `domain`: `bspline_order`.

## What the Moris sources say

- **Interface refinement does nothing for imported meshes.** `load_GEN_parameters_from_xml` has the settings
  commented out as a FIXME for `object_file`, although the tag is accepted. The contract's example asks for
  one level and would silently get none. Once that is fixed, pass `meshes_refine=True`.
- **A cell is cut only if its nodes lie on different sides** (`Geometry_Engine::is_intersected`). A wall
  thinner than a cell can vanish without a message. `check` reports grid edges that a surface crosses twice.
- **The contract's example puts body faces on grid planes** (faces at ±1, planes every 0.1 from -1.5).
  `check` reports this, and `propose` avoids it.
- **`OBJ_Sphere.xml` says "~10GB", but has only 17 x 17 x 17 cells.** The note looks copied from the Dragon
  example, which has 448,000. That sphere also reaches 0.53 outside its grid at low x.
- **Ellipsoids are written as meshes**, because the parser reads `SemiDiameters` from the `Point` tag.
  Boxes, cylinders, capsules, cones and tori are also meshes, with 96 facets per turn, until Moris has them.

## Limits

- The memory estimate rests on one number, the 10 GB noted for the Dragon example. The split between plain
  cells (10 kB) and cut cells (240 kB) is an assumption, and so is the scaling with order. The range shown is a
  factor of 3 each way. `estimate.calibrate` fits measured runs, and `--memory-model` uses the result.
- Refinement is simulated from reading HMR, including its buffer. It has not been compared with a real run.
- Wall and gap search samples the surface, so a very small feature on a large part can be missed.
- 3D only, and up to 10 solids in the XML, because the phase map has 2^n entries.

## Phase numbers

Materials get phases 0, 1, ... in the order in which the Boolean tree first uses them, and void is last.
`moris_cad.csg` uses the same numbers. They must agree, because Moris puts them into side set names.
