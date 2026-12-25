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

Checked against a real Moris (commit 1cc76be, a test build without STK or PETSc, one process):

| Case | Result |
|---|---|
| Boxes, cylinders, spheres and planes; orders 1 to 3; up to two refinement levels; up to 439,000 cells | Cut cells match one by one in all 22 runs |
| Torus, 3 runs on main | 53 to 542 cells differ, and Moris loses about 10 % of the volume |
| Same 3 runs with the fix of PR 108 (commit deef5e3) | Cut cells match one by one; volume is 0.9 % low at 40 cells per side |
| Three refinement levels | Cut cells match; Moris makes about 6 % more cells in all |
| A mesh and a sphere with interface refinement | Moris stops with an error; `check` warns |
| A thin plate that falls between the nodes | Moris crashes; `check` warns |
| The contract's example grid | Runs, but with 3,592 cut cells instead of 1,990; `check` warns |

The torus error is the inside/outside bug for shapes with holes that PR 108 fixes. Six of the other runs were
repeated with that fix and still match. Until it is merged, do not trust Moris meshes of a single mesh with
holes or hollows. Cutting a hole with a separate solid works.

**Recommendation: continue.** Next, make refinement work for meshes.

## How the grid is chosen

- **Cell size** is the smallest of: 3 cells across the thinnest wall or narrowest gap (2 cells for order 2),
  facets within 2 % of the smallest radius, and a tenth of the longest side. Walls and gaps are measured on
  the final Boolean result by shooting lines through about 1,500 surface samples.
- **B-spline order** is 2 when the thinnest wall is under a tenth of the part's length, else 1. This is a
  rule of thumb for bending.
- **Interface refinement** is used only when every solid is a sphere or a plane (see below), at the level
  with the lowest memory estimate, and at most 2.
- **Origin** moves by up to half a node spacing, so that grid planes stay away from flat faces. If that is
  not enough, the cells shrink by up to 10 %.
- **Limit**: a grid estimated above the limit (8 GB by default) is refused, with a coarser one that fits.

The proposal adds one key to the contract's `domain`: `bspline_order`.

## What the Moris sources say

- **Interface refinement does nothing for imported meshes.** `load_GEN_parameters_from_xml` has the settings
  commented out as a FIXME for `object_file`, although the tag is accepted. The contract's example asks for
  one level and gets none. With a sphere in the same design, only the sphere is refined, and Moris stops
  because cut cells lie on different levels. Once that is fixed, pass `meshes_refine=True`.
- **A cell is cut only if its nodes lie on different sides** (`Geometry_Engine::is_intersected`). A wall
  thinner than a cell can vanish without a message. `check` reports grid edges that a surface crosses twice.
- **The contract's example puts body faces on grid planes** (faces at ±1, planes every 0.1 from -1.5).
  Moris then cuts the cells on both sides and makes slivers. `propose` avoids it.
- **Refinement has two buffers.** The mesh generator asks for `max(order - 1, 1)` rings, and
  `Parameters::get_staircase_buffer` raises the second one to the B-spline order.
- **Finding inside nodes is slow.** Moris tests every node against every facet, about 60 ns each. The Dragon
  example would need well over an hour here, so it was not run to the end. The work on fast geometry
  queries would change `SECONDS_PER_TEST`.
- **`OBJ_Sphere.xml` says "~10GB", but has only 17 x 17 x 17 cells.** The note looks copied from the Dragon
  example, which has 448,000. That sphere also reaches 0.53 outside its grid at low x.
- **Ellipsoids are written as meshes**, because the parser reads `SemiDiameters` from the `Point` tag.
  Boxes, cylinders, capsules, cones and tori are also meshes, with 96 facets per turn, until Moris has them.

## Limits

- The memory estimate is fitted to the 24 runs in `measured_runs.json`, all within a factor of 1.3. The largest
  took 7.4 GB, order 3 rests on three runs, and other builds or parallel runs may differ. It gives 9.2 GB for the
  Dragon example, whose note says about 10 GB. `estimate.calibrate` refits it to other runs.
- Wall and gap search samples the surface, so a very small feature on a large part can be missed.
- 3D only, and up to 10 solids in the XML, because the phase map has 2^n entries.

## Phase numbers

Materials get phases 0, 1, ... in the order in which the Boolean tree first uses them, and void is last.
`moris_cad.csg` uses the same numbers. They must agree, because Moris puts them into side set names.
