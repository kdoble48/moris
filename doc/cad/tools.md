# Python CAD tools

The `moris_cad` tools connect MORIS to Blender, STEP files, sketches and named dimensions. They all read and
write the same `design.json`, so you can combine them.

```bash
pip install -e "tools[blender,test]"    # Python 3.13; leave out "blender" to use your own Blender
```

Each tool has its own requirements in `tools/moris_cad/<tool>/requirements.txt` and its limits in
`NOTES.md` next to it.

## One file, three parts

This plate has named dimensions. Change them, and the holes move and the grid follows:

```{figure} img/plates.webp
:alt: Three square plates with four, six and nine holes and different thicknesses.

The MORIS meshes of one design file at three settings. Volumes are within 0.06 % of the CAD.
```

```bash
cp tools/moris_cad/parametric/examples/plate.json .
python -m moris_cad.parametric set plate.json bolts=6 "hole_r=5.5 mm"    # change the part
python -m moris_cad.domain propose plate.json --save                     # choose the grid, with reasons
python -m moris_cad.domain xml plate.json run/part.xml                   # write the MORIS input
(cd run && moris --meshgen part.xml)
```

For the pictures, `<CrispEdges>true</CrispEdges>` was added to every `<Geometry>` in `part.xml`, because the
tool does not write it yet. The XML route takes at most ten solids, here the plate and nine holes.

## Sketches

Draw roughly, state the rules, and get exact geometry. This outline has a rounded inner corner, two
holes and a named width:

```{figure} img/sketch_mesh.webp
:alt: An L-shaped outline with two holes on a square grid.

The sketch in MORIS as a 2D part, on 2 mm cells. The meshed area is within 0.04 % of the outline.
```

```bash
cp tools/moris_cad/sketch/examples/bracket.sketch.json .
python -m moris_cad.sketch check bracket.sketch.json --picture bracket.svg
python -m moris_cad.sketch extrude angle.json body bracket.sketch.json --height 0.02
python -m moris_cad.sketch rebuild angle.json --set width=0.11
```

## All tools

| Tool | Use it to… | Start with |
|---|---|---|
| `export` | send a Blender scene to MORIS | `python -m moris_cad.export part.blend out --units mm` |
| `step` | read a STEP file and keep the names of its faces | `python -m moris_cad.step import part.step out` |
| `sketch` | draw with constraints, then extrude or revolve | `python -m moris_cad.sketch check part.sketch.json` |
| `parametric` | change named dimensions and rebuild | `python -m moris_cad.parametric rebuild plate.json` |
| `csg` | turn Boolean cuts into MORIS phases | `python -m moris_cad.csg design.json --out build` |
| `domain` | choose the grid and estimate its memory | `python -m moris_cad.domain propose design.json` |
| `measure` | check volume, walls and gaps | `python -m moris_cad.measure thickness design.json` |
| `regions` | paint loads and supports on faces | `python -m moris_cad.regions check design.json` |
| `cases` | write a stress, heat or optimization input | `python -m moris_cad.cases design.json --template linear_elasticity --out run` |
| `results` | look at results in Blender | `python -m moris_cad.results info result.exo` |
| `jointloads` | read the force and moment at each bolt and pin from a result | `python -m moris_cad.jointloads export joints.json --result result.exo` |
| `reconstruct` | turn an optimized shape into a clean solid | `python -m moris_cad.reconstruct result.exo` |
| `mcp_server` | let an AI agent design and run | `python -m moris_cad.mcp_server --workspace ~/moris-workspace --moris-binary /path/to/moris` |

XML alone cannot run an analysis yet, so `cases` writes a C++ input deck.
