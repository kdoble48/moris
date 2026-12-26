# Imported parts

Three parts that are hard to mesh, each read from a single OBJ file. The input for each is a short
XML file, and no part needed any manual meshing.

## The result

Volume is a strict check here, because a lost tooth or a filled hole shows up at once.

| Part | Before | PR 108 | With crisp edges | Run time, crisp edges |
|---|---|---|---|---|
| Spur gear | −69.7 % | −0.86 % | **+0.004 %** | 82 s |
| Pump housing | −38.8 % | −0.47 % | **+0.023 %** | 75 s |
| Heat sink | −36.1 % | −4.7 % | **+0.006 %** | 58 s |

The numbers are the difference from the CAD volume: 38 500, 130 568 and 13 485 mm³. The grids have
65 × 65 × 14, 66 × 44 × 44 and 49 × 49 × 21 cells. Run times are for one core of a 4-core cloud
machine (Xeon 2.3 GHz); {doc}`../tech-package/run-times` compares them with whole analyses.

"Before" is `develop` at commit 2564292. It wrote these meshes without reporting an error. The other
two columns include [pull request 108](https://github.com/kdoble48/moris/pull/108) and
[120](https://github.com/kdoble48/moris/pull/120), with crisp edges off and on. The CAD volume is that of the imported triangles,
with 96 facets around each full circle.

## Spur gear

Module 3, 24 teeth, 78 mm across. The web is recessed on both sides and has six lightening holes, and
the bore has a keyway.

::::{tab-set}
:::{tab-item} With both changes
![The complete gear with sharp teeth, six round holes and a keyway.](img/gear.webp)
:::
:::{tab-item} Before
![The same gear with most of its body missing and loose pieces of teeth.](img/gear_develop.webp)
:::
:::{tab-item} Cut open
![Half of the gear, with grid cells on the cut face.](img/gear_mesh.webp)
:::
::::

Crisp edges are what keeps the tooth tips square. Both pictures use the same 1.25 mm grid:

::::{grid} 1 2 2 2
:::{grid-item}
![Tooth tips with ragged, rounded edges.](img/gear_plain.webp)
Crisp edges off
:::
:::{grid-item}
![Tooth tips with straight, sharp edges.](img/gear_crisp.webp)
Crisp edges on
:::
::::

## Pump housing

A bolted foot with counterbores, a stepped bore, a top flange with eight holes, and an outlet tilted by
15°. The outlet breaks into the bore, so the surface has a curved sharp edge that no grid line follows.

::::{tab-set}
:::{tab-item} With both changes
![The complete pump housing.](img/pump.webp)
:::
:::{tab-item} Before
![The pump housing with half of the flange missing and grooves through the foot.](img/pump_develop.webp)
:::
:::{tab-item} Cut open
![The pump housing cut through its bore and outlet.](img/pump_mesh.webp)
:::
::::

::::{grid} 1 2 2 2
:::{grid-item}
![Flange edge and bolt holes with chipped rims.](img/pump_plain.webp)
Crisp edges off
:::
:::{grid-item}
![Flange edge and bolt holes with clean rims.](img/pump_crisp.webp)
Crisp edges on
:::
::::

## Heat sink

Pins of 2.5 × 2.5 mm on a 1 mm grid. Their faces sit exactly a quarter of a cell away from the grid
planes. This placement is hard for the cutting step, because grid lines can touch an edge of a pin without
entering it.

::::{tab-set}
:::{tab-item} With both changes
![The complete heat sink with 45 square pins.](img/heat_sink.webp)
:::
:::{tab-item} Before
![The heat sink with only seven pins left and two grooves through its base.](img/heat_sink_develop.webp)
:::
:::{tab-item} Cut open
![The heat sink cut through one row of pins.](img/heat_sink_mesh.webp)
:::
::::

::::{grid} 1 2 2 2
:::{grid-item}
![Pins with rounded tops and edges.](img/heat_sink_plain.webp)
Crisp edges off
:::
:::{grid-item}
![Pins with square tops and edges.](img/heat_sink_crisp.webp)
Crisp edges on
:::
::::

## Why parts used to go missing

To cut the grid, MORIS asks which grid points are inside the part. It sends out a ray and finds every place
where the ray crosses the surface. The old check used only the last two crossings. That is enough for a
sphere, but a ray through a part with holes enters and leaves it several times. Every stretch of material
except the last one was then taken for empty space.

[Pull request 108](https://github.com/kdoble48/moris/pull/108) uses all crossings and finds them faster. It also
handles a grid line that only touches a sharp edge. Such a line hits two faces at one point, but does not enter
the part, so it must not be cut.

## Run it

The script [`showcase.py`](https://github.com/kdoble48/moris/blob/develop/doc/cad/showcase/showcase.py)
builds the parts and writes the inputs. Each run took 20 to 82 seconds on one core.

```bash
pip install numpy manifold3d netCDF4
cd doc/cad/showcase
python showcase.py make work                      # part.obj and part.xml for every part
(cd work/gear && moris --meshgen part.xml)        # writes foreground_mesh.exo
python showcase.py check work                     # compares every mesh with its CAD volume
```

`make --no-crisp` writes the same inputs without crisp edges. `render.py` in the same folder draws the
pictures on this page. In `foreground_mesh.exo`, the blocks whose names end in `_p0` are the part, and the
blocks ending in `_p1` are the space around it.

## Use your own part

```xml
<Geometry field_type="object_file">
  <FileName>part.obj</FileName>
  <ObjectOrigin>0.0,0.0,0.0</ObjectOrigin>
  <CrispEdges>true</CrispEdges>
</Geometry>
```

1. **Export a closed mesh.** Every edge must belong to exactly two triangles.
2. **Pick a cell size** that puts at least two or three cells across the thinnest wall. A wall thinner
   than one cell can vanish without a message.
3. **Shift the grid** by a fraction of a cell, so that no grid plane lies on a flat face of the part.
4. **Compare the volume** with your CAD program before you trust the mesh.

### Refine only at the surface

`InterfaceRefinements` in the `<MeshGrid>` block splits the cells at the surface. Each step halves the cell
size there:

```xml
<MeshGrid ind="0">
  <InitialRefinements>0</InitialRefinements>
  <InterfaceRefinements>1</InterfaceRefinements>
</MeshGrid>
```

For the heat sink, one step gives 0.5 mm cells at the surface:

| Heat sink | No refinement | One step |
|---|---|---|
| Volume error, crisp edges off | −4.73 % | −0.50 % |
| Volume error, crisp edges on | +0.006 % | +0.005 % |
| Memory | about 2 GB | about 7 GB |

Try crisp edges first. They fix the volume without the extra memory. Refine when you need smaller cells
at the surface for the analysis.

## Limits

- Round faces are still made of flat facets, both in the OBJ file and in the mesh.
- Two sharp edges closer together than a quarter of a cell can be missed.
- `SdfShift` cannot be combined with `CrispEdges`.
