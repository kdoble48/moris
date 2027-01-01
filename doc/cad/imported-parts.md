# Imported parts

MORIS reads a closed triangle mesh, as an OBJ or STL file, and cuts it out of the background grid. This page shows three
parts that are hard to mesh by hand, the accuracy to expect, and how to import your own part.

## Accuracy

The volume is a strict check, because a lost tooth or a filled hole shows up at once.

| Part | CAD volume in mm³ | Error of the mesh | Run time |
|---|---|---|---|
| Spur gear | 38 500 | +0.004 % | 82 s |
| Pump housing | 130 568 | +0.023 % | 75 s |
| Heat sink | 13 485 | +0.006 % | 58 s |

The grids have 65 × 65 × 14, 66 × 44 × 44 and 49 × 49 × 21 cells. All three use crisp edges. The CAD volume is that of the imported triangles, with 96 facets around each full circle. Run times
are for generating the mesh on one core.

## Spur gear

Module 3, 24 teeth, 78 mm across. The web is recessed on both sides and has six lightening holes, and
the bore has a keyway.

::::{tab-set}
:::{tab-item} Mesh
![The complete gear with sharp teeth, six round holes and a keyway.](img/gear.webp)
:::
:::{tab-item} Cut open
![Half of the gear, with grid cells on the cut face.](img/gear_mesh.webp)
:::
::::

## Pump housing

A bolted foot with counterbores, a stepped bore, a top flange with eight holes, and an outlet tilted by
15°. The outlet breaks into the bore, so the surface has a curved sharp edge that no grid line follows.

::::{tab-set}
:::{tab-item} Mesh
![The complete pump housing.](img/pump.webp)
:::
:::{tab-item} Cut open
![The pump housing cut through its bore and outlet.](img/pump_mesh.webp)
:::
:::{tab-item} Close-up
![Flange edge and bolt holes with clean rims.](img/pump_crisp.webp)
:::
::::

## Heat sink

Pins of 2.5 × 2.5 mm on a 1 mm grid. Their faces sit exactly a quarter of a cell away from the grid
planes. This placement is hard for the cutting step, because grid lines can touch an edge of a pin without
entering it.

::::{tab-set}
:::{tab-item} Mesh
![The complete heat sink with 45 square pins.](img/heat_sink.webp)
:::
:::{tab-item} Cut open
![The heat sink cut through one row of pins.](img/heat_sink_mesh.webp)
:::
:::{tab-item} Close-up
![Pins with square tops and edges.](img/heat_sink_crisp.webp)
:::
::::

## Crisp edges

A surface cuts a grid cell where it crosses the edges of the cell. A sharp edge of the part that runs through the inside of a
cell is invisible to this step, so its tip is cut off. With `CrispEdges`, MORIS also puts mesh vertices on the
sharp edges of the part. The two pictures use the same 1.25 mm grid:

::::{grid} 1 2 2 2
:::{grid-item}
![Tooth tips with ragged, rounded edges.](img/gear_plain.webp)
:::
:::{grid-item}
![Tooth tips with straight, sharp edges.](img/gear_crisp.webp)
:::
::::

Switch it on for parts with flat faces, teeth, slots or drilled holes. The meshes on this page take 1.7 to 3.2 times
as long with it.
Leave it off for smooth shapes, where it does nothing. An edge counts as sharp when its two facets meet at 40° or more.
In a C++ deck, `crisp_edge_angle` on a surface mesh geometry changes this limit.

## How MORIS decides what is inside

MORIS sends a ray through the grid points and counts how often it crosses the surface. After an odd number of
crossings the ray is inside the part, after an even number outside. All crossings count, so parts with holes, pockets and
thin walls are handled like simple ones. A ray that only touches a sharp edge hits two facets at the same point without
entering the part, and MORIS does not count it as a crossing.

This only works for a closed surface. A gap or a missing facet lets the ray leave the part unnoticed. Bodies that overlap in one
file are closed, but a ray inside both of them crosses an even number of facets, so the overlap becomes a hole. MORIS warns about
both when it reads the file. A body completely inside another one becomes a hole as well. There is no warning if its normals point
inwards, because then it is meant as a cavity.

## Use your own part

This is the complete input for the spur gear. For another part, change the file name and the `<BaseGrid>` block:

```xml
<MeshGenerationParameterList>
  <Geometries>
    <Geometry field_type="object_file">
      <FileName>part.obj</FileName>
      <ObjectOrigin>0.0,0.0,0.0</ObjectOrigin>
      <CrispEdges>true</CrispEdges>
    </Geometry>
  </Geometries>
  <BackgroundMeshes>
    <BaseGrid>
      <Size>65,65,14</Size>                          <!-- number of cells -->
      <Dimensions>81.25,81.25,17.5</Dimensions>      <!-- size of the grid, in the unit of the part -->
      <Origin>-40.6977,-40.7477,-1.6625</Origin>     <!-- lowest corner of the grid -->
    </BaseGrid>
    <MeshGrids>
      <MeshGrid ind="0">
        <InitialRefinements>0</InitialRefinements>
        <InterfaceRefinements>0</InterfaceRefinements>
      </MeshGrid>
    </MeshGrids>
    <BsplineMeshes>
      <BsplineMesh ind="0">
        <MeshGridIndex>0</MeshGridIndex>
        <PolynomialOrder>1</PolynomialOrder>
      </BsplineMesh>
    </BsplineMeshes>
  </BackgroundMeshes>
  <ForegroundMesh>
    <DecompositionGrid>0</DecompositionGrid>
    <FgPolynomialOrder>1</FgPolynomialOrder>
    <TriangulateAllFgElems>false</TriangulateAllFgElems>
    <OutputExtractionOperators>false</OutputExtractionOperators>
  </ForegroundMesh>
</MeshGenerationParameterList>
```

```bash
moris --meshgen part.xml        # writes foreground_mesh.exo
```

In `foreground_mesh.exo`, the blocks whose names end in `_p0` are the part, and the blocks ending in `_p1` are the
space around it.

1. **Export a closed mesh.** Every edge must belong to exactly two triangles.
2. **Join bodies that overlap** into one before you export them.
3. **Pick a cell size** that puts at least two or three cells across the thinnest wall. A wall or gap between two
   neighboring grid points is missing in the mesh. MORIS warns and gives the thickness of the thinnest one.
4. **Shift the grid** by a fraction of a cell, so that no grid plane lies on a flat face of the part.
5. **Compare the volume** with your CAD program before you trust the mesh.

### Refine only at the surface

`InterfaceRefinements` splits the cells at the surface. Each step halves the cell size there. For the heat sink, one
step gives 0.5 mm cells at the surface:

| Heat sink | No refinement | One step |
|---|---|---|
| Volume error, crisp edges on | +0.006 % | +0.005 % |
| Volume error, crisp edges off | −4.73 % | −0.50 % |
| Memory | about 2 GB | about 7 GB |

Try crisp edges first. They fix the volume without the extra memory. Refine when you need smaller cells
at the surface for the analysis.

## Run the examples

The script [`showcase.py`](https://github.com/kdoble48/moris/blob/develop/doc/cad/showcase/showcase.py)
builds the parts and writes the inputs.

```bash
pip install numpy manifold3d netCDF4
cd doc/cad/showcase
python showcase.py make work                      # part.obj and part.xml for every part
(cd work/gear && moris --meshgen part.xml)        # writes foreground_mesh.exo
python showcase.py check work                     # compares every mesh with its CAD volume
```

`make --no-crisp` writes the same inputs without crisp edges. `render.py` and `frame.py` in the same folder draw the
pictures on this page.

## Limits

- Round faces are made of flat facets, both in the imported file and in the mesh.
- A wall or gap that no cell edge passes through, such as a thin pin between the grid lines, disappears without a warning. With
  `SdfShift`, there is no warning about thin walls at all.
- Two sharp edges closer together than a quarter of a cell can be missed.
- `SdfShift`, which moves the surface outwards or inwards, cannot be combined with `CrispEdges`.
- In an optimization, an imported surface can be moved, turned, scaled or bent with a lattice of control points
  (`translation_x`, `rotation_x`, `uniform_scale`, `lattice_cells` and others on a surface mesh geometry). These design
  variables do not work together with crisp edges. To optimize single dimensions of a part, build it from
  {doc}`basic shapes <primitives>`.
