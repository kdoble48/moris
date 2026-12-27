# CAD in MORIS

MORIS meshes a CAD part without a body-fitted mesh, keeps its sharp edges, and can optimize the material around
the features you want to fix. These pages show how to bring a part in, how accurate the result is, and where the
limits are.

```{figure} img/pump_mesh.webp
:alt: A pump housing cut open. The cut face shows square grid cells inside the walls and small triangles along every surface.

A pump housing, imported from an OBJ file and cut open.
```

## How it works

1. **A regular background grid** covers the part and some space around it. The grid does not follow the part.
2. **Each surface is a geometry** that tells MORIS for any point whether it is inside or outside: an imported
   triangle mesh, a shape given by its dimensions, or a free boundary that the optimizer moves.
3. **Cells that a surface passes through are cut.** MORIS splits them into small tetrahedra along the surface (orange in
   the picture) and leaves all other cells whole (blue).
4. **The analysis uses the grid functions** on both kinds of cells. Supports and loads are applied to the cut surface
   in the weak form.

The grid stays the same when a surface moves, so a changed dimension or an optimization step needs no manual meshing.

## Showcase

Each picture shows the mesh that MORIS wrote, not the CAD model. Open a card for the input, the
numbers and the steps to run it yourself.

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} Spur gear
:img-top: img/gear.webp
:link: imported-parts
:link-type: doc

24 involute teeth, a keyway and seven openings, from one OBJ file. Volume within 0.004 %.
:::

:::{grid-item-card} Pump housing
:img-top: img/pump.webp
:link: imported-parts
:link-type: doc

A tilted outlet that breaks into a stepped bore, and twelve bolt holes. Volume within 0.03 %.
:::

:::{grid-item-card} Heat sink
:img-top: img/heat_sink.webp
:link: imported-parts
:link-type: doc

45 square pins, set a quarter of a cell off the grid planes. Volume within 0.006 %.
:::

:::{grid-item-card} Connecting rod
:img-top: img/rod.webp
:link: primitives
:link-type: doc

No CAD file: four cylinders and a box, given by their dimensions. Volume within 0.004 %.
:::

:::{grid-item-card} Crisp and smooth in one part
:img-top: img/part3d_final.webp
:link: optimized-part
:link-type: doc

The wall plate, the pipe ring and the load block stay exact CAD. MORIS shaped everything between them.
:::

:::{grid-item-card} Bolted bracket
:img-top: img/bolted_bracket_card.webp
:link: optimized-part
:link-type: doc

Four M12 bolts and 10 kN on a 25 mm pin, optimized at different weight limits.
:::
::::

## Which page to read

| You have… | Read |
|---|---|
| a STEP file and a load, and want the stress | {doc}`step-to-report` |
| an OBJ or STL file | {doc}`imported-parts` |
| dimensions, but no CAD file | {doc}`primitives` |
| CAD features to keep and a region to optimize | {doc}`optimized-part` |
| a Blender scene, a STEP file, a sketch, or a part with named dimensions | {doc}`tools` |

## When to use it

Immersed meshing suits parts that are hard to mesh with fitted elements, parts whose shape changes during an
optimization, and studies with many variants of one part. Keep these points in mind:

- **Cell size.** Put at least two or three cells across the thinnest wall. A wall thinner than one cell can vanish
  without a message.
- **Curved faces** are cut into flat facets. Smaller cells make them rounder.
- **Sharp edges** are kept only with `CrispEdges` (XML) or `crisp_edges` (C++), which are off by default. See
  {doc}`imported-parts`.
- **Input.** A mesh, an analysis or an optimization can be an {doc}`XML file <../user-guide/xml-input>`. Your own functions need
  a C++ {doc}`input deck <../user-guide/deck-anatomy>`. The {doc}`Python tools <tools>` write both.
- **Accuracy.** Compare the volume with the CAD volume first, then check results on two grids.
