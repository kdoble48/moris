# CAD in MORIS

MORIS can take a CAD part, mesh it with its sharp edges intact, and optimize the material around
the features you want to keep. No body-fitted mesh is needed: the part is cut out of a regular
background grid.

```{figure} img/pump_mesh.webp
:alt: A pump housing cut open. The cut face shows square grid cells inside the walls and small triangles along every surface.

A pump housing, imported from an OBJ file and cut open. Blue cells are whole cells of the background
grid. Orange cells are the pieces of cells that the surface passes through.
```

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

No CAD file at all: four cylinders and a box, written as numbers. Volume within 0.004 %.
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
| an OBJ or STL file | {doc}`imported-parts` |
| dimensions, but no CAD file | {doc}`primitives` |
| CAD features to keep and a region to optimize | {doc}`optimized-part` |
| a Blender scene, a STEP file, a sketch, or a part with named dimensions | {doc}`tools` |

## Which pull requests it needs

These pages describe features from pull requests that merge separately. The showcase needs the first
three.

| Feature | Pull request |
|---|---|
| Imported parts with holes keep their volume | [108](https://github.com/kdoble48/moris/pull/108) |
| `BOX`, `CYLINDER`, `CAPSULE`, `CONE` and `TORUS` | [115](https://github.com/kdoble48/moris/pull/115) |
| Crisp edges | [120](https://github.com/kdoble48/moris/pull/120) |
| STL files, and checks on imported meshes | [103](https://github.com/kdoble48/moris/pull/103) |
| Fillets | [107](https://github.com/kdoble48/moris/pull/107) |
| Imported shapes as design variables | [111](https://github.com/kdoble48/moris/pull/111) |
| Crisp CAD with a smooth optimized boundary, 2D example | [118](https://github.com/kdoble48/moris/pull/118) |
| Python tools | [96](https://github.com/kdoble48/moris/pull/96) to [102](https://github.com/kdoble48/moris/pull/102), [105](https://github.com/kdoble48/moris/pull/105), [106](https://github.com/kdoble48/moris/pull/106), [109](https://github.com/kdoble48/moris/pull/109), [110](https://github.com/kdoble48/moris/pull/110), [112](https://github.com/kdoble48/moris/pull/112), [113](https://github.com/kdoble48/moris/pull/113) |
