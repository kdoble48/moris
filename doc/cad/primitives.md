# Parts made of numbers

You don't need a CAD file. This connecting rod is five simple shapes and a table that says which of
them are solid.

::::{tab-set}
:::{tab-item} Mesh
![A connecting rod with a large and a small bore.](img/rod.webp)
:::
:::{tab-item} Cut open
![The rod cut along its length, with grid cells on the cut face.](img/rod_mesh.webp)
:::
::::

Its volume is 26 576 mm³. The mesh is within 0.004 % of that with crisp edges, and 0.93 % below it without.

::::{grid} 1 2 2 2
:::{grid-item}
![Small end of the rod with a ragged outer edge.](img/rod_plain.webp)
Crisp edges off
:::
:::{grid-item}
![Small end of the rod with a clean outer edge.](img/rod_crisp.webp)
Crisp edges on
:::
::::

## The input

Each shape is one `<Geometry>`. These are the big end and its bore, in millimetres:

```xml
<Geometry field_type="pre_defined" geom="cylinder">
  <Point>0,0,0</Point>
  <Radius>20.0</Radius>
  <Height>22.0</Height>
  <CrispEdges>true</CrispEdges>
</Geometry>
<Geometry field_type="pre_defined" geom="cylinder">
  <Point>0,0,0</Point>
  <Radius>13.0</Radius>
  <Height>40.0</Height>
  <CrispEdges>true</CrispEdges>
</Geometry>
```

The bore is longer than the big end, so their end faces do not lie on top of each other. Two surfaces in
the same place are not safe to cut.

| Shape | Tags after `Point` and the optional `Axis` |
|---|---|
| `box` | `Size`, `Rotation` (optional) |
| `cylinder` | `Radius`, `Height` |
| `capsule` | `Radius`, `Height` |
| `cone` | `Radius`, `Height`, `TopRadius` (optional) |
| `torus` | `MajorRadius`, `MinorRadius` |

`Point` is the center, halfway along the height. `Axis` can point in any direction.

## Adding and removing shapes

MORIS gives every combination of "inside" and "outside" its own phase number. `<PhaseMap>` turns these
numbers into materials. Write one binary digit per shape, 0 for inside and 1 for outside, with the first
shape on the left. For a disc (shape 1) with a hole (shape 2):

| Disc | Hole | Phase | Material |
|---|---|---|---|
| inside | inside | `00` = 0 | 1, empty |
| inside | outside | `01` = 1 | 0, solid |
| outside | inside | `10` = 2 | 1, empty |
| outside | outside | `11` = 3 | 1, empty |

```xml
<PhaseMap>0,1;1,0;2,1;3,1</PhaseMap>
```

The rod has five shapes and therefore 32 rows. `rod_is_solid` in
[`showcase.py`](https://github.com/kdoble48/moris/blob/develop/doc/cad/showcase/showcase.py) holds the
rule, and `rod_geometries` writes the map from it. Every extra shape doubles the table, so use the
{doc}`Boolean tool <tools>` for larger parts.

## Fillets

Sharp joints between shapes can be blended. In a C++ input deck, set `blend_radius` on a `COMBINED_FIELDS`
geometry:

```{figure} img/fillet.webp
:alt: A boss on a plate with sharp corners, and the same part with rounded corners.

The same Boolean without and with a blend radius.
```

A blended joint has no sharp edge, so `crisp_edges` does nothing there. The blend is a parabola, not an
exact arc. `share/doc/smooth_booleans/NOTES.md` explains how to choose the radius.

## Optimize a dimension

In a C++ deck, every number of these shapes can be a design variable. The example
`CAD_Cylinder_Hole_Radius` lets MORIS choose the radius of a hole under a volume limit whose exact answer is
0.3. It finds 0.3010 on a coarse mesh and 0.3002 on a mesh with cells half that size.

Only a hole radius has been optimized so far. Derivatives are checked for all five shapes, but
centers, axes and lengths have not been through an optimization.
