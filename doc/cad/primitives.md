# Parts from basic shapes

A part made of boxes, cylinders, cones, capsules and tori needs no CAD file. You give the dimensions of each shape and a table
that says which combinations are solid. The dimensions can also be design variables. This connecting rod is four
cylinders and a box:

::::{tab-set}
:::{tab-item} Mesh
![A connecting rod with a large and a small bore.](img/rod.webp)
:::
:::{tab-item} Cut open
![The rod cut along its length, with grid cells on the cut face.](img/rod_mesh.webp)
:::
:::{tab-item} Close-up
![Small end of the rod with a clean outer edge.](img/rod_crisp.webp)
:::
::::

Its volume is 26 576 mm³, and the mesh is within 0.004 % of that. Generating it takes 20 s on one core.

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

## Blended joints

A sharp joint between shapes can be rounded. In a C++ input deck, set `blend_radius` on a `COMBINED_FIELDS`
geometry:

```cpp
aParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
aParameterLists.set( "dependencies", "Plate", "Boss" );
aParameterLists.set( "use_minimum", true );    // union; false gives the intersection
aParameterLists.set( "blend_radius", 4.0 );    // 0 is a sharp joint
```

```{figure} img/fillet.webp
:alt: A round boss on a plate, cut open, with a sharp corner at the top and with a rounded corner at the bottom.

The same boss without and with a blend radius.
```

A union gains material in its concave corners, and an intersection loses material at its convex edges. The blend is a
parabola, not a circular arc. For two faces at a right angle:

| To match a circular fillet of radius R in… | Set `blend_radius` to |
|---|---|
| where the rounding starts on each face | R |
| the smallest radius of curvature | 1.41 R |

Three things to know before you use it:

- The blend acts wherever two surfaces are closer than `blend_radius`, not only at joints.
- The radius is a constant and cannot be a design variable.
- A blended joint has no sharp edge, so `crisp_edges` does nothing there.

## Optimize a dimension

In a C++ deck, the center, the axis and every size of these shapes can be a design variable. Give a lower limit, a start value
and an upper limit in place of the number:

```cpp
aParameterLists( GEN::GEOMETRIES ).add_parameter_list(
        prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
aParameterLists.set( "radius", 0.1, 0.2, 0.4 );    // lower limit, start, upper limit
```

The example {doc}`CAD_Cylinder_Hole_Radius </examples/exa/optimization/CAD_Cylinder_Hole_Radius>` finds the radius of a
hole under a volume limit whose exact answer is 0.3. It gets 0.3010 on a coarse mesh and 0.3002 on a mesh with cells half that size.

Before a long run, compare the gradients with finite differences, as described in the
{doc}`workflow guide </user-guide/workflow>`.
