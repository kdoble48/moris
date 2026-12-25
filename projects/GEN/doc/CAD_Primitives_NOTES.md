# CAD primitives as design variables

## What works

`BOX`, `CYLINDER`, `CAPSULE`, `CONE` and `TORUS` are level-set field types. Each one is the exact
signed distance (negative inside) and has derivatives with respect to every parameter and to the
coordinates.

| Field type | Parameters after `center_*` and `axis_*` | Mesh generator tags after `Point` and `Axis` |
|---|---|---|
| `BOX` | `rotation`, `size_x`, `size_y`, `size_z` | `Rotation`, `Size` |
| `CYLINDER` | `radius`, `height` | `Radius`, `Height` |
| `CAPSULE` | `radius`, `height` | `Radius`, `Height` |
| `CONE` | `radius`, `height`, `top_radius` | `Radius`, `Height`, `TopRadius` |
| `TORUS` | `major_radius`, `minor_radius` | `MajorRadius`, `MinorRadius` |

- Sizes and heights are full lengths, and the center is halfway along the height.
- The axis defaults to +z and is normalized internally. Only its direction matters.
- A cone's axis points from the base to the top. `TopRadius` defaults to zero, a pointed cone.
- A capsule's height includes both round ends. If an optimizer makes it shorter than twice the
  radius, it stays a sphere.
- A box's local x and y directions come from the smallest rotation that takes +z to the axis,
  followed by `rotation` (radians) about the axis.

In the mesh generator, `Axis`, `Rotation` and `TopRadius` are optional:

```xml
<Geometry field_type="pre_defined" geom="cylinder">
    <Point>0.0,0.0,0.0</Point>
    <Axis>0.0,1.0,1.0</Axis>
    <Radius>0.2</Radius>
    <Height>1.5</Height>
</Geometry>
```

## Where a derivative is undefined

- On the axis, the radial part is zero.
- Where two faces are equally close from the inside, one of them is used.
- On an edge, the derivative of one adjacent face is used.
- On the center line of a torus tube, only the minor radius has a derivative.
- A box axis exactly along -z has no unique smallest rotation. The box is still well defined, but
  it turns quickly as the axis passes that direction, so do not start an axis optimization there.

## Limits

- Bounds of a dimension must be strictly greater than zero, because the parameter check for design
  variables excludes the limits of its range. This also holds for the existing circle and sphere.
- Because only the direction of the axis matters, its length is a free direction for an optimizer.
  Fix one component, or bound all three.
- A torus whose major radius is smaller than its minor radius has the right shape, but its field is
  not the exact distance inside.

## What was checked

- Derivatives match finite differences at 500 random points for each of seven shapes.
- Moris meshed every shape with a tilted axis on a 24 x 24 x 24 grid. The volumes are 1.9% to 2.9% below
  the exact ones, because flat cuts clip curved faces and sharp edges. On a 48 x 48 x 48 grid the box
  and the cylinder are within 0.5%.
- No optimization has been run with these shapes yet.

## Recommendation

Continue. The next useful step is a small optimization that changes the radius of a cylindrical hole.
