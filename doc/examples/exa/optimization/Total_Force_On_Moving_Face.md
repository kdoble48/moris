# Total force on a face that changes size

A plate on an elastic foundation, pushed by a force on the wall of a round hole. The radius and the
position of the hole are design variables, so the loaded area changes with the design. The force
must not. The deck evaluates three designs and compares the gradients with finite differences.

```{exa-summary} projects/EXA/optimization/Total_Force_On_Moving_Face
```

## Load per area or total load

A boundary load in MORIS is a load per area: the property of the IWG is integrated over the surface.
When the surface grows, so does the resulting force. That is right for a pressure. For a force that
was given in newtons it is wrong, both when the design changes and when the mesh finds a slightly
different area than the CAD model has.

The IWG parameter `load_area_IQI` makes the load a total. It names an IQI of type `VOLUME` on the
same side sets, which measures the area:

```cpp
aParameterLists.set( "leader_properties", "PropWallForce,Traction" );    // the force itself, 1000;0;0
aParameterLists.set( "load_area_IQI", "IQIAreaWall" );
```

MORIS measures the area of every design before it solves, and divides the load by it.

- It works for every load on a side set, for example a traction, a pressure or a heat flux.
- The density property of the IQI selects a part of the side sets. Use the same condition as in the load.
- For gradients, add the IQI to `IQI_types` of GEN. Only the adjoint method is supported.
- The IQI must not be normalized.

## Problem

| | |
|---|---|
| Domain | 2.0 × 1.0 × 0.2 plate, 20 × 10 × 2 elements |
| Hole | `CYLINDER` along z, design variables `center_x` and `radius` |
| Material | linear elastic, E = 6.9 × 10¹⁰, ν = 0.33, phase 1 |
| Support | elastic foundation in the whole plate, k = 10¹⁰ |
| Loads | total force (1000, 0, 0) and pressure 5000 on the wall of the hole, total force (0, 500, 0) on the end x = 2 |
| Time | two equal steps from 0 to 1 with constant loads |
| Evaluations | radius 0.2, 0.25 and 0.3 |

The foundation carries the whole load, so the integral of k · u equals the applied force on any mesh.
The pressure adds no force, because the wall is closed.

## What the test checks

- The reaction of the foundation is 1000 in x and 500 in y for all three radii, to a relative
  tolerance of 10⁻⁶, and its analytic gradients are zero.
- The analytic gradients of the strain energy, summed over both time steps, equal the central finite
  differences to a relative tolerance of 5 · 10⁻⁵.

## Run it

```bash
ctest -R Total_Force_On_Moving_Face --output-on-failure    # in a build with MORIS_USE_EXAMPLES=ON
```
