# Fillets by smooth Booleans

A `COMBINED_FIELDS` field has an optional parameter `blend_radius` (default 0, a sharp minimum or maximum). A positive
value gives fillet-like joints and continuous first derivatives.

```cpp
aParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
aParameterLists.set( "dependencies", "Plate", "Boss" );
aParameterLists.set( "use_minimum", true );     // union
aParameterLists.set( "blend_radius", 0.25 );
```

A union gains material in concave corners. An intersection (`use_minimum = false`) loses material at convex edges. For a
difference, use an intersection with a `SCALED_FIELD` with factor -1.

## Choosing the radius

The formula and its properties are documented in `cl_GEN_Combined_Fields.hpp`. For two flat faces, with angle `a`
between their normals, compared with a circular fillet of radius `R`:

|                                    | Blend `r`                              | Circular fillet `R` | Perpendicular faces      |
|------------------------------------|----------------------------------------|---------------------|--------------------------|
| Distance from corner to touch point | `r / sin(a)`                          | `R tan(a/2)`        | same if `r = R`          |
| Smallest radius of curvature       | `r cos(a/2) / (2 sin^2(a/2))`          | `R`                 | same if `r = sqrt(2) R`  |

So `r = R` gives the same footprint, but the middle is tighter (0.71 R). Use `r = 1.41 R` if `R` is a minimum radius.

These relations need signed distance fields. Superellipses, superellipsoids and scaled fields are not signed distances, so
their blend size varies with the slope of the field.

## Limits

- The blend is a parabola, not an arc, so it is not an exact constant-radius fillet.
- It acts wherever two fields are within `r` of each other, not only at joints. Flush or nearly parallel faces move by up to
  `r / 4` (at most `r / 2` for any number of fields). Do not list the same solid twice.
- Nested blends depend on the nesting. The order is only irrelevant within one `COMBINED_FIELDS`.
- The radius is a constant, not a design variable.
- The background mesh has to resolve the fillet, since edges are normally cut by linear interpolation.
- Field arrays (`create_field_array_parameter_list`) do not expose the radius.

## Sensitivities

All fields with a nonzero weight contribute. Their sensitivities and ADV IDs are joined in the same order, so the length
changes from node to node and an ID can appear more than once. The callers (`Design_Field`, `PDV_Property`,
`Intersection_Node_Level_Set`,
`Intersection_Node_Analytic`, `PDV_Host_Manager`, `Stored_Field`, `Scaled_Field`, `Summed_Fields`) were checked by
reading; they take the length from the data and add up repeated IDs.

## Recommendation

Continue. A short 2D optimization of a slot made of three blended circles runs, with shape gradients that match finite
differences to about 2e-7. Worthwhile next steps are a 3D case, and the radius as a design variable (its derivative is
`( sum( w_i^2 ) - 1 ) / 2`).
