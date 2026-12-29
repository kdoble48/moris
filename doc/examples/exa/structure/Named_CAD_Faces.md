# Loads and supports on named CAD faces

A bar from an `.obj` file, tilted against the background mesh and pulled along its axis. The faces of the
bar have names in the file. The support and the load are put on faces by name, and the result is
compared with the exact solution of a bar in tension.

```{exa-summary} projects/EXA/structure/linear/Named_CAD_Faces
```

## From a named face to a side set

An immersed mesh does not contain the faces of the CAD model. MORIS cuts its background mesh along the
surface, and all of the cut faces between phase 0 and phase 1 are in one side set, `iside_b0_0_b1_1`.

Groups in the `.obj` file say which facets belong together:

```text
g held
f 4 1 5 8
g loaded
f 2 3 7 6
g sides
f 1 4 3 2
...
```

With `named_faces`, MORIS makes one more side set for every group, with the name of the group at the end:

```cpp
aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
aParameterLists.set( "file_path", ".../Bar.obj" );
aParameterLists.set( "crisp_edges", true );
aParameterLists.set( "named_faces", true );
```

| Side set | Cut faces |
|---|---|
| `iside_b0_0_b1_1` | the whole surface of the bar |
| `iside_b0_0_b1_1_held` | the end that is held |
| `iside_b0_0_b1_1_loaded` | the end with the load |
| `iside_b0_0_b1_1_sides` | the other four faces |

- Every cut face is assigned to the closest facet of the file.
- `crisp_edges` cuts the mesh along the edges between the faces, so each set ends exactly at the edge of
  its face. This also holds for a border with straight sides between two named faces on one flat side, such
  as a rectangular patch with a load. Without `crisp_edges`, faces of the mesh that run across an edge go
  to one side or the other.
- A round border on a flat side, such as a washer seat, is cut off a little in every cell, so its area comes
  out slightly too small. Use cells that are smaller than the radius. For a circle with few sides, a
  `crisp_edge_angle` below the angle between two of its sides makes the area exact, but the run takes about
  twice as long. Do not use this for circles with many sides: the run gets very slow or stops with an error.
  Measured values are in `projects/GEN/doc/Crisp_Edges_NOTES.md`.
- The sets exist for every pair of phases that a named face separates, in both directions.
- Facets before the first group, or after a `g` without a name, are only in the set of the whole surface.
- Words in a group name are joined with underscores.

## Problem

| | |
|---|---|
| Domain | 1.5 × 1.0 × 0.8, 12 × 8 × 6 elements, first corner at (0.03, 0.01, 0.02) |
| Bar | 1.2 × 0.4 × 0.3, turned by 20° about z and 10° about y |
| Material | linear elastic, E = 6.9 × 10¹⁰, ν = 0 |
| Support | no displacement on `held`, by Nitsche's method |
| Load | total force 1000 along the axis of the bar on `loaded`, with `load_area_IQI` |

{doc}`Total force on a face that changes size <../optimization/Total_Force_On_Moving_Face>` explains `load_area_IQI`.

## What the test checks

- The areas of `held` and `loaded` are 0.12, and the area of `sides` is 1.68, to a relative tolerance of 10⁻⁸.
- The strain energy is F² L / (2 E A) = 7.2464 × 10⁻⁵, to a relative tolerance of 10⁻⁶.

The areas are exact because the mesh follows every edge and corner of the bar. At the position of the background mesh that
the example uses, some cells at the corners contain parts of both faces of an edge, but not the edge itself. MORIS separates
the two faces in these cells as well. On one process, the test repeats the checks at five more positions and element sizes of the
background mesh with such cells.

## Run it

```bash
ctest -R Named_CAD_Faces --output-on-failure    # in a build with MORIS_USE_EXAMPLES=ON
```
