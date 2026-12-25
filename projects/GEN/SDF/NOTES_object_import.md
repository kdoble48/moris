# Object import: notes

`sdf::Object` reads the surfaces that are used for `object_file` geometries (mesh generation) and surface mesh geometries.

## What works

- **OBJ, 3D:** faces as `1`, `1/1`, `1//1` or `1/1/1`, negative indices, and polygons with any number of corners, which are
  triangulated even if they are not convex. Any whitespace or line ending, comments, continued lines, vertex colors.
- **OBJ, 2D:** as before, two coordinates per vertex and two vertices per face. The first vertex sets the dimension.
- **STL:** ASCII and binary, detected from the content rather than the first word. Offset and scale are applied.
- Coordinates are read in double precision.
- Coincident vertices are merged: only identical ones for OBJ, within single-precision round-off for STL.
- Facets without area are dropped with a warning. Before, they caused an error.
- Gaps, branches, inconsistent orientations and inward normals cause a warning. `Object::get_import_report()` has the counts.
- Invalid files cause an error that names the file and, for text files, the line.
- Mesh generation accepts `.obj` and `.stl` and applies `InterfaceRefinements` to object files.

## What does not

- Defects are reported, not repaired. Holes are not filled and facets are not flipped.
- Self-intersections, and separate bodies that overlap, are not detected.
- STL files have no units. Use the scale of a surface mesh geometry; `object_file` geometries have no scale tag yet.
- `object_file` geometries only work in 3D, as the distance to a line is not implemented (`Line::get_distance_to_point`).
- During interface refinement, the distance of each node is computed by looping over all facets. This is slow for large
  meshes, for which a bounding volume hierarchy would help.

## Recommendation

Keep. Repairing meshes is better left to the CAD side, where the user can see the result.
