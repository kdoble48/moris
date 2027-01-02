# Crisp edges in immersed meshes

## What it does

The integration mesh cuts each edge of a tetrahedron at most once per geometry. A sharp edge that runs through a
tetrahedron is therefore cut off, and the rims of holes and cones look chipped. With `crisp_edges`, the mesh is first
cut along helper surfaces that contain the sharp edges, called creases. After that, every sharp edge follows edges
of the mesh, so the cut along the surface does not have to turn a corner inside a tetrahedron.

![Cone before and after](images/crisp_cone.png)

A crease only splits cells. Phases, side sets and geometry numbers stay the same.

A surface mesh can also give every named group of its facets a side set of its own, see `named_faces` in the example
`Named_CAD_Faces`. With crisp edges, these sets end exactly at the borders of the faces, also where a border with straight
sides runs across a flat side of the shape without a sharp edge. Round borders are cut off a little, see [Limits](#limits).

![Named face on a flat side before and after its border is cut](images/named_face_border.png)

## How to switch it on

| Input | Setting |
|---|---|
| Level-set geometry with a `BOX`, `CYLINDER` or `CONE` field, or `SCALED_FIELD` and `COMBINED_FIELDS` of them | `crisp_edges` = true |
| `SURFACE_MESH` geometry | `crisp_edges` = true, and `crisp_edge_angle`, the smallest angle in degrees between two facets at a sharp edge (default 40) |
| Mesh generation file, `pre_defined` or `object_file` | `<CrispEdges>true</CrispEdges>` in the `<Geometry>` |

The default is off, and meshes without `crisp_edges` do not change.

```xml
<Geometry field_type="pre_defined" geom="cone">
    <Point>0.0,0.0,0.0</Point>
    <Axis>0.3,0.2,1.0</Axis>
    <Radius>0.6</Radius>
    <Height>1.3</Height>
    <TopRadius>0.2</TopRadius>
    <CrispEdges>true</CrispEdges>
</Geometry>
```

An `object_file` (OBJ or STL) with `CrispEdges` is cut with the surface mesh itself instead of an interpolated distance field, so
`SdfShift` cannot be used with it.

## Crisp shapes and free shapes in one optimization

Use two geometries: the CAD shape with `crisp_edges`, and the free boundary as a B-spline level set without it. The
example `Crisp_Pocket_Free_Boundary` does this. Do not combine both into one field, because an interpolated field has
no exact edges.

![Plate with a crisp pocket and a free boundary after 25 iterations](images/crisp_optimized.png)

Position, axis and size of the CAD shape can be design variables. A surface mesh can be crisp and can be moved by constant
shape variables such as `translation_x`. If its shape or lattice has design variables, Moris stops with an error, because
nodes on its sharp edges have no shape derivatives and the gradients would be wrong.

## How it works

- The field of each shape knows its faces. Where the active faces f_i and f_j change next to the surface, the crease
  is f_i - f_j = 0. It is an exact field with derivatives, so the vertices on it move correctly with the design.
- If one face is much steeper than the other, for example because its field is scaled, f_i - f_j = 0 is almost parallel to the
  steeper face and would leave very thin cells. Both faces are then scaled to about the same slope, which puts the crease
  between them. The sharp edge stays where it is.
- For a surface mesh, the crease is the difference of the two facet planes at the closest sharp edge, blended where the
  closest edge changes.
- With `named_faces`, the border between two named faces on a flat or smooth side also gets a crease, perpendicular to the
  side. It is divided where the border turns by more than `crisp_edge_angle`, so the corners of a named face stay in the mesh.
- A crease is only cut in the background cells that its sharp edge passes through. For a surface mesh, these are also the
  cells within one cell size of the edge that both of its faces reach into. An edge on a grid plane counts for the cells on
  both sides. In the cells around them, only the edges they share with those cells are cut, so that the mesh stays conforming.
  This also works across processors.
- For a level set, Moris computes the corners of every face of the surface inside a cell: where the surface meets the sides of
  the cell, and where faces meet. So it also finds a tip that only just reaches into a cell. If two faces are on the surface
  in the same cell, the crease between them is cut there.

## Limits

- Curved faces and rims are still made of flat facets. Their error is proportional to the square of the cell size.
- For a level set, the corners of its faces are found with Newton's method, which starts in the middle of each quarter of a cell
  (each eighth in 2D). This is exact for flat faces. A curved face that bends more than that inside a cell can be missed.
- For a surface mesh, walls thinner than one cell are not exact: a plate of 0.1 in cells of 0.125 had a face that was 2 to 3.7%
  off at 7 of 18 grid positions.
- The tip of a cone from a surface mesh is not resolved.
- A round border between two named faces on a flat side, such as a washer seat, turns by less than `crisp_edge_angle` at every
  point. It is one crease and is cut off a little in every cell. On a side of 1.0 × 0.4 with circles of 24 sides, the area is
  too small by:

  | Radius of the circle | Cells of 0.083 | Cells of 0.05 |
  |---|---|---|
  | 0.09 | 0.6 to 1.3% | 0.2 to 0.6% |
  | 0.035 | 7 to 10% | up to 4.6% |

  So use cells that are smaller than the radius. Where the area has to be exact, set `crisp_edge_angle` below the angle between
  two sides of the circle: with 24 sides (15° each), 14 makes the larger circle exact, for about twice the run time. Many
  creases in one cell are not usable: a circle of 64 sides with an angle of 5 took more than 200 s or stopped with an error.
- All cut cells must be on one refinement level. Where a sharp edge reaches into a coarser cell, it is cut off there, and
  a warning says so.
- The mesh has more elements: about 6% to 40% more in the parts below. Many sharp edges in very few cells give many more.
- Fields with a blend radius have no sharp edges.

## What was checked

| Part | Volume error before | With crisp edges |
|---|---|---|
| Tilted cone, 24 cells per side | 1.96% | 0.15% |
| Bracket from an OBJ file | 0.87% | 0.02% |
| Plate with 8 holes from an OBJ file | 0.59% | 0.02% |

- Another 35 parts, mostly imported from OBJ files, are all within 0.17% of the exact volume.
- 48 runs of five parts with shifted grids: no open facets and no inverted tetrahedra.
- The cone and the bracket have the same volume on one and two processors.
- Shapes with flat faces have the exact volume (unit tests). This was also checked for 290 random shapes: tilted
  boxes and wedges, walls down to 0.15 cells, and plates with small ribs, pins and ridges. In 2D, 3000 triangles were checked.
  The cut surface has no gaps.
- 400 upright boxes and 200 pairs of them, joined or cut from each other, had sides on grid planes, or 1e-3 to 1e-17 of the grid
  size away from them. The volume is exact to 1e-7 of the grid. For 5 of the pairs, Moris stops with an error, because every vertex
  of a background cell lies on the surface.
- 48 upright boxes from OBJ files, with sides on grid planes or 1e-4 to 1e-16 of the grid size away from them, are exact to 1e-7.
- 26 boxes with a small side on a grid plane, away from all corners of cells, have the exact surface area.
- The derivatives of strain energy and volume match central finite differences to about 7 digits, for all variables of a
  crisp pocket and for control values of the free boundary that it cuts through.
- MMA ran for 25 iterations with a crisp pocket and a free boundary. The pocket stayed round and sharp.
- A 3D part with a crisp wall plate and load block, a ring, and a filtered free web (`adv_filter_radius`) was optimized on two
  grids. The volume of the load block is exact in the designs that were measured.

![Optimized 3D part with crisp and free surfaces](images/crisp_optimized_3d.png)

## Derivatives where geometries cross

The check of the derivatives also found an error that existed without crisp edges. A vertex where two geometries cross lies
on an edge whose ends are themselves on a geometry. When those ends move with the design, field values interpolated at
them change as well, and `Intersection_Node_Linear` left this out. The derivatives of the two criteria were off by up to
0.1% in this case. They now match.

A vertex on a sharp edge touches two faces. Its derivatives with respect to the coordinates and to the design variables have to come
from the same face. Before, the first ones were a difference across the edge, and for a box the second ones could mix two faces as
well. In a crank arm with 12 dimensions built from sloped planes and cylinders, the derivatives of the mass were off by up to 3% and
those of the compliance by up to 6%. They now match finite differences to 1e-4 or better, and to 2e-4 for the hub radius (a one-sided
difference, because the mesh topology changes on the other side of the step). A tilted box with 10 dimensions was off by up to 18% in
strain energy and is now within 5e-5 of the largest derivative.

A vertex on a sharp edge moves with all faces that the surface follows there, not only with the two between which its edge was cut.
This matters where two sharp edges run through one cell. In a box with a pocket and walls of the same thickness, the planes between
the sides of the box are also the planes between the sides of the pocket. A vertex on the edge of the box then moved with the pocket,
and the derivatives of the surface area were off by 4.2% on 5 cells per side and by 2.6% on 7. They are now exact. The same holds for
a box whose edges lie on grid lines: the derivatives of its volume were off by 17%. A vertex cannot follow more than three faces. It
first stays on the sides of the mesh, then on the geometries that were cut before.

One case is not solved: a shape made of six sloped planes still had errors of up to 0.4% in volume and 0.85% in strain energy at some
positions of the grid, and none at others. The cause is not known.
