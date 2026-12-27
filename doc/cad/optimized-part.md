# Fixed CAD shapes and a free boundary

A real part needs both kinds of surface: exact CAD where it is bolted, bored or loaded, and a free shape
in between. MORIS can keep the first exactly and optimize the second. Use this for brackets, mounts and housings whose
interfaces are given, but whose shape between them is open. This page shows a pipe bracket and a bolted bracket, and the
steps to set up your own.

```{figure} img/part3d.webp
:alt: Animation of a solid block that loses material until a smooth web connects a wall plate, a pipe ring and a load block.

A pipe bracket over 46 designs. The wall plate, the ring around the pipe and the load block are CAD shapes and never move.
```

## Pipe bracket

| | Solid block | Optimized part |
|---|---|---|
| Material | 100 % | 50 % |
| Compliance | 6.03 J | 9.82 J (1.63 × solid) |

Compliance is load times deflection of the whole part, so lower is stiffer. The part is 2 m long, made of
aluminium (69 GPa), clamped at the wall and carries 72 kN downwards on the end face of the block. Both
values come from the finer of the two grids below.

The run stopped after a fixed number of steps, so the shape is not a converged optimum.

### Two grids

Only half of the part is modelled, because it is symmetric. Run times are for one core.

| Stage | Grid | Filter radius | Designs | Run time |
|---|---|---|---|---|
| Find the layout | 24 × 12 × 3 cells | 2 cells | 29 | 15 min |
| Finish the surface | 48 × 24 × 6 cells | 3 cells | 17 | 20 min |

The second stage starts from the web of the first. It makes the design 7 % stiffer at about the same volume,
both measured on the finer grid. The compliance in the animation rises where the stages meet,
because the coarse grid makes the same part look stiffer than it is.

## Set up your own part

1. **Give each CAD feature its own geometry** with exact edges:

   ```cpp
   aParameterLists( GEN::GEOMETRIES ).add_parameter_list(
           prm::create_level_set_geometry_parameter_list( gen::Field_Type::BOX ) );
   aParameterLists.set( "name", "block" );
   aParameterLists.set( "center_x", 2.29 );    // also center_y, center_z and the sizes
   aParameterLists.set( "crisp_edges", true );
   ```

2. **Add the free shape last**, as a separate B-spline level set, and smooth only that one:

   ```cpp
   aParameterLists.set( "name", "web" );
   aParameterLists.set( "discretization_mesh_index", 0 );
   aParameterLists.set( "adv_filter_radius", 0.125 );    // three cells of the finer grid
   ```

3. **Join them in the phase table**, so that the optimizer can neither fill the pipe nor remove the block.
4. **Start with holes that are larger than the filter radius.** Smaller ones are smoothed away, and the
   optimizer then has no surface to move.

:::{warning}
Never combine a CAD shape and the free shape into one field. An interpolated field has no exact edges, and
the filter would round them.
:::

Two complete input decks to start from are
{doc}`LevelSet_CAD_Design </examples/exa/optimization/LevelSet_CAD_Design>` and
{doc}`Crisp_Pocket_Free_Boundary </examples/exa/optimization/Crisp_Pocket_Free_Boundary>`.

## Start from a whole CAD part

A part that is already drawn can be the starting shape itself, with a layer of material kept around its bolt holes and
loaded faces. This needs no compiled functions:

```cpp
// distance to two faces of the part, minus 5 mm: negative in the layer that has to stay
aParameterLists( GEN::PROPERTIES ).add_parameter_list( gen::Field_Type::SIGNED_DISTANCE_OBJECT );
aParameterLists.set( "name", "pads" );
aParameterLists.set( "sdf_object_path", "bracket.obj" );
aParameterLists.set( "sdf_faces", "bolt_1", "load_face" );
aParameterLists.set( "sdf_shift", -5.0 );

// the design starts as the part, and its variables inside of the pads never change
aParameterLists( GEN::GEOMETRIES ).add_parameter_list(
        prm::create_level_set_geometry_parameter_list( gen::Field_Type::SIGNED_DISTANCE_OBJECT ) );
aParameterLists.set( "name", "shape" );
aParameterLists.set( "sdf_object_path", "bracket.obj" );
aParameterLists.set( "sdf_band", 3.0 );
aParameterLists.set( "discretization_mesh_index", 0 );
aParameterLists.set( "discretization_lower_bound", -3.0 );
aParameterLists.set( "discretization_upper_bound", 3.0 );
aParameterLists.set( "fixed_inside", "pads" );
aParameterLists.set( "fixed_value", -3.0 );
```

- `sdf_faces` takes the names of the CAD faces, which are the groups of the OBJ file. The distance to them is positive on
  both sides, so that a negative `sdf_shift` makes a layer of this thickness.
- `sdf_band` limits the values of the starting field, so that surfaces can appear anywhere in the part within a few steps.
- `fixed_inside` names the geometry or property whose negative side keeps `fixed_value`. The sign of a distance is
  negative inside the part, so a negative value is material here.

Layers of different thickness are one property each, joined by a `COMBINED_FIELDS` property.

## Bolted bracket

The same setup on a more practical part: a wall bracket for four M12 bolts and a 25 mm pin that carries
10 kN downwards. The bolt pads and the lug (orange) are fixed CAD shapes. MORIS also keeps room for a socket in front of
each bolt and for the fork that hangs on the pin.

```{figure} img/bolted_bracket.webp
:alt: Three optimized brackets on a wall plate, each with four bolts and a pin, and one of them seen from below.

Three material limits after 60 steps. The wall, bolts and pin are drawn in; they are not part of the model.
```

| Material limit | Mass | Compliance | Same shape, grid twice as fine |
|---|---|---|---|
| Solid block | 3.98 kg | 0.161 J | 0.179 J |
| 35 % | 1.39 kg | 0.30 J (1.8 × solid) | 0.33 J |
| 25 % | 1.00 kg | 0.40 J (2.5 × solid) | 0.45 J |
| 15 % | 0.60 kg | 0.73 J (4.5 × solid) | 0.84 J |

A design takes 34 to 37 min on one core. Compliance changed by less than 0.5 % over the last 10 steps. On the finer grid every value is 10 to 16 %
higher, so the grid still matters, but the order of the designs stays the same. The surfaces are still bumpy, and
the picture shows a few loose specks of material.

### What the model leaves out

These shapes are not ready to build. The bolt pads are held rigidly at the wall: preload, slip, prying,
wall contact and bolt stretch are left out. The only load is 10 kN straight down, and strength was not a
design limit.
