# A finished part

A real part needs both kinds of surface: exact CAD where it is bolted, bored or loaded, and a free shape
in between. Here MORIS keeps the first and designs the second.

```{figure} img/part3d.webp
:alt: Animation of a solid block that loses material until a smooth web connects a wall plate, a pipe ring and a load block.

46 designs. The wall plate, the ring around the pipe and the load block are CAD shapes and never move.
```

## The numbers

| | Solid block | Finished part |
|---|---|---|
| Material | 100 % | 50 % |
| Compliance | 6.03 J | 9.82 J (1.63 × solid) |

Compliance is load times deflection of the whole part, so lower is stiffer. The part is 2 m long, made of
aluminium (69 GPa), clamped at the wall and carries 72 kN downwards on the end face of the block. Both
values come from the finer of the two grids below.

The run is a demonstration, not a converged optimum. It stopped after a fixed number of steps.

## How it was made

Only half of the part is modelled, because it is symmetric.

| Stage | Grid | Filter radius | Designs |
|---|---|---|---|
| Find the layout | 24 × 12 × 3 | 2 cells | 29 |
| Finish the surface | 48 × 24 × 6 | 3 cells | 17 |

The second stage starts from the web of the first. It made the design 7 % stiffer at about the same volume,
both measured on the finer grid. The compliance in the animation rises where the stages meet,
because the coarse grid makes the same part look stiffer than it is.

## The recipe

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

The 2D version is a complete example with a test: `LevelSet_CAD_Design`, from
[pull request 118](https://github.com/kdoble48/moris/pull/118).

## Bolted bracket

The same recipe on a more practical part: a wall bracket for four M12 bolts and a 25 mm pin that carries
10 kN downwards. The bolt pads and the lug (orange) stay CAD. MORIS also keeps room for a socket in front of
each bolt and for the fork that hangs on the pin.

```{figure} img/bolted_bracket.webp
:alt: Four optimized brackets on a wall plate, each with four bolts and a pin.

Feasibility runs, stopped after 20 to 43 steps. The shapes are still changing.
```

| Material limit | Steps | Mass | Compliance |
|---|---|---|---|
| Solid block | – | 3.98 kg | 0.16 J |
| 35 % | 20 | 1.39 kg | 0.31 J (1.9 × solid) |
| 25 % | 22 | 0.97 kg | 0.44 J (2.7 × solid) |
| 25 %, other starting holes | 43 | 0.98 kg | 0.43 J (2.7 × solid) |
| 15 % | 22 | 0.60 kg | 0.82 J (5.1 × solid) |

The bolt pads are held rigidly at the wall. Preload, slip, contact and bolt stretch are left out, and
there is only one load case. Don't use these shapes as a finished bracket.
