# Planetary gear

| | |
|---|---|
| Gears | Sun 21, three planets with 39, ring 99 teeth; module 10 mm, 20° pressure angle |
| Material | Steel, 206 GPa, Poisson ratio 0.3 |
| Load | Sun twisted by 0.001 rad (0.057°), ring held, planets free to turn on their pins |
| Model | 2D plane strain, no friction, no oil film; forces per mm of gear width |

The tooth counts are those of a 750 kW wind turbine gearbox, but with straight instead of helical teeth.

## Over one full turn

**Needs PR 127.**

```{figure} img/gear-forces-over-turn.webp
:alt: Sun torque and the force on each tooth over 360 degrees of sun rotation.

One continuous run through 241 positions.
```

The sun torque swings between 206 and 286 kN mm per mm of width, 249 on average. It is high while two tooth pairs share
the load and low while one pair carries it alone, because the twist is held constant. The cells are 2.5 mm, so read the pattern here and not
the small wiggles or any stress.

## Tooth forces against regular finite elements

**Needs PR 128.**

```{figure} img/gear-forces-against-calculix.webp
:alt: Force on two sun teeth over one tooth cycle, MORIS against CalculiX.

One tooth hands the load to the next. CalculiX uses a mesh that follows the teeth, and 0.15 mm elements at the surface.
```

## Stress over one tooth cycle

**Needs PR 127.**

```{figure} img/gear-stress-finer-cells.webp
:alt: Contact pressure and root stress against contact position for three cell sizes.

Smaller cells remove the scatter. Use the 0.6 mm values.
```

With 0.6 mm cells, the contact pressure peaks at about 1177 MPa where contact starts low on
the sun tooth, and again at about 1155 MPa near the pitch point. The highest von Mises stress at the tooth root is about
260 MPa. Neither is read directly from this mesh. The pressure is the Hertz formula and the root stress is a separate fine model of
the sun, both loaded with the tooth forces from MORIS.

## Contact pressure

**Needs PR 128.**

```{figure} img/gear-pressure-hertz.webp
:alt: Contact pressure across the contact for the sun and ring side, against the Hertz curve.

With 0.04 mm cells, MORIS resolves the pressure itself.
```

## Small cells only where the teeth touch

**Needs PR 128.**

```{figure} img/gear-stress-and-mesh.webp
:alt: Mesh and von Mises stress around a tooth contact, and an enlarged view.

Each cell shows one average stress per gear.
```

When the contact runs onto the sharp tip of a tooth, the stress peak at the tip keeps rising as the cells shrink. Do not read
that peak as a final value.

| One planet, 28 positions | Unknowns | Run time | Sun tooth force |
|---|---|---|---|
| 1.25 mm cells everywhere | 115,888 | 13.6 min | reference |
| Small cells placed by hand | 49,204 | 11.3 min | within 0.7 % |
| Small cells placed from a coarse solve | 50,556 | 11.4 min | within 0.3 % ¹ |

```{figure} img/gear-zones.webp
:alt: Tooth forces with refined cells against uniform cells, and the difference in percent.

The exceptions are two lightly loaded teeth: a ring tooth that starts to touch, and a sun tooth that lets go.
```

¹ Except +1.3 % on the sun tooth that lets go, which then carries only 29 N/mm. One ring tooth is up to 2.7 % off, because the coarse
solve missed its first light contact.

Fewer than half the unknowns save only 16 % of the time. Setting up the matrix takes most of a contact run, and it barely
shrinks, because the cut cells and contact points stay the same:

| Part of the run | 1.25 mm everywhere | Placed from a coarse solve |
|---|---|---|
| Setting up the matrix | 7.7 min | 7.5 min |
| Linear solve | 2.2 min | 1.0 min |
| Contact search | 1.5 min | 1.1 min |
| Whole run | 13.6 min | 11.4 min |

The real gain is the cell size. Cells of 0.04 mm at the contact need only 60,442 unknowns this way.

The refined region has to reach about one tooth thickness (16 mm) around the contact. With 1.5 mm it was too stiff.
