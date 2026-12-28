# Moris in Blender, controlled by geometry nodes

A Blender add-on, for Blender 5.1 and newer. Loads, supports, material and grid of a part are nodes in its geometry node tree, so
they follow when the shape changes. The button **Solve This Part** runs Moris on that part and shows stress and movement on it.
**Optimize** looks for the stiffest shape with a part of the material, and shows every design as soon as Moris has it.

## Install

```sh
blender -b --python tools/moris_cad/addon/install.py
```

This links the add-on from the checkout into Blender, so that a `git pull` updates it. Moris runs outside Blender, in a Python of its own:

```sh
python3.13 -m venv ~/moris-python
~/moris-python/bin/pip install numpy netCDF4 jsonschema
```

For shape optimization, also install `-r tools/moris_cad/run/requirements.txt`. Then choose in Blender under Edit, Preferences, Add-ons, Moris:

| Setting | Value |
|---|---|
| Python | `~/moris-python/bin/python`, or `Scripts\python.exe` on Windows |
| Moris Runs | On This Computer, In Docker, or In Docker inside WSL (for Blender on Windows) |
| Program or Image | How to start Moris, or the Docker image that has it. It has to be a build of `develop` |

## Use

1. In the 3D view, press N and open the tab **Moris**. **Work in mm** makes one unit one mm.
2. **Add Example Bracket** adds a part that is made of nodes. **Add Moris Nodes** gives your own part the same blocks.
3. Change the values on the blocks. The section below says how to add more.
4. **Solve This Part** runs Moris on the selected part only. The lines above the button say what is held and loaded.
   Blender stays usable, and **Stop** ends the run. So does closing Blender.
5. The result is an object of its own. The settings of the picture are on its blocks, as described below.

## The blocks

Both buttons give the same tree, with one node for each step from top to bottom:

| Block | What it does at first |
|---|---|
| Geometry | Nothing on your own part. It is the place for nodes that change the shape |
| Supports | Holds the side -X. The example is held at the two bolt holes in its wall |
| Loads | Pushes the side +X down with 1000 N. In the example, a bolt in the foot does |
| Material, Grid | The Moris nodes of these names |
| Optimize | Only in the example: the material that may stay, and a kept ring around each bolt hole |
| Drawing only | Draws supports, loads and cells. It is the Moris node Preview |

Press Tab on Geometry, Supports, Loads or Optimize to open it, and add nodes from the menu Add, Moris. Tab closes it again. These
belong to the part, so a change does not reach other parts.

## The input deck

Next to each block are the lines of the Moris input deck that it writes. They are written again half a second after a change, by the
same code as for a run. The lines that no block writes, such as the solver, are only in the whole deck, in the Text Editor.

- It goes one way. A change of the text changes nothing, and the next change of the part overwrites it.
- A copy of a part shares its nodes, and so the texts. They are about the copy that is active, or the last one that was. The titles
  name it.
- If the part cannot run, the titles say that the deck is out of date and why.
- **Hide Input Deck** in the tab Moris takes the texts away, for example for a very large part, which Blender has to read each time.

## The blocks of a result

Select a result to see its nodes. Next to each block are the lines of the deck that ask Moris for what it shows, from the last run:

| Block | What it does | Lines of the deck |
|---|---|---|
| Result from Moris | The surface of the part in the output file | The output file and its fields |
| Movement | Exaggerates the movement | The movement along x, y and z |
| Colors | Colors by stress or movement, with the range of the scale | The von Mises stress |
| Totals | Hands the title with the compliance to the color bar | The strain energy and the volume |
| Drawing only | Draws the edges of the cells, the outline of the part and the color bar | None |

Each result has blocks of its own, so the settings of one do not reach another. **Color Bar** and the title are on the modifier.
A result of an older version gets the blocks with the next run, and keeps its settings.

## Shape optimization

The example has a block **Optimize**. For your own part, put a **Moris Optimize** node after Grid. A **Moris Keep** node before it
leaves material around the bolt holes: **Moris Pick Held or Loaded** gives it their faces. **Optimize** in the panel then does the steps
of `moris_cad.run`: it analyses the part, optimizes it, makes a clean solid of the last design, and analyses that one with the same
settings. `run/NOTES.md` explains the method and its limits.

- The object **designs** has all designs. Its modifier **Moris Designs** picks one by number, also while Moris is still running. Switch on
  **Play** to see one per frame of the timeline.
- The new shape is in `moris/<part>/clean/` as STL, OBJ and 3MF. The panel says so if it must not be used, for example because it has not settled.
- About 4 cells are needed across a wall that may change. If the walls are thinner, the add-on says so before it runs anything.
- If the panel calls the shape unfinished because of thin places, try a higher **Perimeter Penalty**, smaller cells or more material.
- Moris has to be a build with its build folder, because the first design is a C++ function. A Docker image from `docker/hot.Dockerfile` has it.

## The nodes

| Node | What it does |
|---|---|
| Support | Holds the picked faces, in the directions you choose |
| Force | A total force in N on the picked faces together |
| Pressure | A pressure in MPa. A positive one pushes into the part |
| Material | Aluminum, steel, titanium, PLA, or your own values |
| Grid | Edge of a grid cell, and linear or quadratic elements |
| Keep | Leaves the material behind the picked faces in an optimization, up to a depth |
| Optimize | How much of the material may stay, the most designs, and the price of free surface |
| Pick Side | Faces on one side of the part |
| Pick Hole | The wall of a round hole, from its center, axis and radius |
| Pick Box | Faces inside an empty that you move in the 3D view |
| Pick Marked | Faces that you selected in edit mode and marked in the panel |
| Pick Held or Loaded | All faces that the nodes before it hold or load |
| Preview | Draws supports in red, loads in orange, and the cells of the grid |
| Designs | Shows one design of an optimization |

Any other node that gives a selection of faces works in place of a Pick node. Each Force and Pressure node is a load of its own, and
all loads act together. A node that picks no face, and a face that two loads or two supports pick, are refused with a message.

## How it works

The nodes write named attributes on the faces, so a tree without our groups can write them too:

| Attribute | Type | Meaning |
|---|---|---|
| `moris_support` | integer | Held directions: 1 for x, 2 for y, 4 for z, added up |
| `moris_load` | integer | Number of the load, 0 for none |
| `moris_load_kind` | integer | 1 for a force, 2 for a pressure |
| `moris_load_value` | vector | Force in N, or the pressure in MPa in the first component |
| `moris_material` | vector | Young's modulus in GPa, Poisson's ratio, density in kg/m³ |
| `moris_cell_size` | float | Edge of a grid cell, in the unit of the scene |
| `moris_order` | integer | 1 for linear, 2 for quadratic |
| `moris_keep` | float | Depth of the material that an optimization leaves behind the face, in the unit of the scene |
| `moris_share` | float | Share of the material that an optimization may leave. 0 is no optimization |
| `moris_designs` | integer | The most designs of an optimization |
| `moris_perimeter_penalty` | float | Price of free surface in an optimization. 0 is the default, 0.5 |

`moris_support_number`, `moris_support_count`, `moris_load_count`, `moris_keep_number`, `moris_keep_count` and `moris_overlap` are only for the checks. Other trees can leave them out.

- `moris_blender/` is the add-on. It uses only what Blender brings along. `read.py` takes the attributes from the evaluated mesh, and
  `setup.py` checks them and writes `design.json` and `part.obj`, like the other areas of `moris_cad`.
- `worker.py` runs in the other Python. It checks that the surface is closed, writes the Moris input with `moris_cad.cases`, compares
  volume and areas in the Moris mesh with the part, runs Moris, and writes the surface of the result.
- `shape.py` follows the optimization of `moris_cad.run` and turns every design into a surface.
- The files of a run are next to the .blend file in `moris/<part>/`, or in the temporary folder if the file was never saved.
- Coordinates are along the part's own axes, so a part that you move or turn gives the same result.
- The legend lies flat in the corner. In the 3D view, `legend.py` draws it over the view, for the active result, and in the colors that
  the view transform makes of the scale. In a render, the block Drawing only pins it to the corner of the picture of the active camera. A
  viewport render has none.
- What the nodes draw as a preview is an instance, never a part of the mesh. So it cannot get into the analysis.
- `outcome.py` puts the blocks of a result together. They tell each other their values with attributes on the mesh, so only the geometry
  and the title are linked.
- `nodes.py` builds the groups with Python. A change to a group needs a higher `VERSION`. Files with the old groups then get the new ones.

## Limits

- One part with one material, linear elasticity. No assemblies.
- The part has to be a closed surface without crossings. A message says what is wrong with it.
- Scale has to be applied (Ctrl A) if it is not the same in all directions.
- The stress is an average over each element, so it is a little below the peak at a hole.
