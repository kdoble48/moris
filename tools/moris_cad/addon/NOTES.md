# Moris in Blender, controlled by geometry nodes

A Blender add-on, for Blender 5.1 and newer. Loads, supports, material and grid of a part are nodes in its geometry node tree, so
they follow when the shape changes. The button **Solve This Part** runs Moris on that part and shows stress and movement on it.

## Install

```sh
blender -b --python tools/moris_cad/addon/install.py
```

This links the add-on from the checkout into Blender, so that a `git pull` updates it. Moris runs outside Blender, in a Python of its own:

```sh
python3.13 -m venv ~/moris-python
~/moris-python/bin/pip install numpy netCDF4 jsonschema
```

Then choose in Blender under Edit, Preferences, Add-ons, Moris:

| Setting | Value |
|---|---|
| Python | `~/moris-python/bin/python`, or `Scripts\python.exe` on Windows |
| Moris Runs | On This Computer, In Docker, or In Docker inside WSL (for Blender on Windows) |
| Program or Image | How to start Moris, or the Docker image that has it. It has to be a build of `develop` |

## Tutorial

**Help, Moris Tutorial** has two tutorials. They are also in the tab Moris while no part is selected. Each step notices when it is done,
says what to see, and opens the next one.

- **3D Bracket** goes through all of this, in 17 steps from adding the part to comparing two results.
- **2D Plate** has 18 steps about a flat plate: what Solve in 2D does, how small the cells have to be for the stress, what a larger opening
  costs, and the same plate in 3D. It needs no other tutorial before it.

How they work:

- Each has a scene of its own, and they share a workspace, so nothing changes in yours. **Leave Tutorial** goes back, and Help, Moris
  Tutorial goes on where you left it, also after saving and opening the file.
- **Do It for Me** does a step, **Where?** brings its node into view again, and **Skip** and **Back** move between the steps.
- The steps about results are left out if the part was not solved, for example because Moris is not installed yet.
- To add a step, add a `Step` to the steps of a `Course` in `tutorial.py`.

## Use

1. In the 3D view, press N and open the tab **Moris**. **Work in mm** makes one unit one mm.
2. **Add Example Bracket** adds a part that is made of nodes, and **Add Example Plate (2D)** a flat one. **Add Moris Nodes** gives
   your own part the same blocks.
3. Change the values on the blocks. The section below says how to add more.
4. **Solve This Part** runs Moris on the selected part only. The lines above the button say what is held and loaded.
   Blender stays usable, and **Stop** ends the run. So does closing Blender.
5. The result is an object of its own. The settings of the picture are on its blocks, as described below.

## The blocks

All three buttons give the same tree, with one node for each step from top to bottom:

| Block | What it does at first |
|---|---|
| Geometry | Nothing on your own part. It is the place for nodes that change the shape |
| Supports | Holds the side -X. The example is held at its bolt holes |
| Loads | Pushes the side +X down with 1000 N. The plate is pushed at a bolt hole |
| Material, Grid | The Moris nodes of these names |
| Drawing only | Draws supports, loads and cells. It is the Moris node Preview |

Press Tab on Geometry, Supports or Loads to open it, and add nodes from the menu Add, Moris. Tab closes it again. These three belong
to the part, so a change does not reach other parts.

## Flat plates in 2D

**Solve in 2D** on the block Grid is for a flat plate that is loaded in its own plane. It assumes plane stress: the stress is the same
through the thickness. The plate stays a body in Blender, so holes, supports and loads are picked as in 3D.

- The flat faces have to lie in the part's own XY plane. Holes go straight through, and nothing sticks out along Z.
- Supports and loads are on the edge of the plate, such as the wall of a hole, over the whole thickness. Loads act along X and Y.
- Forces, compliance and volume are those of the whole plate.
- The plate cannot bend out of its plane in 2D, and Moris does not see loads that would do that. Turn the switch off for those.

The example plate, 120 x 50 x 6 mm of aluminum with 1,500 N on one bolt hole, on 2 mm cells:

| | Run time | Largest movement | Compliance | Largest stress |
|---|---|---|---|---|
| In 2D | 2.2 s | 0.165 mm | 0.208 J | 79 MPa |
| In 3D | 85 s | 0.165 mm | 0.207 J | 83 MPa |

The largest stress is beside a held hole and keeps growing with smaller cells: 96 MPa on 1 mm cells and 101 MPa on 0.5 mm cells, in 2D.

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
| Drawing only | Draws the edges of the cells and the color bar | None |

Each result has blocks of its own, so the settings of one do not reach another. **Color Bar** and the title are on the modifier.
A result of an older version gets the blocks with the next run, and keeps its settings.

## The nodes

| Node | What it does |
|---|---|
| Support | Holds the picked faces, in the directions you choose |
| Force | A total force in N on the picked faces together |
| Pressure | A pressure in MPa. A positive one pushes into the part |
| Material | Aluminum, steel, titanium, PLA, or your own values |
| Grid | Edge of a grid cell, linear or quadratic elements, and whether a plate is solved in 2D |
| Pick Side | Faces on one side of the part |
| Pick Hole | The wall of a round hole, from its center, axis and radius |
| Pick Box | Faces inside an empty that you move in the 3D view |
| Pick Marked | Faces that you selected in edit mode and marked in the panel |
| Preview | Draws supports in red, loads in orange, and the cells of the grid |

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
| `moris_flat` | integer | 1 to solve a plate in 2D |

`moris_support_number`, `moris_support_count`, `moris_load_count` and `moris_overlap` are only for the checks. Other trees can leave them out.

- `moris_blender/` is the add-on. It uses only what Blender brings along. `read.py` takes the attributes from the evaluated mesh, and
  `setup.py` checks them and writes `design.json` and `part.obj`, like the other areas of `moris_cad`.
- `worker.py` runs in the other Python. It checks that the surface is closed, writes the Moris input with `moris_cad.cases`, compares
  volume and areas in the Moris mesh with the part, runs Moris, and writes the surface of the result.
- In 2D, `part.obj` is the outline of the plate, as lines with the material on their left, and `plate.obj` the body for the check of
  the surface. Moris solves one mm of thickness. The worker turns that into the values and the surface of the whole plate.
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
