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
2. **Add Example Bracket** adds a part that is made of nodes. **Add Moris Nodes** gives your own part a tree to start from.
3. Change the nodes. More of them are in the node editor under Add, Moris.
4. **Solve This Part** runs Moris on the selected part only. The lines above the button say what is held and loaded.
   Blender stays usable, and **Stop** ends the run. So does closing Blender.
5. The result is an object of its own. Its modifier **Moris Result** has the settings of the picture.

## Shape optimization

Put a **Moris Optimize** node into the tree, and a **Moris Keep** node for each bolt hole. The example has them. **Optimize** in the panel
then does the steps of `moris_cad.run`: it analyses the part, optimizes it, makes a clean solid of the last design, and analyses that one
with the same settings. `run/NOTES.md` explains the method and its limits.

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
| Preview | Draws supports in red, loads in orange, and the cells of the grid |
| Result | Colors a result by stress or movement, exaggerates the movement, draws the cells, the outline of the part and a legend |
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
  the view transform makes of the scale. In a render, the node Result pins it to the corner of the picture of the active camera. A
  viewport render has none.
- What the nodes draw as a preview is an instance, never a part of the mesh. So it cannot get into the analysis.
- `nodes.py` builds the groups with Python. A change to a group needs a higher `VERSION`. Files with the old groups then get the new ones.

## Limits

- One part with one material, linear elasticity. No assemblies.
- The part has to be a closed surface without crossings. A message says what is wrong with it.
- Scale has to be applied (Ctrl A) if it is not the same in all directions.
- The stress is an average over each element, so it is a little below the peak at a hole.
