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
| Supports | Holds the side -X. The example is held at its bolt holes |
| Loads | Pushes the side +X down with 1000 N |
| Material, Grid | The Moris nodes of these names |
| Drawing only | Draws supports, loads and cells. It is the Moris node Preview |

Press Tab on Geometry, Supports or Loads to open it, and add nodes from the menu Add, Moris. Tab closes it again. These three belong
to the part, so a change does not reach other parts.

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
| Load | Draws the result at a share of the load. The buttons for the animation move it | The loads |
| Movement | Exaggerates the movement | The movement along x, y and z |
| Colors | Colors by stress or movement, with the range of the scale | The von Mises stress |
| Totals | Hands the title with the compliance to the color bar | The strain energy and the volume |
| Drawing only | Draws the edges of the cells and the color bar | None |

Each result has blocks of its own, so the settings of one do not reach another. **Color Bar** and the title are on the modifier.
A result of an older version gets the blocks with the next run, and keeps its settings.

## Animation

The tab Moris offers four animations for a result, and names the result. A click puts the nodes of the animation into the column,
selects them, sets the keyframes over the frames of the scene, and plays it. Moris does not run again. One is on at a time.

| Animation | What moves | Block |
|---|---|---|
| Load Build-Up | The load goes from zero to full and back. The analysis is linear, so at half the load all is half as large | Load |
| Design Iterations | The designs of an optimization, one after the other, with volume, compliance and stress of each | Design |
| Hot Spots | The places with the largest stress get their color first, and then more and more of the part | Hot spots |
| Turntable | The part turns once about its middle | Turntable |

- **Design Iterations** is only offered if the run left designs: a file `designs/designs.json` in the folder of the run, next to one
  `.npz` for each design with the arrays of a result. `designs.py` describes it. All designs share one color scale.
- If **Exaggerate** is 0, Load Build-Up sets it so that the movement can be seen. The legend says how much.
- **Save Clip** writes a square MP4 next to the files of the run, seen from the direction of the 3D view. A second
  Blender without a window renders it, so you can go on working, and open another file. **Stop** ends it and keeps an earlier clip.
- The keyframes are on an input of the block, so you can move them. After a change of the length of the scene, click the animation again.
- **Remove Animation** takes the nodes and keyframes away and puts the settings back, except those that you changed meanwhile.
- If the block Load is missing, Load Build-Up builds all blocks of the result again, without nodes that you added. A new run never
  does that.
- To add an animation, write a node group in `nodes.py`, give it a place in `BLOCKS` of `outcome.py`, and add a `Package`.

## The nodes

| Node | What it does |
|---|---|
| Support | Holds the picked faces, in the directions you choose |
| Force | A total force in N on the picked faces together |
| Pressure | A pressure in MPa. A positive one pushes into the part |
| Material | Aluminum, steel, titanium, PLA, or your own values |
| Grid | Edge of a grid cell, and linear or quadratic elements |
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

`moris_support_number`, `moris_support_count`, `moris_load_count` and `moris_overlap` are only for the checks. Other trees can leave them out.

- `moris_blender/` is the add-on. It uses only what Blender brings along. `read.py` takes the attributes from the evaluated mesh, and
  `setup.py` checks them and writes `design.json` and `part.obj`, like the other areas of `moris_cad`.
- `worker.py` runs in the other Python. It checks that the surface is closed, writes the Moris input with `moris_cad.cases`, compares
  volume and areas in the Moris mesh with the part, runs Moris, and writes the surface of the result.
- The files of a run are next to the .blend file in `moris/<part>/`, or in the temporary folder if the file was never saved.
- Coordinates are along the part's own axes, so a part that you move or turn gives the same result.
- The legend lies flat in the corner. In the 3D view, `legend.py` draws it over the view, for the active result, and in the colors that
  the view transform makes of the scale. In a render, the block Drawing only pins it to the corner of the picture of the active camera. A
  viewport render has none.
- What the nodes draw as a preview is an instance, never a part of the mesh. So it cannot get into the analysis.
- `outcome.py` puts the blocks of a result together. They tell each other their values with attributes on the mesh, so only the geometry
  and the title are linked.
- `clip.py` renders a clip in a second Blender, from a copy of the result and all that it needs. In the Blender with the window, a render
  crashed now and then, probably because the color bar and the window drew text at the same time.
- `nodes.py` builds the groups with Python. A change to a group needs a higher `VERSION`. Files with the old groups then get the new ones.

## Limits

- One part with one material, linear elasticity. No assemblies.
- The part has to be a closed surface without crossings. A message says what is wrong with it.
- Scale has to be applied (Ctrl A) if it is not the same in all directions.
- The stress is an average over each element, so it is a little below the peak at a hole.
