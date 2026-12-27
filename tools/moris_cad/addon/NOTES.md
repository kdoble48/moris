# Moris in Blender, controlled by geometry nodes

A Blender add-on, for Blender 5.1 and newer. Loads, supports, material and grid of a part are nodes in its geometry node tree, so
they follow when the shape changes. A button checks them and writes the design file that the other `moris_cad` tools read.

## Install

```sh
blender -b --python tools/moris_cad/addon/install.py
```

This links the add-on from the checkout into Blender, so that a `git pull` updates it.

## Use

1. In the 3D view, press N and open the tab **Moris**. **Work in mm** makes one unit one mm.
2. **Add Example Bracket** adds a part that is made of nodes. **Add Moris Nodes** gives your own part a tree to start from.
3. Change the nodes. More of them are in the node editor under Add, Moris.
4. **Write Design File** says what is missing, or writes `design.json` and `part.obj`.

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
- The order of the elements is under `options` in the design file. `moris_cad.cases` does not read it there, so pass it on as an option of
  `build_case`.
- The files are next to the .blend file in `moris/<part>/`, or in the temporary folder if it was never saved.
- Coordinates are along the part's own axes, so a part that you move or turn gives the same result.
- What the nodes draw as a preview is an instance, never a part of the mesh. So it cannot get into the analysis.
- `nodes.py` builds the groups with Python. A change to a group needs a higher `VERSION`. Files with the old groups then get the new ones.

## Limits

- One part with one material, linear elasticity. No assemblies.
- The part has to be a closed surface without crossings.
- Scale has to be applied (Ctrl A) if it is not the same in all directions.
