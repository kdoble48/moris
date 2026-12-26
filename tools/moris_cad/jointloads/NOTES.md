# Joint loads

Reads the force and moment at each joint of a part from a Moris result and writes them to one
file per load case. The file is the handoff from Moris to a hand-calculation tool that checks
bolts, pins and lugs: it holds what such a check needs, in SI units, with the checks that were
made on the numbers and a fingerprint of the run they came from.

```sh
pip install -r tools/moris_cad/jointloads/requirements.txt
export PYTHONPATH=tools
python -m moris_cad.jointloads export joints.json --result run/part.exo --output joint_loads.json \
    --run-json run/run.json --moris-log run/log --moris-input run/part.cpp
python -m moris_cad.jointloads check joint_loads.json --tolerance 0.001   # without the result
python -m moris_cad.jointloads table joint_loads.json
python -m pytest --import-mode=importlib tools/moris_cad/jointloads
```

The exit code is 0 if every check passed, 1 if one failed (the file is still written, with
`"status": "failed"`), and 2 for an error. `check` reads only the file: schema, status, joint
names, the values worked out from force, moment and axis, the applied loads and the balance. Give
it your own `--tolerance` when you did not write the file; otherwise it uses the limit written in
the file. It reports which limit it used and repeats the file's warnings. Agents get the same three functions through `TOOLS`
in `tools.py`. The schemas are `schemas/joints.schema.json` (what goes in) and
`schemas/joint_loads.schema.json` (what comes out). `examples/` holds both files for the lug
bracket.

## The joints file

It says what the result cannot: units, material, symmetry planes, and where each joint is.

```json
{
 "schema": "moris-joints/1",
 "name": "lug_bracket",
 "load_case": "10 kN down on the pin, 240 mm from the wall",
 "model_units": {"length_m": 0.1, "force_N": 1.0},
 "material": {"youngs_modulus_Pa": 69e9, "poisson_ratio": 0.33, "density_kg_m3": 2700},
 "blocks": ["*_p1"],
 "symmetry": [{"point": [0, 0, 0.5], "normal": [0, 0, 1]}],
 "joints": [
  {"name": "pin", "kind": "pin", "position": [2.4, 0.6667, 0.5], "axis": [0, 0, 1],
   "applied_force_N": [0, -10000, 0],
   "region": {"type": "box", "min": [1.6667, null, null], "max": [null, null, null], "fade": 0.3333}}
 ]
}
```

- Positions, regions and sizes are in model units, the units of the mesh. `model_units` says how
  many metres and newtons one unit is. The material is in SI units and is converted.
- `position` is the point the moment is taken about. `axis` is the direction of the fastener;
  point it from the surface the part is mounted on into the part.
- `region` is the piece of the part that a free-body drawing would cut off around the joint. It
  must hold every face that this joint loads, and no face that another joint or load acts on.
- `applied_force_N` is the load that was meant to act on the whole part at a joint. It is
  compared with what the result gives (limit `applied_load_tolerance`, 1 % unless set).
- `tolerance` is the balance limit, 0.001 (0.1 %) unless set.
- 2D results take `thickness` (model units) and `plane` (`stress` or `strain`).

### Regions

A region has a weight of 1 inside and falls to 0 over the distance `fade`, which is the
thickness of the cut.

| type | keys | use |
|---|---|---|
| `box` | `min`, `max`, `fade` (one value, or one per axis) | Flat cuts along the axes. A side that is `null` is open: no cut there. The most exact. |
| `half_space` | `point`, `normal`, `fade` | Everything behind one plane at any angle. |
| `cylinder` | `point`, `axis`, `radius`, `fade`, optional `extent` | Around a bolt or pin. |
| `sphere` | `center`, `radius`, `fade` | Around a point. |

The round shapes and the half space also take `margin`, a distance added around the shape before
the fade starts.

How to place a region:

- Put the cuts through plain material, away from holes and edges, and make the fade a few cells
  thick. On the lug bracket, flat cuts balance to 0.01 % on 4.2 mm cells; a cylinder around each
  bolt pad was 0.3 to 0.9 % off on 8.3 mm cells.
- The weight must be 1 on every cell that touches the joint's face. Start the fade at least one
  cell away from that face (`margin` does this for the round shapes).
- Keep the region off a symmetry plane unless the joint lies on that plane. A region that touches
  the plane adds the force that the plane carries to the joint's force across the plane. On the
  lug bracket this hid a 2.2 kN side force on each bolt: the shear read 2.5 kN instead of 3.3 kN,
  and the balance looked better. So this fails the `regions` check. A joint can accept it with
  `"allow_symmetry_contact": true`; the file then carries a warning.

## The joint loads file

For the whole part, mirror images at symmetry planes included:

- `joints`: for each joint its position (m), `force_N` and `moment_Nm` of the joint on the part,
  the moment taken about the joint's position, and for a joint with an axis `tension_N`,
  `shear_N`, `torsion_Nm` and `bending_Nm`. `tension_N` is positive when the joint pulls the part
  toward the surface it is mounted on, and negative when that surface pushes on the part.
- `balance`: the sum of all joint forces and moments, which is zero for a part in equilibrium,
  as a share of the load passing through the part (half the sum of the force sizes; moments the
  same way about the middle of the joints). A part with no load passing through it fails.
- `applied_loads`: each load that was meant to act, beside the force the result gives.
- `part`: volume, mass, center of mass and strain energy of the whole part.
- `checks` and `status`: `regions`, `balance`, one `applied_load` per load, and `run` if a
  `run.json` was given. `status` is `ok` only if all pass. A reader must refuse any other file.
- `fingerprint`: name, size and SHA-256 of the result files, the joints file and the Moris input;
  the iteration; the Moris version and run time (from `--moris-log`); the run status (from
  `--run-json`); the grid (nodes, elements, cell size); Moris's own global values; the material
  and units used. A reader can tell from it whether the loads still belong to the inputs it has.

## How the forces are found

No face is searched for in the cut mesh. For a part in equilibrium and a weight `w` that is 1 on
the faces of one joint and 0 on every other loaded face, the force of that joint on the part is
the integral of `stress . grad(w)` over the part, and the moment about a point is the integral of
`r x (stress . grad(w))`. This is the free-body cut of a hand calculation, with a cut of some
thickness in place of a sharp one.

The stress comes from the displacements in the result and the material in the joints file
(linear elastic, isotropic). Moris writes each cut grid cell as many small tetrahedra or
triangles, which only sample its solution. Reading each one by itself gives a strain energy
about 2 % high on the lug bracket. So the tool finds the grid from the whole cells in the result
(or from `grid` in the joints file), rebuilds the displacement of each cut cell from its nodes,
checks that it matches them, and takes the stress from that. The strain energy then equals the
value Moris reports to 12 digits. A cell that does not fit, such as one holding two separate
pieces of material, is read element by element and counted in a warning.

The forces of different regions do not add up to exactly zero, because Moris stabilizes cut
cells with extra terms that the stress does not show. Cuts through plain material see little of
this. The `balance` check measures it for every file.

## Measured on the lug bracket

Solid lug bracket with four M12 bolts, 10 kN down on the pin 240 mm from the wall, aluminium,
half model. Moris at 8c1d9c0.

| | 8.3 mm cells | 4.2 mm cells |
|---|---|---|
| Moris run | 42 s on 1 core | 92 s on 2 cores |
| reading the joint loads | 3 s | 10 s |
| pull on each upper bolt | 12.26 kN | 12.24 kN |
| push on each lower bolt pad | 12.26 kN | 12.24 kN |
| shear on each bolt (up, sideways) | 2.50 kN, 2.19 kN | 2.50 kN, 2.18 kN |
| moment each pad carries about the wall's z axis | 27.0 N m | 28.4 N m |
| force at the pin | 9.965 kN | 9.995 kN |
| balance: force, moment | 0.12 %, 0.28 % (fails the 0.1 % limit) | 0.006 %, 0.009 % (passes) |
| strain energy | 0.329 J | 0.355 J |

- Statics with the bolts as pins gives 10 kN x 240 mm / 93.3 mm / 2 = 12.86 kN per upper bolt.
  The model gives 12.24 kN because each rigidly held pad also carries 28 N m: four pads carry
  114 N m of the 2400 N m.
- The pin force is below 10 kN because the load is a pressure on a hole made of flat pieces:
  0.35 % short on 8.3 mm cells, 0.05 % on 4.2 mm cells.
- The 2.2 kN sideways shear on each bolt comes from pads that cannot slip. Each pair of mirror
  bolts cancels it.

## Limits

- Linear elastic, isotropic, one material, small displacements. No thermal strain.
- The joint model is the Moris model: the lug bracket holds its pads rigidly, with no preload,
  slip, prying or contact. The joint loads are only as good as that.
- Displacements that are not linear along each grid axis in a cell (quadratic basis functions)
  are not rebuilt: such cut cells are read element by element. Elements with midside nodes are
  read at their corner nodes only, with a warning.
- A grid with refined cells is not recognized. Give no `grid` then; cut cells are read element by
  element.
- One load case per file and per run.
- A region that takes in a loaded face of another joint gives a wrong force without a warning,
  unless that joint's own region shows the overlap.
