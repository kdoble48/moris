# One command from a STEP part to a result

```
PYTHONPATH=tools MORIS_BIN=moris python -m moris_cad.run part.step job.json --out result
```

It imports the part, picks the CAD faces of the loads and supports, writes the Moris input, checks the mesh, runs Moris, and
writes `result/report.md` with the picture `result.png`. No compiler is needed, because the input is XML. `report.json` has the same
numbers for programs. `--processes 4` runs in parallel.

## The job file

```json
{
  "units": "mm",
  "material": "aluminum",
  "cell_size": 2.5,
  "regions": [
    {"id": "wall", "kind": "fixed", "faces": {"normal": [-1, 0, 0]}},
    {"id": "end", "kind": "force", "value": [0, 0, -1000], "faces": {"normal": [1, 0, 0], "near": [80, 20, 5]}}
  ]
}
```

| Entry | Meaning |
|---|---|
| `units` | Unit of all lengths: `m`, `cm`, `mm`, `in` or `ft`. Forces are in newton |
| `material` | A name from the library of `moris_cad.cases`, or from `materials`, where you can add your own in SI units |
| `cell_size` | Edge of a grid cell. Without it, a 30th of the longest side of the part |
| `regions` | `kind` is `fixed`, `force` (total, in N), `traction` (force per area) or `pressure`. `body` is needed if there are several |
| `faces` | All filters have to match: `ids`, `surface`, `radius`, `normal`, and `near`, which keeps the face closest to a point |
| `options` | Options of the template `linear_elasticity`, such as `{"order": 1}` for a quick look |
| `optimize` | Options of the template `compliance_minimization`. With this entry, the part is also optimized |

`python -m moris_cad.step inspect part.step --units mm` lists the faces of a part.

## Optimization

With `"optimize": {"volume_fraction": 0.6}` in the job, the command goes on after the first analysis. It looks for a stiff shape with
that part of the material, makes a solid of it, and analyses the solid with the same settings as the full part, so the two columns in
the report compare like with like. The folders are `shape/` (optimization), `clean/` (STL, OBJ, 3MF) and `optimized/` (analysis).

This step needs a compiler, because the first design is a function. Set `MORIS_COMPILER` to the compiler that Moris was built
with and all its flags and include paths, such as the `command` that CMake writes to `compile_commands.json` without its source and
output. The job is refused at the start without it.

| Option | Default | Meaning |
|---|---|---|
| `volume_fraction` | 0.5 | How much of the material may stay |
| `keep_holes` | 3 | Diameter of the ring that stays around every round hole, in hole diameters. 0 keeps none |
| `keep_thickness` | two cells | Material that stays at loads and supports |
| `symmetry` | true | Solve one half of a part with a mirror plane, or a quarter with two |
| `max_iterations` | 200 | The run ends earlier when the design has settled |

The objective is the strain energy plus a price on peaks of the stress (`stress_weight`) and on free surface (`perimeter_penalty`).
So the shape is stiff and clean, but not the stiffest one there is.

All other options of the template `compliance_minimization` work too, see `cases/NOTES.md`.

How it gets a shape that can be made:

- **Start** (`cases/`): the first design is the part itself, not a grid of holes, and 1% of the material goes per design.
- **Holes** (`keep.py`): the import finds the round holes, also blind ones and those that a file splits into halves. A ring of three
  diameters has the usual edge distance of a bolt, 1.5 diameters from the middle, and room for a washer. Holes on one axis, such as a
  counterbore, get the ring of the narrowest one. If the rings and the pads at loads and supports are more than `volume_fraction`,
  the command stops before the run and says so.
- **Walls** (`walls.py`): the design is smoothed over 5 cells (`filter_radius`), so walls of less than 3.5 cells are gone from the first
  design on. A part needs walls of at least 4 cells. The command refuses it before the first run if more than 10% of its free surface
  has thinner walls, and names a wall and the cell size it needs. The 3 mm walls of `crank` need cells of 0.7 mm. Above 1%, the report
  has a warning. Walls inside the rings and pads do not count, because they stay anyway.
- **Symmetry** (`symmetry.py`): two equal arms of a design compete, and the stiffer one gets more material until the other breaks. So
  the command looks for mirror planes of the part, its loads and its supports, and solves one half.
- **Finishing** (`finish.py`): the free faces of the last design are smoothed over a third of a cell, run on through the CAD faces, and
  are cut with the CAD part. So all faces and edges that are left of the CAD part are exact.

A shape is called unfinished, in the report and in its file names, if its energy still moved by more than 0.5% over the last ten
designs, if it has more material than asked for, if a neck is narrower than 1.5 cells, if more than 1% of its surface has walls
thinner than a cell, or if it has loose pieces.

Two of the reference parts below with `"volume_fraction": 0.6`, on 2.5 mm cells and 2 processes. Both settled by themselves:

| | `bracket`, full | `bracket`, optimized | `plate`, full | `plate`, optimized |
|---|---|---|---|---|
| Volume | 43,536 mm³ | 26,173 mm³ | 103,316 mm³ | 62,192 mm³ |
| Compliance | 0.575 J | 0.912 J | 0.627 J | 1.41 J |
| Largest movement | 0.585 mm | 0.934 mm | 0.0524 mm | 0.130 mm |
| Largest stress | 105 MPa | 171 MPa | 67.8 MPa | 109 MPa |
| Designs and time | | 73 in 1,136 s | | 66 in 1,089 s |

The template gives free surface a price, `perimeter_penalty`. That is what stops grooves with thin lips, but it costs stiffness: with 1
instead of 0.5, the compliance is 0.934 J and 1.64 J. With 0.2, the bracket did not settle. As a yardstick, simple shapes drawn by hand
with the same volume, rings and pads have 0.965 J and 1.65 J. Such a comparison is worth its time after a change of the defaults.

The defaults were tried on four cases. They work for the bracket and the plate at 60% of the volume. They do not for the bracket at 45%
and for a crank arm without the pocket at 60%: with less material, a part in bending tends towards a beam with thin edges, which the
cells cannot hold. The report calls such shapes unfinished. The bracket at `"volume_fraction": 0.45`:

| `perimeter_penalty` | What happened |
|---|---|
| 0.5 | A groove grew along the arm. At design 140, a neck of 0.75 cells, and 13% of the surface with walls thinner than a cell. Stopped |
| 1 | The same, later: a neck of 0.75 cells and 3% at design 93. Stopped |
| 2 | Slower still: a neck of 1.5 cells and 2% at design 128. Stopped |
| 3 | Settled after 135 designs in 2,594 s, with a neck of 1.75 cells. 1.64 J, 289 MPa |

For the solid crank, no setting that works is known. With 0.5 it turned into a channel with thin edges: at design 97, a neck of 1.25 cells
and 1.2% of the surface with walls thinner than a cell. With 3 it was softer and no better: at design 66, a neck of 0.75 cells and 1.5%.
Both were stopped before they settled.

So if the report calls a shape unfinished because of thin places, a higher `perimeter_penalty` is worth a try, but no sure cure. More
material or smaller cells, which take longer, are the other ways.

The same parts on cells of 1.65 mm:

| | `bracket`, full | `bracket`, optimized | `plate`, full | `plate`, optimized |
|---|---|---|---|---|
| Compliance | 0.591 J | 0.934 J | 0.629 J | 1.41 J |
| Largest stress | 134 MPa | 202 MPa | 69.0 MPa | 109 MPa |

In the bracket, the largest stress still grows: at the sharp inner corner of the full part, and at the edge of a bolt hole in the
optimized one, where 2.5 mm cells are half as wide as the hole.

## What it checks

- All faults of the job file at once, before anything is written.
- The volume of the part and the area of every loaded or held face in the mesh against the CAD part. More than 2% or 1% off is a
  warning in the report. A face that is not in the mesh at all stops the run.
- Walls that are too thin for the cells, which Moris reports itself.
- `--overwrite` replaces the files of an earlier run: `model/`, `case/` and the reports. It knows an earlier run by the file
  `moris-cad-run.json`, which every run writes first. A folder with files but without it is refused.

## Reference parts

`tests/test_run.py` runs the three parts of `examples/` on 4 mm cells when `MORIS_BIN` is set. These are the values on 2.5 mm cells,
quadratic elements and 1 process:

| Part | Load | Largest stress | Check by hand | Strain energy | Run time |
|---|---|---|---|---|---|
| `bracket` | 1,000 N down at the end | 105 MPa | sharp inner corner, grows with smaller cells | 0.287 J | 73 s |
| `plate` | 12,000 N along the plate | 67.8 MPa | 68.9 MPa at a 20 mm hole in a 60 mm strip (Heywood's formula) | 0.314 J | 110 s |
| `crank` | 1,300 N sideways at the pedal | 79.5 MPa | 79 MPa, bending of the hollow section next to the hub | 0.472 J | 172 s |

`examples/make_parts.py` draws the three parts.

## Limits

- Linear elasticity only.
- The stress is an average over each element, so it is a little below the peak at a hole.
- The picture is drawn with numpy, so it works without a display or a graphics driver.
