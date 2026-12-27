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

With `"optimize": {"volume_fraction": 0.6}` in the job, the command goes on after the first analysis. It finds the stiffest shape with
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
| `skin` | 0.3 | The solved design is thinner by this many cells at every free face, and grown again afterwards |
| `symmetry` | true | Solve one half of a part with a mirror plane, or a quarter with two |
| `max_iterations` | 200 | The run ends earlier when the design has settled |

All other options of the template `compliance_minimization` work too, see `cases/NOTES.md`.

How it gets a shape that can be made:

- **Start** (`cases/`): the first design is the part itself, not a grid of holes, and 1% of the material goes per design.
- **Holes** (`keep.py`): the import finds the round holes, also blind ones and those that a file splits into halves. A ring of three
  diameters has the usual edge distance of a bolt, 1.5 diameters from the middle, and room for a washer. Holes on one axis, such as a
  counterbore, get the ring of the narrowest one. If the rings and the pads at loads and supports are more than `volume_fraction`,
  the command stops before the run and says so.
- **Symmetry** (`symmetry.py`): two equal arms of a design compete, and the stiffer one gets more material until the other breaks. So
  the command looks for mirror planes of the part, its loads and its supports, and solves one half.
- **Finishing** (`finish.py`): the last design grows by the skin, is smoothed over a third of a cell, and is cut with the CAD part. So
  all faces and edges that are left of the CAD part are exact.

A shape is called unfinished, in the report and in its file names, if its energy still moved by more than 0.5% over the last ten
designs, if it has more material than asked for, if a neck is narrower than 1.5 cells, if more than 1% of its surface has walls
thinner than a cell, or if it has loose pieces.

Two of the reference parts below with `"volume_fraction": 0.6`, on 2.5 mm cells and 2 processes. Both settled by themselves:

| | `bracket`, full | `bracket`, optimized | `plate`, full | `plate`, optimized |
|---|---|---|---|---|
| Volume | 43,536 mm³ | 26,141 mm³ | 103,316 mm³ | 61,926 mm³ |
| Compliance | 0.575 J | 0.996 J | 0.627 J | 1.77 J |
| Largest movement | 0.585 mm | 1.02 mm | 0.0524 mm | 0.187 mm |
| Largest stress | 105 MPa | 188 MPa | 67.8 MPa | 127 MPa |
| Designs and time | | 66 in 928 s | | 58 in 903 s |

The template gives free surface a price, `perimeter_penalty`. That is what stops grooves with thin lips, but it costs stiffness. With 0.2
instead of 1 and a filter of 3 cells instead of 5, the plate reached 1.35 J. The bracket did not settle with those values.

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
