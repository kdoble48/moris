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

`python -m moris_cad.step inspect part.step --units mm` lists the faces of a part.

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
| `bracket` | 1,000 N down at the end | 105 MPa | sharp inner corner, grows with smaller cells | 0.287 J | 57 s |
| `plate` | 12,000 N along the plate | 67.8 MPa | 68.9 MPa at a 20 mm hole in a 60 mm strip (Heywood's formula) | 0.314 J | 132 s |
| `crank` | 1,300 N sideways at the pedal | 79.5 MPa | 79 MPa, bending of the hollow section next to the hub | 0.472 J | 172 s |

`examples/make_parts.py` draws the three parts.

## Limits

- Linear elasticity only. An optimization needs compiled functions so far.
- The largest stress is an average over one element, so it is a little below the peak at a hole. The picture shows the stress at the
  nodes, blended in between, so its colors do not jump between elements. With `{"order": 1}` the stress itself jumps, and the picture
  shows the averages.
- The picture is drawn with numpy, so it works without a display or a graphics driver.
