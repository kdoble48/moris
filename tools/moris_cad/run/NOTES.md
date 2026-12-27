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

With `"optimize": {"volume_fraction": 0.5, "max_iterations": 30}` in the job, the command goes on after the first analysis. It
finds the stiffest shape with that part of the material, cleans up the last design with `moris_cad.reconstruct`, and analyses the
clean shape with the same settings as the full part, so the two columns in the report compare like with like. The folders are
`shape/` (optimization), `clean/` (STL, OBJ, 3MF) and `optimized/` (analysis).

This step needs a compiler, because the starting holes are a function. Set `MORIS_COMPILER` to the compiler that Moris was built
with and all its flags and include paths, such as the `command` that CMake writes to `compile_commands.json` without its source and
output. The job is refused at the start without it.

The bracket on 2.5 mm cells, half the material, 30 steps on 4 processes:

| | Full part | Optimized |
|---|---|---|
| Volume | 43,011 mm³ | 21,489 mm³ |
| Strain energy | 0.294 J | 0.495 J |
| Largest movement | 0.599 mm | 1.02 mm |
| Largest stress | 111 MPa | 188 MPa |

It took 793 s, the clean-up 44 s and the second analysis 147 s. The energy still fell by 1.2% in the last step: 30 steps show whether
a run is worth continuing, and a converged design needs hundreds.

- Members need at least two cells across. With 4 mm cells and 40% of the material the bracket comes apart in the third step. The
  command notices that by the energy, and says so in place of a shape.
- The start is a grid of holes that almost touch, so the energy rises in the first steps before it falls.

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
| `bracket` | 1,000 N down at the end | 111 MPa | sharp inner corner, grows with smaller cells | 0.294 J | 50 s |
| `plate` | 12,000 N along the plate | 67.8 MPa | 68.9 MPa at a 20 mm hole in a 60 mm strip (Heywood's formula) | 0.314 J | 110 s |
| `crank` | 1,300 N sideways at the pedal | 79.5 MPa | 79 MPa, bending of the hollow section next to the hub | 0.472 J | 172 s |

`examples/make_parts.py` draws the plate and the crank.

## Limits

- Linear elasticity only.
- The stress is an average over each element, so it is a little below the peak at a hole.
- The picture is drawn with numpy, so it works without a display or a graphics driver.
