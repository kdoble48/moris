# From a STEP file to a stress report

One command analyses a STEP part under load. It reads the part, finds the faces you name, writes the MORIS input, checks the
mesh, runs the analysis, and writes a report with a picture:

```bash
pip install -r tools/moris_cad/run/requirements.txt      # Python 3.13
cd tools/moris_cad/run/examples
export PYTHONPATH=$PWD/../../..
python -m moris_cad.run bracket.step bracket.json --out ~/bracket
```

The command starts `moris`. If it is not on your path, give it with `--moris /path/to/moris` or in the variable `MORIS_BIN`.
`--processes 4` runs on four processes. You need no compiler, because the input is an {doc}`XML file <../user-guide/xml-input>`.

```{figure} img/run_bracket.webp
:alt: An L-shaped bracket with two holes, colored by stress. The stress is highest at the inner corner.
:width: 480px

The picture in the report of the bracket.
```

## The job file

The STEP file has the shape. A small JSON file has the rest:

```json
{
  "units": "mm",
  "material": "aluminum",
  "cell_size": 2.5,
  "regions": [
    {"id": "wall", "kind": "fixed", "faces": {"normal": [-1, 0, 0]}},
    {"id": "end", "kind": "force", "value": [0, 0, -1000],
     "faces": {"normal": [1, 0, 0], "near": [80, 20, 5]}}
  ]
}
```

| Entry | Meaning |
|---|---|
| `units` | Unit of all lengths: `m`, `cm`, `mm`, `in` or `ft`. Forces are always in newton. |
| `material` | `aluminum`, `steel` or another name from `tools/moris_cad/cases/materials.py`. Define your own in `materials`, in SI units. |
| `cell_size` | Edge of a grid cell. The default is a 30th of the longest side of the part. |
| `regions` | The supports and loads. `kind` is `fixed`, `force` (the total in N), `traction` (force per area) or `pressure`. |
| `faces` | The CAD faces of a region. A face has to match every filter: `ids`, `surface`, `radius` or `normal`. `near` then keeps the one closest to a point. |
| `options` | Settings of the analysis, such as `{"order": 1}` for linear elements and a quick look. |
| `optimize` | Settings of an optimization, see below. Without this entry, the part is only analysed. |

This lists the faces of a part with their numbers, normals and radii:

```bash
python -m moris_cad.step inspect part.step --units mm
```

## What you get

| File | Content |
|---|---|
| `report.md`, `result.png` | Largest stress and movement, strain energy, mesh and CAD compared, warnings, run times |
| `report.json` | The same numbers for programs |
| `case/` | The MORIS input, its log and the result as an Exodus file for ParaView |
| `model/` | The imported part with its named faces |

The report compares the part in the mesh with the CAD part. It warns if the volume differs by more than 2 %, if the area of a loaded
or held face differs by more than 1 %, and if walls are too thin for the cells. A loaded or held face that the mesh has lost
stops the run.

## Three parts to try

The job files are in `tools/moris_cad/run/examples`. All three are aluminum on 2.5 mm cells with quadratic elements, on one process:

| Part | Load | Largest stress | Estimate by hand | Run time |
|---|---|---|---|---|
| `bracket` | 1,000 N down at the end | 111 MPa | none, see below | 50 s |
| `plate`, with a 20 mm hole | 12,000 N along the plate | 67.8 MPa | 68.9 MPa, Heywood's formula for a hole in a strip | 110 s |
| `crank`, a hollow arm | 1,300 N sideways at the pedal | 79.5 MPa | 79 MPa, bending of the hollow section next to the hub | 172 s |

```{figure} img/run_plate.webp
:alt: A flat plate with holes, colored by stress. The stress is highest beside the large hole.
:width: 480px

The picture in the report of the plate.
```

The inner corner of the bracket is perfectly sharp, so the stress there has no fixed value: it grows with every smaller cell.
Give such a corner its real fillet before you use the number.

## Optimize the part

Add one entry to the job file, and the command also looks for the stiffest shape with less material:

```json
"optimize": {"volume_fraction": 0.5, "max_iterations": 30}
```

After the first analysis, MORIS removes material inside the part and keeps the loaded and held faces. The command then cleans up
the last design to a closed solid and analyses it with the same settings, so the report can show both parts next to each other.
The solid is in `clean/` as STL, OBJ and 3MF.

```{figure} img/run_optimized.webp
:alt: The bracket after the optimization. Two arms with openings connect the wall plate with the loaded end.
:width: 480px

The bracket with half the material after 30 steps.
```

| Bracket, 1,000 N | Full part | Optimized |
|---|---|---|
| Volume | 43,011 mm³ | 21,489 mm³ |
| Compliance (force times movement) | 0.587 J | 0.990 J |
| Largest movement | 0.599 mm | 1.02 mm |
| Largest stress | 111 MPa | 188 MPa |

The 30 steps took 793 s on four processes. They are a trial: the energy still fell by 1.2 % in the last step, and a converged design
can need hundreds of steps. The optimization makes the part stiff and does not limit the stress, so check the stress of the result.

- **Compiler.** The starting holes are a C++ function. Set `MORIS_COMPILER` to the compiler MORIS was built with and all its flags
  and include paths.
- **Cell size.** Arms thinner than two cells are not resolved. On 4 mm cells and with 40 % of the material, this bracket breaks
  apart. The report then says so and has no optimized shape.

## Limits

- The analysis is linear elastic, with small movements.
- The stress is an average over each element, so it is a little below the peak at the edge of a hole. Compare two cell sizes.
- Put at least two cells across the thinnest wall.
- For contact or heat, write the input with the {doc}`other tools <tools>` or as an
  {doc}`input deck <../user-guide/deck-anatomy>`.
