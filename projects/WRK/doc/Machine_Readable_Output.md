# Machine-readable output

These options let other programs, such as the CAD tools, drive MORIS without reading its log.

| Option | What it does |
| --- | --- |
| `--schema <file>` | Writes every input parameter with its type, default, and allowed values. Takes no input file and runs nothing. |
| `--check` | Loads and validates the input without running it. |
| `--check-geometry` | Builds and cuts the mesh of the first design, measures it, and stops. |
| `--status <file>` | Appends the progress as JSON lines. Works with a run, `--meshgen`, `--check`, and `--check-geometry`. |
| `--help` | Prints all options and exits with 0. |

Every run, including `--meshgen`, writes `run.json` to the working directory. In parallel, only rank 0 writes files.

## Exit codes

| Code | Meaning |
| --- | --- |
| 0 | Success |
| 1 | Internal error |
| 2 | Invalid command line, such as an unknown option |
| 3 | The input could not be loaded or is invalid |
| 4 | Error during the run |

A crash by a signal, such as a segmentation fault, does not pass through this code. The exit code is then the one the
shell or `mpirun` gives, and there is no `run.json`.

## run.json

```json
{
  "status": "ok",
  "exit_code": 0,
  "outputs": [
    {"kind": "exodus", "path": "output.exo.e-s.0000", "iteration": 0}
  ],
  "criteria": [0.25],
  "criteria_names": ["IQIVolume"],
  "design_variables": [0.25],
  "design_variable_names": ["hole_radius"]
}
```

- `status` is `ok` or `failed`. A failed run also has an `error` text.
- `run.json` of an earlier run is removed at the start. If the file is missing, the run is not finished or has crashed.
- `outputs` are the Exodus, HDF5, and VTK files that the run created or changed in the working directory, or in the
  directories that the VIS, XTK, and GEN parameters name. Paths are relative to `run.json` if they are inside its
  directory, and absolute otherwise. Files with another name or location are not found.
- `iteration` comes from the file name (`.e-s.0012`), or is the last optimization iteration if the name has none.
- `criteria` are the values of the last evaluation. `criteria_names` is only there if GEN has one name in `IQI_types`
  for each value.
  Mesh generation has no criteria.
- `design_variables` are the values that the last criteria belong to. Only design variables with a name are listed, and the
  entry is missing if there are none. The `criteria` status lines have the same two entries.

## Status lines

Each line is one JSON object with an `event` and the `elapsed` seconds since the start. A status file is appended to, so
one file can hold several runs, and each of them begins with a `start` line.

| `event` | Other entries |
| --- | --- |
| `start` | `schema`, `time` (UTC), `mode` (`run`, `meshgen`, `check`, `check-geometry`), `inputs`, `processors`, `pid` |
| `warning` | `message`: a likely mistake in the input that does not prevent the run |
| `stage` | `stage`, `type`, `action`: the part of MORIS that has started working, such as `HMR`. Steps inside the time solver are left out |
| `iteration` | `iteration`: a new optimization iteration |
| `criteria` | `iteration`, `evaluation`, `values`, and `names` as in `run.json` |
| `finish` | `status`, `exit_code`, `outputs`, and `error` as in `run.json` |

## Parameter schema

```text
{"schema": "moris-parameters/1",
 "modules": [{"name", "function",
   "submodules": [{"name", "index", "xml_path",
     "variants": [{"name", "xml_supported", "xml_selector",
       "parameters": [{"name", "type", "default", ...}]}]}]}]}
```

It is generated from the parameter lists and their validators, so it always matches the executable.
`projects/WRK/test/data/moris_schema_gen_hmr.json` is a sample with the GEN and HMR modules. A unit test fails if it is
out of date.

A variant is one kind of parameter list for a submodule, such as a circle or a plane among the geometries.
`xml_supported` is false if the XML reader cannot create that list, so it needs an `.so` input. `xml_selector` is the
parameter and value that select the variant in an XML file. The arrays of fields have the selector of their field, and any
parameter of the array makes it an array.

- `type` is `bool`, `uint`, `int`, `real`, `string`, `string_pair`, `uint_list`, `int_list`, `real_list`,
  `string_list`, `design_variable`, or `enum`.
- An `enum` is stored as the index into `allowed`. XML files can have the name or the index.
- A `design_variable` is a constant, or a list of lower bound, initial value, upper bound, and optionally a name.
- `allowed` lists the valid values. `minimum` and `maximum` limit a value; for a design variable, `exclusive_minimum`
  and `exclusive_maximum` do.
- `allowed_from` and `same_size_as` name another parameter that this one depends on.
- `locked` parameters cannot be changed.
- A `real` default that is not finite is `null`, as JSON has no notation for it.

## What `--check` finds

It fails with exit code 3 if a file cannot be read, a value has the wrong type or is outside of its allowed values, or
the OPT module is missing. In an XML input, it also fails for modules, submodules, and parameters that MORIS does not know,
except with `--meshgen`. It warns about names that do not match between modules.

It does not run anything, so it cannot find errors that only show up when the mesh or the solver is built.

## What `--check-geometry` finds

It builds and cuts the mesh of the first design, as a run does, and stops before the finite element model. Only the workflow
`HMR_XTK` can do this; with another workflow, the option is an error with exit code 3. It prints the
measures below and adds them to `run.json`:

```json
"geometry": {
  "dimensions": 3,
  "phases": [{"phase": 0, "measure": 0.4}, {"phase": 1, "measure": 2.6}],
  "sets": [
    {"name": "HMR_dummy_n_p1", "kind": "bulk", "measure": 1.9},
    {"name": "iside_b0_1_b1_0_bore", "kind": "surface", "measure": 0.31}
  ],
  "findings": ["IWG IWGLoad acts on nothing: SideSet_7_n_p1 is empty. The mesh does not have SideSet_7_n_p1."]
}
```

- `measure` is a volume or an area in 3D, and an area or a length in 2D. In parallel, it is the sum over all processors.
- `phases` are the bulk phases, each the sum of its cut and uncut cells. `sets` are all sets except the ghost sets.
- `findings` are likely mistakes: a term of the weak form or an IQI with only empty or missing sets, such as a load that would act
  on nothing, and a phase without any material. They are also `warning` status lines. The exit code is still 0.

Compare the areas of loaded faces and the volumes with the CAD part. A mesh that is too coarse for the geometry shows up there.
