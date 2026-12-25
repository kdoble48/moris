# Notes on machine-readable MORIS

The formats are described in [Machine_Readable_Output.md](Machine_Readable_Output.md).

## What works

- `--schema`, `--check`, `--status`, `--help`, `run.json`, and the exit codes, on one and two processors.
- Tried with the Two Bar Truss example (sweep, and changed to MMA for four iterations), the Rotated Square mesh
  generation example, a hand-written XML file, missing files, and broken XML.
- An uncaught error on several processors ends the run with the right exit code. `main()` uses a terminate handler for
  this, since unwinding the stack signs out of the logger, which waits for the other processors.

## What does not

- `--check` cannot find errors that only show up while the mesh or the solver is built.
- Crashes by a signal leave no `run.json`.
- From reading the code, the check of a value against other parameters has no effect: copying a `Parameter` does not
  copy `mNeedsLinking`, so `Library_IO::check_parameters()` finds nothing to check.
- The XML reader cannot create everything. The schema marks these lists with `"xml_supported": false`. They include all
  linear algorithms and preconditioners, the HMR Lagrange and B-spline meshes, and the SQP, MMA, and ROL algorithms.
- If an XML file has no geometries, the reader adds a constant level set, as it compares the name `GEOMETRIES` with
  `Geometries`.

## Worth continuing?

Yes. The CAD tools can use the schema and `run.json` as they are. The most useful next step is to complete the XML
reader, since an analysis with a solver still needs an `.so` input.
