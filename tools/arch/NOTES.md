# tools/arch: module dependency map and boundary check

Roadmap feature 19, "Geometry-only Moris and module boundaries". The findings
and the costed path are in `share/doc/architecture/Module_Dependencies.md`.

## Use

```
python3 tools/arch/moris_deps.py map [--format text|json|dot]
python3 tools/arch/moris_deps.py cycles [--edge "MTK -> HMR"]
python3 tools/arch/moris_deps.py layers
python3 tools/arch/moris_deps.py cmake [--strict]
python3 tools/arch/moris_deps.py closure --files meshgen_main.cpp --stop INT MSI MAP ...
python3 tools/arch/moris_deps.py check [--update] [--strict]
python3 -m unittest discover tools/arch/tests
```

Python standard library only. Each command takes about one second and needs
no build. `check` exits 1 on a new cycle, a new include inside a cycle, a new
include that points up the layers in `layers.json`, or a new solver or FEM
header in the closure of `projects/mains/meshgen_main.cpp`. Known cases are in
`baseline.json`; after removing one, run `check --update` and commit the file.

## What works

* Map, cycles with the files behind every edge, layer comparison, file
  closure with third-party libraries, comparison with `*_Depends.cmake` and
  with the `${X}-lib` link lists. 13 unit tests pass, three of them on the
  real tree.
* One real cycle removed (WRK and XTK). `GEN_Depends.cmake` no longer
  configures WRK, OPT and MIG. `BUILD_MTK` and `BUILD_SDF` now configure the
  libraries MTK links.
* Built in the project's Docker image (Ubuntu 22.04, GCC 11, Trilinos 15.1.1,
  `-O3 -Wall -Werror -pedantic-errors`): `cmake --build build_opt --target
  moris_meshgen` compiles and links, 536 build steps, about 16 minutes on 4
  cores.
* `moris_meshgen Rotated_Square_Example.xml` (from
  `share/doc/mesh_generation/examples`) exits 0 and writes
  `foreground_mesh.exo` and both elemental T-matrix files. Against
  `moris --meshgen` on the same input: `exodiff` reports the meshes are the
  same, every dataset in the two HDF5 files is identical, and
  `Parameter_Receipt.xml` is byte-identical.
* CMake configure passes for the default options and for `BUILD_GEN`,
  `BUILD_MTK`, `BUILD_SDF`, `BUILD_XTK` with tests, and `BUILD_ALL` with tests
  and examples.

## What was not done or not tested

* Only that one 2D example was run, on one processor. No 3D case, no surface
  mesh (OBJ) geometry, no parallel run, and no failing decomposition (exit
  code 3) was tried. The unit tests and examples of MORIS itself (`ctest`)
  were not built or run with these changes.
* The single-module configurations were configured, not compiled.
* `moris_meshgen` is not slim yet. It links the same libraries as `moris`, in
  the same order, because the static libraries depend on each other in cycles
  and another order left symbols unresolved. The executable is 33.2 MB against
  37.1 MB for `moris`. The 8 includes to cut are listed in the architecture
  page.
* Includes are resolved by file name, as the build does with its flat include
  paths. Includes inside `#if` blocks are counted; the condition is shown in
  the listings. Generated headers and macros that build include names are not
  seen.
* The check is not wired into CI. `.github/workflows` is outside this
  feature's files; one job with `python3 tools/arch/moris_deps.py check` and
  the unit tests is enough.

## Continue?

Yes. The scan shows the geometry path is closer to independent than the CMake
files suggest: 17 include lines in 12 files separate it from a build without
FEM and solvers, and 8 of them remove everything except the distributed
vectors. Next step: the field mapper inversion (Seam B), with a real build to
test against.
