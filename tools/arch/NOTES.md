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
* `projects/mains/meshgen_main.cpp` and `cl_XTK_HMR_Helper.cpp` pass
  `g++ -std=c++17 -fsyntax-only -Wall` with every MORIS `src` folder on the
  include path, Ubuntu 24.04's Trilinos 13.2, Armadillo, Boost, OpenMPI and
  HDF5 headers, and the STK and IOSS headers of the Trilinos 13.2 sources.

## What was not done or not tested

* MORIS was not built, linked or run here: no image with its third-party
  libraries was available, and Ubuntu's Trilinos has no STK. `moris_meshgen`
  has therefore never run. The syntax check used Trilinos 13.2 headers, which
  may differ from the version MORIS is built with.
* The CMake changes were checked statically (every library a configured
  module links is configured), not by running CMake.
* `moris_meshgen` is not slim yet. It still links the mapper, FEM and the
  solvers through GEN, HMR and MTK. The 8 includes to cut are listed in the
  architecture page.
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
