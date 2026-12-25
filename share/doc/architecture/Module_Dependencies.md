# MORIS module dependencies and the path to a geometry-only build

This page records how the MORIS modules depend on each other, which of those
dependencies form cycles, what the target layering is, and what is left to do
before a mesh can be generated without the finite element, solver and
optimizer code.

Everything here is produced by `tools/arch/moris_deps.py`, which reads the
`#include` lines below `projects/` and needs no build. Regenerate with:

```
python3 tools/arch/moris_deps.py map                 # module graph
python3 tools/arch/moris_deps.py cycles              # cycles and the includes behind them
python3 tools/arch/moris_deps.py layers              # includes that point up the layers
python3 tools/arch/moris_deps.py cmake               # compare with *_Depends.cmake and the link lists
python3 tools/arch/moris_deps.py closure --files meshgen_main.cpp --stop INT MDL MSI VIS MAP DLA NLA TSA SOL_CORE OPT
python3 tools/arch/moris_deps.py check               # fails when a new cycle or upward include appears
```

Numbers are for `develop` at 2564292 plus this change. A module is one CMake
library (`HMR`, `XTK`, `MRS/IOS` as `IOS`, `FEM/INT` as `INT`, ...). Only
`src` folders count; tests and examples are left out. The picture is
`module_graph.svg` (red: modules in a cycle).

## 1. What the scan found

32 modules, 251 module-to-module edges, 4224 cross-module includes.

### Cycles

| | Before | After this change |
|---|---|---|
| Cycle groups | 3 | 2 |
| Modules inside a cycle | 23 | 21 |
| Pairs that include each other directly | 17 | 16 |

* **Group 1, mesh and analysis (11 modules):** MTK, HMR, MAP, SOL_CORE, DLA,
  NLA, TSA, MSI, INT, MDL, VIS.
* **Group 2, base (10 modules):** COR, ASR, EXC, CNT, COM, ENM, LINALG, ALG,
  IOS, PRM.
* **Group 3, WRK and XTK:** removed here. `cl_XTK_HMR_Helper.cpp` included
  `cl_WRK_perform_refinement.hpp` and used nothing from it.

GEN, SDF, XTK, MIG, OPT, TOL, CHR and WRK are in no cycle.

### The cycles suspected in the roadmap brief

The brief listed cycles from a first scan by file name. Checked one by one:

| Suspected | Verdict |
|---|---|
| MTK with SOL | Real. `cl_MTK_Field_Discrete` uses `sol::Dist_Vector` (2 includes); DLA's geometric multigrid includes MTK and HMR. |
| MTK with HMR | Real. HMR includes MTK 46 times; MTK includes HMR 7 times in 5 files (mesh factory, mesh manager, mesh core, two field classes). |
| MTK with FEM | Real, but indirect: MSI, INT, MDL and VIS include MTK, and MTK reaches them through HMR, then the mapper (MAP), then INT. |
| MTK with XTK | Not a code dependency. The only include is `catch.hpp`, the bundled test framework, which is stored in `XTK/include`. |
| ALG with XTK | Same: only `catch.hpp`, from `ALG/src/fn_check_equal.hpp`. |
| ALG with LINALG | Real. ALG includes LINALG 4 times; `LINALG/src/Eigen_Impl/fn_find_Eigen.hpp` includes `fn_equal_to.hpp`. |
| MRS with COM, LINALG, PRM | Real, see "Base group" below. |
| MRS with XTK | Not found once `catch.hpp` is set aside. |
| WRK with XTK | Real, one unused include. Removed. |
| GEN's CMake list names MSI and WRK | MSI is real (one include, see section 4). WRK was not used by any GEN source: removed from `GEN_Depends.cmake` and from GEN's include paths. |

`catch.hpp` should move out of `XTK/include` to a neutral place such as
`share/` or `MRS`; today every module with a test helper in `src` needs XTK on
its include path. The tool treats it as third-party so that it does not hide
the real structure.

### Base group

These are few and small, and most come from one header doing two jobs:

| Include | Lines | Cause |
|---|---|---|
| COR to COM, COR to IOS | 2 | `banner.hpp` prints the git info and the processor count |
| ASR to IOS | 1 | `fn_log_assert.hpp` uses the logger |
| CNT to IOS | 4 | `cl_Parameter.hpp`, `cl_Variant.hpp`, `cl_Parameter_List.hpp` use the parsing tools and `ios.hpp` |
| COM to CNT, COM to LINALG | 5 | communication tools take `Vector` and `Matrix` |
| LINALG to COM, LINALG to IOS | 2 | `LINALG/src/main.cpp`, a test main kept in `src` |
| LINALG to ALG | 1 | `fn_find_Eigen.hpp` |
| IOS to PRM | 6 | the input library reads every module's default parameters |
| PRM to IOS | 1 | `parameters.hpp` includes `cl_Module_Parameter_Lists.hpp` |

## 2. Target layers

A module may include its own layer and the layers below it
(`tools/arch/layers.json`).

| # | Layer | Modules | Role |
|---|---|---|---|
| 11 | apps | MAIN, GUI, PYBIND, EXA | executables and bindings |
| 10 | workflow | WRK | couples everything |
| 9 | optimizer | OPT | |
| 8 | fem | MSI, INT, MDL, VIS, MAP | equations, model, output, field mapping |
| 7 | solver | SOL_CORE, DLA, NLA, TSA | |
| 6 | cut | XTK, MIG | cut and enriched mesh |
| 5 | geometry | GEN | level sets, surface meshes, design variables |
| 4 | background | HMR, SDF | refined background mesh, signed distance |
| 3 | mesh | MTK | mesh interface and data base |
| 2 | kernel | LINALG, ALG, IOS, PRM, TOL, MOD | |
| 1 | core | CNT, COM, CHR, ENM | |
| 0 | base | COR, ASR, EXC | |

**The geometry-only target is layers 0 to 6.** Against these layers there are
11 upward module edges, 34 include lines in total:

| Edge | Include lines | Matters for geometry-only |
|---|---|---|
| GEN to SOL_CORE | 11 | yes |
| MTK to SOL_CORE | 2 | yes |
| GEN to MAP | 2 | yes |
| HMR to MAP | 1 | yes |
| GEN to MSI | 1 | yes |
| MTK to HMR | 7 | no (both are in the target), but it is why MTK cannot be built alone |
| CNT to IOS | 4 | no |
| COM to LINALG | 3 | no |
| COR to COM, COR to IOS, ASR to IOS | 3 | no |

## 3. What this change does

1. `tools/arch/moris_deps.py` with tests: the map, the cycle list with the
   files behind each edge, the layer comparison, a file-level closure with
   third-party libraries, and a comparison with the CMake dependency files.
2. `python3 tools/arch/moris_deps.py check` compares the tree with
   `tools/arch/baseline.json` and exits 1 when a module joins a cycle, a new
   include appears inside a cycle, a new include points up the layers, or the
   geometry-only target starts to need another solver or FEM header. It takes
   about half a second. After removing a dependency, run `check --update`.
3. The WRK and XTK cycle is gone (one unused include removed).
4. `GEN_Depends.cmake` no longer configures WRK, and names SDF and MAP, which
   GEN-lib links. Because WRK alone pulled in OPT and MIG, `BUILD_GEN`,
   `BUILD_HMR` and `BUILD_XTK` now configure 20 modules instead of 24.
5. `MTK_Depends.cmake` names HMR and TOL. MTK-lib links both, so before this
   `BUILD_MTK` or `BUILD_SDF` on their own referred to targets that were never
   configured. `GUI_Depends.cmake` names GEN, HMR and WRK, which GUI-lib links
   and which it used to get only through GEN.
6. `projects/mains/meshgen_main.cpp` and the target `moris_meshgen`: the same
   steps as `moris --meshgen file.xml` (HMR, GEN, XTK, mesh data base,
   T-matrix output), written against HMR, GEN, XTK and MTK directly, with no
   performer manager, FEM model or optimizer.

### What `moris_meshgen` gains today, and what it does not

Counting the source files a static link has to take (each reached header
together with its `.cpp`):

| | Source files | Solver and FEM files among them |
|---|---|---|
| `moris` (main plus workflow interface) | 1455 | all |
| `moris_meshgen` today | 1360 | 543 (INT 408, DLA 38, SOL_CORE 28, NLA 22, MSI 20, VIS 12, TSA 10, MAP 3, MDL 2) |
| `moris_meshgen` after the 8 cuts in section 4 | 790 | 24 (the distributed vector part of SOL_CORE) |
| `moris_meshgen` with all 17 includes cut | 765 | 0 |

So today the new executable only drops the optimizer, the workflow classes
and the model class. The large saving needs the cuts below.

Measured in the Docker image (GCC 11, Trilinos 15.1.1, `-O3`): the target
builds in 536 steps and links to 33.2 MB, against 37.1 MB for `moris`. On
`Rotated_Square_Example.xml` it writes the same foreground mesh (`exodiff`)
and the same elemental T-matrices as `moris --meshgen`. It has to use the link
order of `moris`: with XTK, MIG and MTK named first, INT's references into MTK
stayed unresolved, which is the library cycle showing up at link time.

## 4. Costed path to the slim executable

The closure of `meshgen_main.cpp` enters the solver and FEM layers through 17
include lines in 12 files, and they fall into three seams. Effort is an
estimate by reading the code, not measured.

### Seam A: distributed vectors (13 includes) — keep them, detach them from the solvers

GEN stores design variables in `sol::Dist_Vector` so that they work across
processors (`cl_GEN_ADV`, `cl_GEN_ADV_Handler`, `cl_GEN_BSpline_Field`,
`cl_GEN_Signed_Distance_Field`, `cl_GEN_PDV_Host_Manager`,
`cl_GEN_Geometry_Engine`), and so does `cl_MTK_Field_Discrete`. Replacing
that is a large change with no benefit. The cheaper cut is one level down:
the vector, map and factory classes are 24 of SOL_CORE's 29 files, and they
reach the solvers through a single header, `cl_DLA_Solver_Interface.hpp`,
included from 4 files (`cl_Map_Epetra.cpp`, `cl_Map_PETSc.hpp`,
`cl_SOL_Dist_Map_Custom.hpp`, `cl_SOL_Dist_Matrix.hpp`).

* Move the abstract `Solver_Interface` declaration into SOL_CORE, or forward
  declare it where only a pointer is used, and drop its include of
  `cl_DLA_Geometric_Multigrid.hpp` from the header.
* Split SOL_CORE into the distributed linear algebra (the 24 files) and the
  warehouse (`cl_SOL_Warehouse.cpp`, which is what includes NLA and TSA).
* Estimate: 1 to 2 days, mostly CMake and link order. Risk: low; no behavior
  changes.

### Seam B: the field mapper (3 includes) — invert the dependency

`mtk::Mapper` projects a field onto B-splines by assembling and solving an L2
problem, so it needs INT, MSI, MDL, NLA and TSA: this one class is what drags
408 FEM files into anything that links GEN or HMR. It is used in
`cl_GEN_BSpline_Field.cpp`, `cl_GEN_Field_Analytic.hpp` and `cl_HMR.cpp`.

* Add a small abstract `mtk::Field_Mapper` in MTK with the two
  `perform_mapping` signatures and a registration function. MAP registers the
  real implementation; `moris` registers it at start-up.
* `moris_meshgen` registers none. A geometry that is discretized onto
  B-splines then fails with a clear message. Analytic, signed-distance and
  surface-mesh geometries, which is what CAD import needs, do not use it.
* Estimate: 2 days including tests. Risk: medium; link order matters because
  registration from a static library needs an explicit call.

### Seam C: the design variable interface (1 include) — split the class

`gen::PDV_Host_Manager` derives from `msi::Design_Variable_Interface`. The
header is light, but its `.cpp` uses `msi::Equation_Model`.

* Move the pure interface to MTK or GEN and leave the part that talks to the
  equation model in MSI.
* Estimate: 1 day. Risk: low.

### Order

1. Seam B and Seam C, then the SOL_CORE to DLA header in Seam A: 8 include
   lines. The closure drops from 1360 to 790 files and no FEM, DLA, NLA or
   TSA code is left. About one week of work with a build to test against.
2. Move the three WRK helpers the executable uses
   (`cl_WRK_perform_refinement`, `cl_WRK_GEN_Performer`,
   `cl_WRK_DataBase_Performer`) below WRK; they only need HMR, GEN, MTK and
   MIG. Half a day.
3. Give CMake a way to configure only those modules, for example
   `MORIS_MESHGEN_ONLY`, once the include graph allows it.
4. Break MTK to HMR (7 includes) so that the mesh interface stops depending
   on one implementation. Not needed for the slim executable.

## 5. Third-party libraries of the slim target

From the external includes of the 765-file closure:

| Library | Used by | Needed |
|---|---|---|
| MPI | COM, IOS, MTK, XTK | yes |
| Armadillo or Eigen, with BLAS and LAPACK | LINALG | yes |
| Boost (headers; the log and filesystem parts through IOS) | CHR, CNT, IOS | yes |
| HDF5 | HMR, IOS, MTK | yes |
| Trilinos SEACAS (Exodus, NetCDF) | MTK readers and writers | yes |
| Trilinos STK | `MTK/src/stk_impl`, 3 files, plus `cl_HMR_STK.cpp` and `cl_SDF_STK.cpp` | yes today; could become optional |
| Trilinos Epetra, EpetraExt, Teuchos | the distributed vectors kept by Seam A | yes |
| PETSc | optional vector back end in SOL_CORE | only if enabled |
| Kokkos, ArborX | MTK, only with `MORIS_HAVE_ARBORX` | optional |
| libdl | HMR and IOS, for `.so` input files | yes |

No source file in the closure includes the Trilinos solver packages (Amesos,
AztecOO, Belos, Ifpack, ML, NOX and the rest), SLEPc, GCMMA, SNOPT, L-BFGS-B
or ROL. SuperLU and ARPACK are not included either, but `LINALG_Depends.cmake`
lists them, so CMake still asks for them. This table comes from include
lines; what the remaining Trilinos packages need at link time has not been
checked against a real build.

## 6. CMake findings worth a follow-up

From `moris_deps.py cmake`, not changed here:

* XTK-lib links INT, MDL and MAP, and no XTK source includes them. Dropping
  them is the first step to building XTK without FEM.
* HMR's dependency file names GEN, DLA and SDF, and no HMR source includes
  them.
* MIG-lib links HMR and COM, VIS-lib links HMR, MDL-lib links DLA, NLA and
  SDF, WRK-lib links INT: none are included by the module's sources.
* `XTK/src/CMakeLists.txt` and `XTK/test/CMakeLists.txt` still add `WRK/src`
  to the include path. The source no longer needs it; the tests were not
  checked.
* Many modules include headers of modules they do not name in their own
  dependency file (for example every user of ENM), and work only because
  another module names them.
