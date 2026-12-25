# MORIS in Docker

The image is Linux x86-64 (Ubuntu 22.04, GCC 11). It runs under Docker Desktop on Windows (WSL 2 backend) and on Linux.

## Build

```
docker compose build moris
```

The first build compiles Trilinos, then MORIS. Later builds reuse the libraries and only recompile MORIS. To limit parallel compile jobs when memory is short, add `--build-arg JOBS=2`.

## Run an input file

MORIS input files are C++ files that are compiled to a shared object and then loaded by the solver. With `myinput.cpp` in the current directory:

```
docker run --rm --shm-size=1g -v "${PWD}:/work" moris moris.sh opt 1 myinput
```

The arguments are the build (`opt`), the number of MPI processes, and the input file name without `.cpp`. Results (Exodus `.exo`, HDF5) are written next to the input file and open in ParaView. The same command works in PowerShell and in a Linux shell.

To generate a mesh from an XML file instead:

```
docker run --rm -v "${PWD}:/work" moris moris --meshgen mymesh.xml
```

## Develop

`dev` has the libraries and compilers, and mounts this source tree at `/opt/moris`:

```
docker compose run --rm dev
configure-moris build_opt
cmake --build build_opt
```

Build trees and the compiler cache are kept in Docker volumes. `configure-moris` passes extra options to CMake, for example:

```
configure-moris build_opt -DBUILD_HMR=ON -DMORIS_USE_TESTS=ON      # HMR unit tests
configure-moris build_opt -DBUILD_ALL=ON -DMORIS_USE_TESTS=ON -DMORIS_USE_EXAMPLES=ON
configure-moris build_dbg -DMORIS_HAVE_DEBUG=ON -DMORIS_HAVE_SYMBOLIC=ON
ctest --test-dir build_opt
```

The `deps` image does not contain MORIS, so it serves any branch: mount another checkout at `/opt/moris` to build that one.

## What is left out

- GCMMA, SNOPT and L-BFGS-B, because their sources are in private repositories. Optimization runs that select them stop with an error.
- PETSc and SLEPc, which are also off by default in `share/install/InstallScript.sh`. The Trilinos solvers (Amesos with KLU, UMFPACK, PARDISO, MUMPS and SuperLU_DIST; AztecOO, Belos, ML, Ifpack) are available. PARDISO comes from Intel MKL, which is under the Intel Simplified Software License.
- Link-time optimization, to keep build times down. Turn it on with `-DMORIS_USE_LTO=ON`.
