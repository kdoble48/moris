# syntax=docker/dockerfile:1
#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
# Stages
#   deps   compilers and third-party libraries; mount a source tree to develop
#   moris  deps + this source tree, compiled in /opt/moris/build_opt (default)
#
# Usage: see docker/README.md

ARG BASE_IMAGE=ubuntu:22.04

# ---------------------------------------------------------------------------
FROM ${BASE_IMAGE} AS toolchain

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential gfortran ninja-build ccache git curl ca-certificates \
        python3-dev pybind11-dev gdb \
        openmpi-bin libopenmpi-dev \
        libopenblas-dev libarpack2-dev libarmadillo-dev libeigen3-dev \
        libsuperlu-dev libsuitesparse-dev \
        libmumps-dev libscalapack-openmpi-dev \
        libhdf5-openmpi-dev libnetcdf-mpi-dev \
        libboost-filesystem-dev libboost-log-dev libboost-serialization-dev \
        libboost-system-dev libboost-thread-dev libboost-timer-dev \
        libssl-dev zlib1g-dev \
        libmkl-intel-lp64 libmkl-sequential libmkl-core \
        libmkl-def libmkl-mc3 libmkl-avx libmkl-avx2 libmkl-avx512 \
    && cd /tmp && apt-get download libmkl-dev && dpkg-deb -x libmkl-dev_*.deb mkl \
    && cp -r mkl/usr/include/mkl /usr/include/ && rm -rf mkl libmkl-dev_*.deb \
    && rm -rf /var/lib/apt/lists/*

# MKL is here for its PARDISO solver only; BLAS and LAPACK come from OpenBLAS.
# The libmkl-dev package would pull in more than 1 GB, so only its headers are used.

# MORIS looks for Armadillo's own CMake config, which Ubuntu does not package.
COPY docker/ArmadilloConfig.cmake /usr/lib/cmake/Armadillo/ArmadilloConfig.cmake

ENV CC=mpicc CXX=mpic++ FC=mpifort

# Trilinos 15 needs CMake 3.23 or later; Ubuntu 22.04 has 3.22.
ARG CMAKE_VERSION=3.31.6
ARG CMAKE_SHA256=5a1133ff103c71eb5120e2cc3de922733e7d8a26a98ae716397e8676adb367bf
RUN curl -fsSL -o /tmp/cmake.tgz \
        https://github.com/Kitware/CMake/releases/download/v${CMAKE_VERSION}/cmake-${CMAKE_VERSION}-linux-x86_64.tar.gz \
    && echo "${CMAKE_SHA256}  /tmp/cmake.tgz" | sha256sum -c - \
    && tar xzf /tmp/cmake.tgz -C /usr/local --strip-components=1 \
    && rm /tmp/cmake.tgz

# ---------------------------------------------------------------------------
# Ubuntu's Trilinos has no STK or Exodus, so build the version MORIS pins in
# share/spack/moris_package.py, limited to the packages MORIS uses.
FROM toolchain AS tpls

ARG JOBS=
ARG TRILINOS_VERSION=15-1-1
ARG TRILINOS_SHA256=2108d633d2208ed261d09b2d6b2fbae7a9cdc455dd963c9c94412d38d8aaefe4
ARG ARBORX_VERSION=1.6
ARG ARBORX_SHA256=c2230de185d62f1999d36c6b8b92825f19ab9fbf30bdae90595cab04e76561a4

WORKDIR /tmp/tpls

# Ubuntu's SuperLU_DIST has MC64 removed and aborts with the Amesos default settings.
ARG SUPERLU_DIST_VERSION=8.1.2
ARG SUPERLU_DIST_SHA256=7b16c442bb01ea8b298c0aab9a2584aa4615d09786aac968cb2f3118c058206b
RUN curl -fsSL -o superlu_dist.tgz \
        https://github.com/xiaoyeli/superlu_dist/archive/refs/tags/v${SUPERLU_DIST_VERSION}.tar.gz \
    && echo "${SUPERLU_DIST_SHA256}  superlu_dist.tgz" | sha256sum -c - \
    && mkdir superlu_dist && tar xzf superlu_dist.tgz -C superlu_dist --strip-components=1 \
    && cmake -S superlu_dist -B superlu_dist-build -G Ninja \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/superlu_dist \
        -DCMAKE_INSTALL_LIBDIR=lib \
        -DBUILD_SHARED_LIBS=ON \
        -DTPL_ENABLE_PARMETISLIB=OFF \
        -DTPL_ENABLE_INTERNAL_BLASLIB=OFF \
        -DTPL_BLAS_LIBRARIES=/usr/lib/$(gcc -print-multiarch)/libopenblas.so \
        -DXSDK_ENABLE_Fortran=OFF \
        -Denable_openmp=OFF -Denable_tests=OFF -Denable_examples=OFF \
    && cmake --build superlu_dist-build --parallel ${JOBS} \
    && cmake --install superlu_dist-build > /dev/null \
    && rm -rf /tmp/tpls/*

RUN curl -fsSL -o trilinos.tgz \
        https://github.com/trilinos/Trilinos/archive/refs/tags/trilinos-release-${TRILINOS_VERSION}.tar.gz \
    && echo "${TRILINOS_SHA256}  trilinos.tgz" | sha256sum -c - \
    && mkdir trilinos && tar xzf trilinos.tgz -C trilinos --strip-components=1 \
    && libdir=/usr/lib/$(gcc -print-multiarch) \
    && cmake -S trilinos -B trilinos-build -G Ninja \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/trilinos \
        -DCMAKE_INSTALL_RPATH='/opt/trilinos/lib;/opt/superlu_dist/lib' \
        -DCMAKE_CXX_STANDARD=17 \
        -DBUILD_SHARED_LIBS=ON \
        -DTrilinos_ENABLE_TESTS=OFF \
        -DTrilinos_ENABLE_EXAMPLES=OFF \
        -DTrilinos_ENABLE_ALL_PACKAGES=OFF \
        -DTrilinos_ENABLE_ALL_OPTIONAL_PACKAGES=OFF \
        -DTrilinos_ENABLE_SECONDARY_TESTED_CODE=ON \
        -DTrilinos_ENABLE_Amesos=ON \
        -DTrilinos_ENABLE_Anasazi=ON \
        -DTrilinos_ENABLE_AztecOO=ON \
        -DTrilinos_ENABLE_Belos=ON \
        -DTrilinos_ENABLE_Epetra=ON \
        -DTrilinos_ENABLE_EpetraExt=ON \
        -DTrilinos_ENABLE_Ifpack=ON \
        -DTrilinos_ENABLE_Kokkos=ON \
        -DTrilinos_ENABLE_ML=ON \
        -DTrilinos_ENABLE_ROL=ON \
        -DTrilinos_ENABLE_Sacado=ON \
        -DTrilinos_ENABLE_SEACASExodus=ON \
        -DTrilinos_ENABLE_SEACASExodiff=ON \
        -DTrilinos_ENABLE_SEACASEpu=ON \
        -DTrilinos_ENABLE_SEACASIoss=ON \
        -DTrilinos_ENABLE_SEACASNemesis=ON \
        -DTrilinos_ENABLE_STKIO=ON \
        -DTrilinos_ENABLE_STKMesh=ON \
        -DTrilinos_ENABLE_STKTopology=ON \
        -DTrilinos_ENABLE_STKUtil=ON \
        -DTrilinos_ENABLE_Teuchos=ON \
        -DTrilinos_ENABLE_Triutils=ON \
        -DTrilinos_ENABLE_Zoltan=ON \
        -DEpetraExt_ENABLE_HDF5=ON \
        -DTPL_ENABLE_MPI=ON \
        -DTPL_ENABLE_X11=OFF \
        -DTPL_ENABLE_Matio=OFF \
        -DTPL_BLAS_LIBRARIES=$libdir/libopenblas.so \
        -DTPL_LAPACK_LIBRARIES=$libdir/libopenblas.so \
        -DTPL_ENABLE_Boost=ON \
        -DTPL_ENABLE_HDF5=ON \
        -DHDF5_INCLUDE_DIRS=/usr/include/hdf5/openmpi \
        -DTPL_HDF5_LIBRARIES="$libdir/hdf5/openmpi/libhdf5_hl.so;$libdir/hdf5/openmpi/libhdf5.so" \
        -DTPL_ENABLE_Netcdf=ON \
        -DNetcdf_INCLUDE_DIRS=$libdir/netcdf/mpi/include \
        -DTPL_Netcdf_LIBRARIES=$libdir/netcdf/mpi/libnetcdf.so \
        -DTPL_ENABLE_UMFPACK=ON \
        -DUMFPACK_INCLUDE_DIRS=/usr/include/suitesparse \
        -DTPL_ENABLE_PARDISO_MKL=ON \
        -DAmesos_ENABLE_PARDISO_MKL=ON \
        -DPARDISO_MKL_INCLUDE_DIRS=/usr/include/mkl \
        -DTPL_PARDISO_MKL_LIBRARIES="$libdir/libmkl_intel_lp64.so;$libdir/libmkl_sequential.so;$libdir/libmkl_core.so" \
        -DTPL_ENABLE_MUMPS=ON \
        -DTPL_MUMPS_LIBRARIES="$libdir/libdmumps.so;$libdir/libmumps_common.so;$libdir/libpord.so" \
        -DTPL_ENABLE_SCALAPACK=ON \
        -DTPL_SCALAPACK_LIBRARIES=$libdir/libscalapack-openmpi.so \
        -DTPL_ENABLE_BLACS=ON \
        -DTPL_BLACS_INCLUDE_DIRS=/usr/include \
        -DTPL_BLACS_LIBRARIES=$libdir/libscalapack-openmpi.so \
        -DTPL_ENABLE_SuperLUDist=ON \
        -DSuperLUDist_INCLUDE_DIRS=/opt/superlu_dist/include \
        -DTPL_SuperLUDist_LIBRARIES=/opt/superlu_dist/lib/libsuperlu_dist.so \
        -DAmesos_Allow_SuperLUDist_Without_ParMETIS=ON \
    && cmake --build trilinos-build --parallel ${JOBS} \
    && cmake --install trilinos-build > /dev/null \
    && rm -rf /tmp/tpls/*

# With MPI, ArborX.hpp also provides the ray types MTK uses.
RUN curl -fsSL -o arborx.tgz https://github.com/arborx/ArborX/archive/refs/tags/v${ARBORX_VERSION}.tar.gz \
    && echo "${ARBORX_SHA256}  arborx.tgz" | sha256sum -c - \
    && mkdir arborx && tar xzf arborx.tgz -C arborx --strip-components=1 \
    && cmake -S arborx -B arborx-build -G Ninja \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/arborx \
        -DCMAKE_PREFIX_PATH=/opt/trilinos \
        -DARBORX_ENABLE_MPI=ON \
    && cmake --install arborx-build \
    && rm -rf /tmp/tpls/*

# ---------------------------------------------------------------------------
FROM toolchain AS deps

COPY --from=tpls /opt/trilinos /opt/trilinos
COPY --from=tpls /opt/arborx /opt/arborx
COPY --from=tpls /opt/superlu_dist /opt/superlu_dist

# The variables share/spack/make_moris_resource.sh would write to ~/.bashrc_moris.
ENV USER=moris \
    MORISROOT=/opt/moris \
    MORISBUILDOPT=build_opt \
    MORISBUILDDBG=build_dbg \
    Trilinos_DIR=/opt/trilinos \
    Kokkos_DIR=/opt/trilinos \
    ARBORX_DIR=/opt/arborx \
    SuperLU_DIST_DIR=/opt/superlu_dist \
    HDF5_DIR=/usr/lib/x86_64-linux-gnu/hdf5/openmpi \
    LD_LIBRARY_PATH=/opt/trilinos/lib:/opt/superlu_dist/lib:/usr/lib/x86_64-linux-gnu \
    OMP_NUM_THREADS=1 \
    OMPI_MCA_rmaps_base_oversubscribe=1 \
    OMPI_MCA_btl=^tcp \
    OMPI_MCA_btl_vader_single_copy_mechanism=none \
    OMPI_ALLOW_RUN_AS_ROOT=1 \
    OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 \
    CCACHE_DIR=/ccache \
    CMAKE_CXX_COMPILER_LAUNCHER=ccache \
    CMAKE_GENERATOR=Ninja
ENV PATH=/opt/moris/share/scripts:/opt/moris/build_opt/projects/mains:/opt/trilinos/bin:$PATH

COPY docker/configure-moris.sh /usr/local/bin/configure-moris
RUN chmod +x /usr/local/bin/configure-moris && git config --system --add safe.directory '*'

WORKDIR /opt/moris

# ---------------------------------------------------------------------------
FROM deps AS moris

ARG JOBS=
# Extra CMake options, e.g. "-DBUILD_ALL=ON -DMORIS_USE_TESTS=ON"
ARG MORIS_CMAKE_ARGS=

COPY . /opt/moris
RUN --mount=type=cache,target=/ccache \
    configure-moris /opt/moris/build_opt ${MORIS_CMAKE_ARGS} \
    && cmake --build build_opt --parallel ${JOBS}

# Input files are compiled against the build tree, so the image keeps it.
WORKDIR /work
CMD ["bash"]
