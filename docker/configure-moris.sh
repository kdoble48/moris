#!/bin/sh
#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#
# Configure MORIS for the libraries in the container.
#
# usage: configure-moris <build directory> [extra cmake options]
#
# Later options win, so any default below can be overridden.
# GCMMA, SNOPT and L-BFGS-B are in private repositories. PETSc, SLEPc, PARDISO and
# MUMPS are off by default in share/install/InstallScript.sh as well.

set -e

builddir=${1:?usage: configure-moris <build directory> [extra cmake options]}
shift

exec cmake -S "$MORISROOT" -B "$builddir" \
    -DBUILD_MAIN=ON \
    -DMORIS_USE_TESTS=OFF \
    -DMORIS_USE_EXAMPLES=OFF \
    -DMORIS_USE_LTO=OFF \
    -DMORIS_HAVE_PETSC=OFF \
    -DMORIS_HAVE_SLEPC=OFF \
    -DMORIS_USE_PARDISO=OFF \
    -DMORIS_USE_MUMPS=OFF \
    -DMORIS_HAVE_GCMMA=OFF \
    -DMORIS_HAVE_SNOPT=OFF \
    -DMORIS_HAVE_LBFGS=OFF \
    "$@"
