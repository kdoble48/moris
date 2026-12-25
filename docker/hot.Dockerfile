# syntax=docker/dockerfile:1
#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#
# Development image for quick rebuilds. It holds a clone of MORIS in /opt/moris, its
# compiled build tree in /opt/moris/build_opt and a filled compiler cache in /ccache.
# Only what an edit or a checkout changes is compiled again.
#
# The libraries come from the "deps" stage of docker/Dockerfile:
#   docker build --target deps -t moris:deps -f docker/Dockerfile .
#   docker build -t moris:hot -f docker/hot.Dockerfile docker
#
# To refresh an existing image for a newer develop, reuse its compiler cache:
#   docker build --build-arg SEED_IMAGE=moris:hot --build-arg MORIS_COMMIT=<commit> \
#       -t moris:hot -f docker/hot.Dockerfile docker

ARG DEPS_IMAGE=moris:deps
ARG SEED_IMAGE=${DEPS_IMAGE}

FROM ${SEED_IMAGE} AS seed

FROM ${DEPS_IMAGE}

ARG MORIS_REPO=https://github.com/kdoble48/moris.git
ARG MORIS_REF=develop
# Pass the commit to build when the branch has moved, since Docker reuses this layer.
ARG MORIS_COMMIT=
ARG JOBS=
# Unit tests that are compiled into the image besides those that are on by default (INT,
# MDL, MSI, VIS)
ARG MORIS_CMAKE_ARGS="-DMORIS_USE_TESTS=ON -DBUILD_GEN=ON -DBUILD_SDF=ON -DBUILD_HMR=ON"

# CMake takes its linker flags from here for every new build tree. gold links moris in
# about 1 s, the default linker in about 7 s, and most edits relink moris. Without
# --no-as-needed gold drops the MKL libraries that only other MKL libraries call, and
# programs can stop with "undefined symbol: mkl_...".
ENV LDFLAGS="-fuse-ld=gold -Wl,--no-as-needed"

# Clone, build and cache share one layer: the sources stay older than the objects, and
# the cache is part of the image instead of a build mount.
RUN --mount=type=bind,from=seed,source=/,target=/seed \
    { [ ! -d /seed/ccache ] || cp -a /seed/ccache /; } \
    && git clone --branch "${MORIS_REF}" "${MORIS_REPO}" /opt/moris \
    && { [ -z "${MORIS_COMMIT}" ] || git -C /opt/moris reset --hard "${MORIS_COMMIT}"; } \
    && configure-moris /opt/moris/build_opt ${MORIS_CMAKE_ARGS} \
    && cmake --build /opt/moris/build_opt ${JOBS:+--parallel ${JOBS}} \
    && ccache --zero-stats

COPY --chmod=755 hot.sh /usr/local/bin/hot

WORKDIR /opt/moris
CMD ["bash"]
