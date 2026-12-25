#!/bin/sh
#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#
# Rebuild MORIS after an edit, or switch to a pull request or branch and rebuild.
#
# usage: hot                 rebuild what changed
#        hot 107             check out pull request 107 and rebuild
#        hot <branch>        check out a branch and rebuild
#
# This builds the moris program. TARGETS adds or replaces targets, for example
# TARGETS="moris GEN-test" or TARGETS=all for every test program as well.
# JOBS sets the number of parallel compile jobs (default: all processors, chosen by Ninja).

set -e

cd "$MORISROOT"

case "${1:-}" in
    '') ;;
    *[!0-9]*) git fetch origin "$1" && git checkout --detach FETCH_HEAD ;;
    *) git fetch origin "pull/$1/head" && git checkout --detach FETCH_HEAD ;;
esac

# shellcheck disable=SC2086  # several targets
exec cmake --build "$MORISROOT/$MORISBUILDOPT" --target ${TARGETS:-moris} ${JOBS:+--parallel "$JOBS"}
