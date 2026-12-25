#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#
# Crisp CAD edges (one exact level set per face) with a free boundary smoothed by adv_filter_radius; one deck. Each tested
# case is its own ctest / runner process. Tags: [EXA_LevelSet_CAD_Design_<0,2>]; case 2 also [EXA_LevelSet_CAD_Design]
# (the gallery showcase run).
#   0: sensitivity sweep with the filter
#   2: 60 MMA iterations with the filter (radius 4 h)
# Case 1 (case 2 without the filter) is for comparison only: its ragged boundary can crash the cut in XTK.
moris_add_example(
    NAME       LevelSet_CAD_Design
    TEST_BASE  LevelSet_CAD_Design
    PROCS      1
    CASES      0 2
)
