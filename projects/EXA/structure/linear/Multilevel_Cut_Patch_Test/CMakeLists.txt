#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#

# case 0: straight interface; case 1: circle; case 2: circle with a quadratic basis
moris_add_example(
    NAME       Multilevel_Cut_Patch_Test
    TEST_BASE  Multilevel_Cut_Patch_Test
    PROCS      1
    CASES      0 1 2
)
