#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------

# not registered: with cases 3, 7 and 11 Newton diverges, cases 12 to 15 (penalty method) stop with a segmentation fault
moris_add_example(
    NAME       Struc_Contact_Patch_Test
    TEST_BASE  Struc_Contact_Patch_Test
    PROCS      1
    CASES      0 1 2 4 5 6 8 9 10 16
)
