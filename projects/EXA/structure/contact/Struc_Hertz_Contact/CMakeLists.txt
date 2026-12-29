#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------

# not registered: in case 0 the contact is two cells wide, too coarse for the pressure of Hertz
moris_add_example(
    NAME       Struc_Hertz_Contact
    TEST_BASE  Struc_Hertz_Contact
    PROCS      1
    CASES      1 2 3 4 5 6 7 8
)
