#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#
moris_add_example(
    NAME       Cantilever_From_XML
    TEST_BASE  Cantilever_From_XML
    PROCS      1
    NO_INPUTS                  # the XML file is the only input, there is no deck to compile
)
