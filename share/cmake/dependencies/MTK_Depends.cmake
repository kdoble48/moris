#
# Copyright (c) 2022 University of Colorado
# Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
#
#------------------------------------------------------------------------------------
#

# MTK Dependencies --------------------------------------------------------
# -------------------------------------------------------------------------

# Check if MTK has already been included
if(DEFINED MTK_CONFIGURED_ONCE)
    return()
endif()

set(MTK_CONFIGURED_ONCE "YES")

# Add MTK to the header directory list
list(APPEND MORIS_SOURCE_DIRS ${MTK})

# Third party libraries needed by MTK-lib
set(MTK_TPL_DEPENDENCIES
    "trilinos"
    )

# if ArborX is used, add it to the list of dependencies
if(MORIS_HAVE_ARBORX)
    list(APPEND MTK_TPL_DEPENDENCIES "arborx")
endif()

# Make sure needed moris libraries are built
include(${MORIS_DEPENDS_DIR}/LINALG_Depends.cmake)
include(${MORIS_DEPENDS_DIR}/COM_Depends.cmake)
include(${MORIS_DEPENDS_DIR}/ENM_Depends.cmake)

# MTK-lib links HMR-lib and TOL-lib (see projects/MTK/src/CMakeLists.txt), so
# they must be configured too; without these lines BUILD_MTK or BUILD_SDF alone
# refer to targets that do not exist. MTK -> HMR is a known cycle, listed in
# share/doc/architecture/Module_Dependencies.md.
include(${MORIS_DEPENDS_DIR}/TOL_Depends.cmake)
include(${MORIS_DEPENDS_DIR}/HMR_Depends.cmake)

# for test
include(${MORIS_DEPENDS_DIR}/ALG_Depends.cmake)

