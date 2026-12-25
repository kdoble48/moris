/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <catch.hpp>

#include <cmath>
#include <string>

#include "HDF5_Tools.hpp"

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace exa_crisp_pocket_free_boundary
{
    TEST_CASE( "Crisp_Pocket_Free_Boundary",
            "[moris],[example],[optimization],[sweep],[EXA_Crisp_Pocket_Free_Boundary]" )
    {
        char  tString1[] = "";
        char  tString2[] = "Crisp_Pocket_Free_Boundary.so";
        char* argv[ 2 ]  = { tString1, tString2 };

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, argv ) == 0 );

        herr_t           tStatus = 0;
        Matrix< DDRMat > tAnalytical;
        Matrix< DDRMat > tFiniteDifference;

        hid_t tSweepFile = open_hdf5_file( "Crisp_Pocket_Free_Boundary_Sweep.hdf5" );
        for ( const std::string tName : { "objective_gradients", "constraint_gradients" } )
        {
            load_matrix_from_hdf5_file( tSweepFile, tName + " eval_1-1 analytical", tAnalytical, tStatus );
            load_matrix_from_hdf5_file( tSweepFile, tName + " eval_1-1 epsilon_1-1 fd_central", tFiniteDifference, tStatus );

            // 8 variables of the pocket and 4 of the free boundary, which all change the criteria
            REQUIRE( tAnalytical.numel() == 12 );
            REQUIRE( tFiniteDifference.numel() == 12 );
            for ( uint iADV = 0; iADV < 12; iADV++ )
            {
                CHECK( std::abs( tFiniteDifference( iADV ) ) > 1E-5 );
                CHECK( tAnalytical( iADV ) == Approx( tFiniteDifference( iADV ) ).epsilon( 1E-5 ).margin( 1E-6 ) );
            }
        }
        close_hdf5_file( tSweepFile );
    }
}    // namespace exa_crisp_pocket_free_boundary
