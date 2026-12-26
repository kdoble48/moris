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

#include <string>

#include "cl_Communication_Tools.hpp"
#include "HDF5_Tools.hpp"

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace exa_total_force_on_moving_face
{
    TEST_CASE( "Total_Force_On_Moving_Face",
            "[moris],[example],[optimization],[sweep],[EXA_Total_Force_On_Moving_Face]" )
    {
        char  tString1[] = "";
        char  tString2[] = "Total_Force_On_Moving_Face.so";
        char* argv[ 2 ]  = { tString1, tString2 };

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, argv ) == 0 );

        if ( par_rank() > 0 )
        {
            return;
        }

        herr_t           tStatus = 0;
        Matrix< DDRMat > tValues;
        Matrix< DDRMat > tAnalytical;
        Matrix< DDRMat > tFiniteDifference;
        real             tFirstArea = 0.0;

        // Moris adds the number of processors and the rank to the file name in parallel runs
        const std::string tSuffix = par_size() > 1 ? "_" + std::to_string( par_size() ) + ".0" : "";

        hid_t tSweepFile = open_hdf5_file( "Total_Force_On_Moving_Face_Sweep" + tSuffix + ".hdf5" );
        for ( const std::string tPoint : { " eval_1-3", " eval_2-3", " eval_3-3" } )
        {
            // The foundation carries the total forces, whatever the radius of the hole
            load_matrix_from_hdf5_file( tSweepFile, "constraints" + tPoint, tValues, tStatus );
            REQUIRE( tValues.numel() == 3 );
            CHECK( tValues( 0 ) == Approx( 1000.0 ).epsilon( 1E-6 ) );
            CHECK( tValues( 1 ) == Approx( 500.0 ).epsilon( 1E-6 ) );

            // The loaded area grows by about half over the three designs
            if ( tFirstArea == 0.0 )
            {
                tFirstArea = tValues( 2 );
            }
            else
            {
                CHECK( tValues( 2 ) > 1.2 * tFirstArea );
            }

            // The strain energy changes with the radius and the position of the hole
            load_matrix_from_hdf5_file( tSweepFile, "objective_gradients" + tPoint + " analytical", tAnalytical, tStatus );
            load_matrix_from_hdf5_file( tSweepFile, "objective_gradients" + tPoint + " epsilon_1-1 fd_central", tFiniteDifference, tStatus );
            REQUIRE( tAnalytical.numel() == 2 );
            REQUIRE( tFiniteDifference.numel() == 2 );
            for ( uint iADV = 0; iADV < 2; iADV++ )
            {
                CHECK( tAnalytical( iADV ) == Approx( tFiniteDifference( iADV ) ).epsilon( 5E-5 ) );
            }

            // The reactions do not change with the design
            load_matrix_from_hdf5_file( tSweepFile, "constraint_gradients" + tPoint + " analytical", tAnalytical, tStatus );
            REQUIRE( tAnalytical.numel() == 6 );
            for ( uint iADV = 0; iADV < 2; iADV++ )
            {
                CHECK( tAnalytical( 0, iADV ) == Approx( 0.0 ).margin( 1E-3 ) );
                CHECK( tAnalytical( 1, iADV ) == Approx( 0.0 ).margin( 1E-3 ) );
            }
        }
        close_hdf5_file( tSweepFile );
    }
}    // namespace exa_total_force_on_moving_face
