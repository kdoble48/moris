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

#include "cl_Logger.hpp"                // MRS/IOS/src
#include "cl_MTK_Exodus_IO_Helper.hpp"  // MTK/src
#include "cl_Communication_Tools.hpp"   // MRS/COM/src

#include "cl_Matrix.hpp"
#include "fn_norm.hpp"

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

//---------------------------------------------------------------

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char * argv[] );

//---------------------------------------------------------------
// Everything below is TU-local to this example; names may repeat across examples.

namespace exa_couette_flow_static
{

TEST_CASE("Couette_Flow_Static",
        "[moris],[example],[fluid],[laminar],[EXA_Couette_Flow_Static]")
{
    // define command line call
    int argc = 2;

    // set all globals this test case or its deck consumes (rule R4)
    gPrintReferenceValues = false;

    char tString1[] = "";
    char tString2[] = "./Couette_Flow_Static.so";

    char * argv[2] = {tString1,tString2};

    // call to performance manager main interface
    int tRet = fn_WRK_Workflow_Main_Interface( argc, argv );
    REQUIRE( tRet == 0 );

    // the integrals over the fluid are the same on every processor, one file is enough
    if ( par_rank() == 0 )
    {
        moris::mtk::Exodus_IO_Helper tExoIO( "Couette_Flow_Static.exo", 0, false, false );

        real tPressureIntegral = MORIS_REAL_MAX;
        real tVelocityError    = MORIS_REAL_MAX;
        for ( uint iGlobal = 0; iGlobal < 2; iGlobal++ )
        {
            std::string tName = tExoIO.get_global_variable_name( iGlobal );
            ( tName == "PressureIntegral" ? tPressureIntegral : tVelocityError ) = tExoIO.get_global_variable( iGlobal, 0 );
        }

        // velocity against the analytic solution, squared and integrated
        CHECK( tVelocityError == Approx( 0.12662 ).epsilon( 0.01 ) );

        // the pressure level is set by the pressure spring, without it any level is a solution
        CHECK( tPressureIntegral == Approx( -45.862 ).epsilon( 0.01 ) );
    }
}

}    // namespace exa_couette_flow_static
