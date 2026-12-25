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
#include <iostream>

#include "cl_Logger.hpp"                  // MRS/IOS/src
#include "cl_MTK_Exodus_IO_Helper.hpp"    // MTK/src

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

//---------------------------------------------------------------

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

//---------------------------------------------------------------
// Everything below is TU-local to this example; names may repeat across examples.

namespace exa_embedded_plate_bracket
{

TEST_CASE( "Embedded_Plate_Bracket",
        "[moris],[example],[structure],[linear],[EXA_Embedded_Plate_Bracket]" )
{
    gLogger.initialize( "Log.log" );

    // set all globals this test case or its deck consumes (rule R4)
    gPrintReferenceValues = false;

    char  tString1[] = "";
    char  tString2[] = "./Embedded_Plate_Bracket.so";
    char* argv[ 2 ]  = { tString1, tString2 };

    REQUIRE( fn_WRK_Workflow_Main_Interface( 2, argv ) == 0 );

    moris::mtk::Exodus_IO_Helper tExoIO( "Embedded_Plate_Bracket.exo", 0, false, false );

    // plate area, and its integral of the downward displacement
    const real tArea    = tExoIO.get_global_variable( 0, 0 );
    const real tMeanSag = tExoIO.get_global_variable( 1, 0 ) / tArea;

    if ( gPrintReferenceValues )
    {
        std::cout << "Plate area: " << tArea << '\n';
        std::cout << "Mean sag  : " << tMeanSag << '\n';
        return;
    }

    // exact: 80 mm x 150 mm
    CHECK( std::abs( tArea - 12000.0 ) < 1.0e-4 );

    // value on this grid; the same part meshed finely as a solid sags 0.46 mm (see example_documentation.dox)
    CHECK( std::abs( tMeanSag - 0.399542 ) < 1.0e-5 );
}

}    // namespace exa_embedded_plate_bracket
