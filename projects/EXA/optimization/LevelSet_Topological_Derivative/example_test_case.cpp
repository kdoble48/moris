/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 * Level-set optimization with the topological derivative (TD_SLERP) from a solid plate: holes must open, and the
 * objective (compliance + weighted area) must fall to its reference value.
 */

#include <catch.hpp>

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <string>

#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"                  // MRS/IOS/src
#include "cl_MTK_Exodus_IO_Helper.hpp"    // MTK/src

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

//---------------------------------------------------------------

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

//---------------------------------------------------------------

namespace exa_levelset_topological_derivative
{
    // VIS writes one file per evaluation: LevelSet_Topological_Derivative.exo.e-s.0001, .0002, ...
    std::string
    step_file( uint aStep )
    {
        char tSuffix[ 16 ];
        std::snprintf( tSuffix, sizeof( tSuffix ), "%04u", aStep );
        return "LevelSet_Topological_Derivative.exo.e-s." + std::string( tSuffix );
    }

    // objective of a design as in the input: twice the strain energy + 0.5 * area; also returns the area
    real
    read_objective( uint aStep, real& aArea )
    {
        moris::mtk::Exodus_IO_Helper  tExoIO( step_file( aStep ).c_str(), 0, true, false );
        std::map< std::string, real > tValues;
        for ( uint iGlobal = 0; iGlobal < 3; iGlobal++ )
        {
            tValues[ tExoIO.get_global_variable_name( iGlobal ) ] = tExoIO.get_global_variable( iGlobal, 0 );
        }
        aArea = tValues.at( "Area" );
        return 2.0 * ( tValues.at( "EnergyMaterial" ) + tValues.at( "EnergyHoles" ) ) + 0.5 * aArea;
    }

    void
    check_results()
    {
        uint tLastStep = 1;
        while ( std::ifstream( step_file( tLastStep + 1 ) ).good() )
        {
            tLastStep++;
        }
        REQUIRE( tLastStep > 1 );

        real tFirstArea = 0.0;
        real tLastArea  = 0.0;
        real tFirst     = read_objective( 1, tFirstArea );
        real tLast      = read_objective( tLastStep, tLastArea );

        MORIS_LOG_INFO( "LevelSet_Topological_Derivative: %u evaluations; objective %.10e at the start, %.10e at the end; area %.10e",
                tLastStep,
                tFirst,
                tLast,
                tLastArea );

        // the start is the solid plate
        CHECK( tFirstArea == Approx( 2.0 ) );

        // reference values of the last evaluated design
        CHECK( tLast < tFirst );
        CHECK( tLast == Approx( 1.29066 ).epsilon( 1e-3 ) );
        CHECK( tLastArea == Approx( 1.27577 ).epsilon( 1e-3 ) );
    }
}    // namespace exa_levelset_topological_derivative

//---------------------------------------------------------------

TEST_CASE( "LevelSet_Topological_Derivative",
        "[moris],[example],[optimization],[EXA_LevelSet_Topological_Derivative]" )
{
    if ( par_size() == 1 )
    {
        MORIS_ERROR( std::system( "rm -f LevelSet_Topological_Derivative.exo* ADV_Alg_0_Iter_*.hdf5" ) == 0,
                "LevelSet_Topological_Derivative: removing the output of an earlier run failed" );

        int   argc       = 2;
        char  tString1[] = "";
        char  tString2[] = "./LevelSet_Topological_Derivative.so";
        char* argv[ 2 ]  = { tString1, tString2 };

        REQUIRE( fn_WRK_Workflow_Main_Interface( argc, argv ) == 0 );

        exa_levelset_topological_derivative::check_results();
    }
}
