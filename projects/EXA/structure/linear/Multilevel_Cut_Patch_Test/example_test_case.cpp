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

#include <algorithm>
#include <cmath>
#include <string>

#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"
#include "cl_Matrix.hpp"

#include "EXA_Globals.hpp"

using namespace moris;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

namespace exa_multilevel_cut_patch_test
{
    // must match the input file
    const real tA[ 2 ][ 2 ] = { { 1.0e-3, 4.0e-4 }, { -2.0e-4, -6.0e-4 } };
    const real tYoungs      = 1000.0;
    const real tPoisson     = 0.3;

    void
    run_case( uint aCase )
    {
        gCaseIndex = aCase;

        int argc = 2;

        char  tString1[] = "";
        char  tString2[] = "./Multilevel_Cut_Patch_Test.so";
        char *argv[ 2 ]  = { tString1, tString2 };

        REQUIRE( fn_WRK_Workflow_Main_Interface( argc, argv ) == 0 );

        const std::string     tFileName = "Multilevel_Cut_Patch_Test_" + std::to_string( aCase ) + ".exo";
        mtk::Exodus_IO_Helper tExodus( tFileName.c_str(), 0, false, false );

        // displacement at the nodes
        const uint tUXIndex = tExodus.get_field_index_by_name( "UX" );
        const uint tUYIndex = tExodus.get_field_index_by_name( "UY" );

        real tLargestError = 0.0;
        uint tNumChecked   = 0;
        for ( uint iNode = 0; iNode < (uint)tExodus.get_number_of_nodes(); iNode++ )
        {
            const Matrix< DDRMat > tX  = tExodus.get_nodal_coordinate( iNode );
            const real             tUX = tExodus.get_nodal_field_value( iNode, tUXIndex, 0 );
            const real             tUY = tExodus.get_nodal_field_value( iNode, tUYIndex, 0 );

            // nodes that belong to none of the written sets have no displacement
            if ( std::isfinite( tUX ) && std::isfinite( tUY ) )
            {
                tNumChecked++;
                tLargestError = std::max( tLargestError, std::abs( tUX - tA[ 0 ][ 0 ] * tX( 0 ) - tA[ 0 ][ 1 ] * tX( 1 ) ) );
                tLargestError = std::max( tLargestError, std::abs( tUY - tA[ 1 ][ 0 ] * tX( 0 ) - tA[ 1 ][ 1 ] * tX( 1 ) ) );
            }
        }
        MORIS_LOG_INFO( "Largest error of the displacement %12.5e at %u nodes", tLargestError, tNumChecked );
        REQUIRE( tNumChecked > 100 );
        REQUIRE( tLargestError < 1.0e-13 );

        // the cut pieces fill the square
        REQUIRE( std::abs( tExodus.get_global_variable( 0, 0 ) - 1.0 ) < 1.0e-11 );

        // strain energy of the exact stress
        const real tLambda = tYoungs * tPoisson / ( ( 1.0 + tPoisson ) * ( 1.0 - 2.0 * tPoisson ) );
        const real tMu     = 0.5 * tYoungs / ( 1.0 + tPoisson );
        const real tShear  = 0.5 * ( tA[ 0 ][ 1 ] + tA[ 1 ][ 0 ] );
        const real tTrace  = tA[ 0 ][ 0 ] + tA[ 1 ][ 1 ];
        const real tEnergy = 0.5 * tLambda * tTrace * tTrace
                           + tMu * ( tA[ 0 ][ 0 ] * tA[ 0 ][ 0 ] + tA[ 1 ][ 1 ] * tA[ 1 ][ 1 ] + 2.0 * tShear * tShear );
        REQUIRE( std::abs( tExodus.get_global_variable( 1, 0 ) + tExodus.get_global_variable( 2, 0 ) - tEnergy ) < 1.0e-10 * tEnergy );
    }
}    // namespace exa_multilevel_cut_patch_test

//---------------------------------------------------------------
// one TEST_CASE per case index; the EXA runner runs one per process (CASES 0 1 2 in CMakeLists.txt)

TEST_CASE( "Multilevel_Cut_Patch_Test_0", "[moris],[example],[structure],[linear],[EXA_Multilevel_Cut_Patch_Test_0]" )
{
    if ( par_size() == 1 )
    {
        exa_multilevel_cut_patch_test::run_case( 0 );
    }
}

TEST_CASE( "Multilevel_Cut_Patch_Test_1", "[moris],[example],[structure],[linear],[EXA_Multilevel_Cut_Patch_Test_1]" )
{
    if ( par_size() == 1 )
    {
        exa_multilevel_cut_patch_test::run_case( 1 );
    }
}

TEST_CASE( "Multilevel_Cut_Patch_Test_2", "[moris],[example],[structure],[linear],[EXA_Multilevel_Cut_Patch_Test_2]" )
{
    if ( par_size() == 1 )
    {
        exa_multilevel_cut_patch_test::run_case( 2 );
    }
}
