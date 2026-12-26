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

#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"
#include "moris_typedefs.hpp"

using namespace moris;

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

// position of the background mesh
extern moris::uint gCaseIndex;

namespace exa_named_cad_faces
{
    TEST_CASE( "Named_CAD_Faces",
            "[moris],[example],[structure],[linear],[EXA_Named_CAD_Faces]" )
    {
        char  tString1[] = "";
        char  tString2[] = "Named_CAD_Faces.so";
        char* argv[ 2 ]  = { tString1, tString2 };

        // the other positions of the background mesh test the corners, which do not depend on the number of processors
        gCaseIndex = par_size() == 1 ? GENERATE( 0, 1, 2, 3, 4, 5 ) : 0;
        CAPTURE( gCaseIndex );

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, argv ) == 0 );

        if ( par_rank() > 0 )
        {
            return;
        }

        // order of the global variables: see Field_Names in the VIS parameters
        mtk::Exodus_IO_Helper tExodus( "Named_CAD_Faces.exo", 0, false, false );

        const real tLength  = 1.2;
        const real tWidth   = 0.4;
        const real tHeight  = 0.3;
        const real tForce   = 1000.0;
        const real tYoungs  = 6.9e10;
        const real tSection = tWidth * tHeight;
        const real tSides   = 2.0 * tLength * ( tWidth + tHeight );

        // the energy of a bar in tension, and the areas of the CAD faces
        CHECK( tExodus.get_global_variable( 0, 0 ) == Approx( tForce * tForce * tLength / ( 2.0 * tYoungs * tSection ) ).epsilon( 1.0e-6 ) );
        CHECK( tExodus.get_global_variable( 1, 0 ) == Approx( tSection ).epsilon( 1.0e-8 ) );
        CHECK( tExodus.get_global_variable( 2, 0 ) == Approx( tSection ).epsilon( 1.0e-8 ) );
        CHECK( tExodus.get_global_variable( 3, 0 ) == Approx( tSides ).epsilon( 1.0e-8 ) );
        CHECK( tExodus.get_global_variable( 4, 0 ) == Approx( tSides + 2.0 * tSection ).epsilon( 1.0e-8 ) );
    }
}    // namespace exa_named_cad_faces
