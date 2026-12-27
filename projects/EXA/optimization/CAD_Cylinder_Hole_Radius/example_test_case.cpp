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

#include <filesystem>
#include <string>
#include <vector>

#include "HDF5_Tools.hpp"

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace exa_cad_cylinder_hole_radius
{
    TEST_CASE( "CAD_Cylinder_Hole_Radius",
            "[moris],[example],[optimization],[sweep],[EXA_CAD_Cylinder_Hole_Radius]" )
    {
        char  tString1[] = "";
        char  tString2[] = "CAD_Cylinder_Hole_Radius.so";
        char* argv[ 2 ]  = { tString1, tString2 };

        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, argv ) == 0 );

        herr_t           tStatus = 0;
        Matrix< DDRMat > tAnalytical;
        Matrix< DDRMat > tFiniteDifference;

        // Gradients at a radius of 0.25
        hid_t tSweepFile = open_hdf5_file( "CAD_Cylinder_Hole_Radius_Sweep.hdf5" );
        for ( const std::string tName : { "objective_gradients", "constraint_gradients" } )
        {
            load_matrix_from_hdf5_file( tSweepFile, tName + " eval_1-1 analytical", tAnalytical, tStatus );
            load_matrix_from_hdf5_file( tSweepFile, tName + " eval_1-1 epsilon_1-1 fd_central", tFiniteDifference, tStatus );

            REQUIRE( tAnalytical.numel() == 1 );
            REQUIRE( tFiniteDifference.numel() == 1 );
            CHECK( tAnalytical( 0 ) == Approx( tFiniteDifference( 0 ) ).epsilon( 1E-6 ) );
        }
        close_hdf5_file( tSweepFile );

        // The volume limit alone fixes the radius: 0.3 for a round hole. The hole in the mesh has
        // flat sides and so needs a slightly larger radius to remove the same volume.
        uint tIteration = 0;
        while ( std::filesystem::exists( "ADV_Alg_1_Iter_" + std::to_string( tIteration + 1 ) + ".hdf5" ) )
        {
            tIteration++;
        }

        std::vector< real > tADVs;
        hid_t               tADVFile = open_hdf5_file( "ADV_Alg_1_Iter_" + std::to_string( tIteration ) + ".hdf5" );
        std::string         tNames;
        load_vector_from_hdf5_file( tADVFile, "ADVs", tADVs, tStatus );
        load_string_from_hdf5_file( tADVFile, "ADVNames", tNames, tStatus );
        close_hdf5_file( tADVFile );

        CHECK( tNames == "hole_radius" );
        REQUIRE( tADVs.size() == 1 );
        CHECK( tADVs[ 0 ] == Approx( 0.301037 ).epsilon( 1E-4 ) );
    }
}    // namespace exa_cad_cylinder_hole_radius
