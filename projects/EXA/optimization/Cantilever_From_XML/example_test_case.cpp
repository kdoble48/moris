/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/xml_parser.hpp>
#include <catch.hpp>

#include <cmath>
#include <filesystem>
#include <string>
#include <vector>

#include "HDF5_Tools.hpp"
#include "paths.hpp"

using namespace moris;

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

namespace exa_cantilever_from_xml
{
    TEST_CASE( "Cantilever_From_XML",
            "[moris],[example],[optimization],[sweep],[EXA_Cantilever_From_XML]" )
    {
        std::filesystem::remove( "Cantilever_From_XML_Sweep.hdf5" );

        // the XML file is the only input
        std::filesystem::copy_file(
                std::filesystem::path( get_base_moris_dir() ) / "projects/EXA/optimization/Cantilever_From_XML/Cantilever_From_XML.xml",
                "Cantilever_From_XML.xml",
                std::filesystem::copy_options::overwrite_existing );

        char tString1[] = "";
        char tString2[] = "Cantilever_From_XML.xml";

        // Cut the mesh of the first design and stop. The hole has a radius of 0.2.
        {
            char  tOption[] = "--check-geometry";
            char* argv[ 3 ] = { tString1, tOption, tString2 };
            REQUIRE( fn_WRK_Workflow_Main_Interface( 3, argv ) == 0 );
            CHECK_FALSE( std::filesystem::exists( "Cantilever_From_XML_Sweep.hdf5" ) );

            boost::property_tree::ptree tResult;
            boost::property_tree::read_json( "run.json", tResult );
            real tHole = 0.0, tPlate = 0.0, tEnd = 0.0;
            for ( const auto& iPhase : tResult.get_child( "geometry.phases" ) )
            {
                ( iPhase.second.get< uint >( "phase" ) == 0 ? tHole : tPlate ) += iPhase.second.get< real >( "measure" );
            }
            for ( const auto& iSet : tResult.get_child( "geometry.sets" ) )
            {
                if ( iSet.second.get< std::string >( "name" ).rfind( "SideSet_2_", 0 ) == 0 )
                {
                    tEnd += iSet.second.get< real >( "measure" );
                }
            }
            CHECK( tHole == Approx( 0.04 * M_PI ).epsilon( 0.01 ) );
            CHECK( tHole + tPlate == Approx( 3.0 ) );
            CHECK( tEnd == Approx( 1.0 ) );
            CHECK( tResult.get_child( "geometry.findings" ).empty() );
        }

        // The hole leaves 0.28 above and 0.32 below. The plate only falls apart when the wider strip is cut too, so that is the neck.
        for ( const real tShare : { 0.0, 0.99 } )
        {
            boost::property_tree::ptree tInput;
            boost::property_tree::read_xml( "Cantilever_From_XML.xml", tInput );
            boost::property_tree::ptree& tGeneral = tInput.put_child( "ParameterLists.GEN.GENERAL.General", {} );
            tGeneral.put( "minimum_neck_cells", 8 );
            tGeneral.put( "minimum_wall_cells", 8 );
            tGeneral.put( "thin_wall_share", tShare );
            boost::property_tree::write_xml( "Cantilever_Necks.xml", tInput );

            char  tOption[] = "--check-geometry";
            char  tFile[]   = "Cantilever_Necks.xml";
            char* argv[ 3 ] = { tString1, tOption, tFile };
            REQUIRE( fn_WRK_Workflow_Main_Interface( 3, argv ) == 0 );

            boost::property_tree::ptree tResult;
            boost::property_tree::read_json( "run.json", tResult );
            const boost::property_tree::ptree& tNeck = tResult.get_child( "necks.phases" ).front().second;
            const boost::property_tree::ptree& tWall = tResult.get_child( "walls.phases" ).front().second;

            // Cells of 0.05. The width can come out up to half a cell too small.
            CHECK( tNeck.get< uint >( "phase" ) == 1 );
            CHECK( tNeck.get< uint >( "pieces" ) == 1 );
            CHECK( tNeck.get< real >( "narrowest" ) > 0.32 - 0.025 );
            CHECK( tNeck.get< real >( "narrowest" ) < 0.32 + 1e-3 );
            CHECK( tNeck.get< std::string >( "finding" ).find( "Phase 1 hangs together by a neck" ) == 0 );

            // the strips are walls of fewer than 8 cells, but not 99% of the surface
            CHECK( tWall.count( "finding" ) == ( tShare == 0.0 ? 1 : 0 ) );
        }

        char* argv[ 2 ] = { tString1, tString2 };
        REQUIRE( fn_WRK_Workflow_Main_Interface( 2, argv ) == 0 );

        herr_t           tStatus = 0;
        Matrix< DDRMat > tAnalytical;
        Matrix< DDRMat > tFiniteDifference;

        // The gradients come from the formulas for the objective and the constraint
        hid_t tSweepFile = open_hdf5_file( "Cantilever_From_XML_Sweep.hdf5" );
        for ( const std::string tName : { "objective_gradients", "constraint_gradients" } )
        {
            load_matrix_from_hdf5_file( tSweepFile, tName + " eval_1-1 analytical", tAnalytical, tStatus );
            load_matrix_from_hdf5_file( tSweepFile, tName + " eval_1-1 epsilon_1-1 fd_central", tFiniteDifference, tStatus );

            REQUIRE( tAnalytical.numel() == 3 );
            REQUIRE( tFiniteDifference.numel() == 3 );
            for ( uint iADV = 0; iADV < 3; iADV++ )
            {
                CHECK( tAnalytical( iADV ) == Approx( tFiniteDifference( iADV ) ).epsilon( 1E-5 ).margin( 1E-6 ) );
            }
        }
        close_hdf5_file( tSweepFile );

        uint tIteration = 0;
        while ( std::filesystem::exists( "ADV_Alg_1_Iter_" + std::to_string( tIteration + 1 ) + ".hdf5" ) )
        {
            tIteration++;
        }

        std::vector< real > tADVs;
        std::string         tNames;
        hid_t               tADVFile = open_hdf5_file( "ADV_Alg_1_Iter_" + std::to_string( tIteration ) + ".hdf5" );
        load_vector_from_hdf5_file( tADVFile, "ADVs", tADVs, tStatus );
        load_string_from_hdf5_file( tADVFile, "ADVNames", tNames, tStatus );
        close_hdf5_file( tADVFile );

        CHECK( tNames == "hole_x,hole_y,hole_radius" );
        REQUIRE( tADVs.size() == 3 );

        // Close to the loaded end, where the plate bends least
        CHECK( tADVs[ 0 ] == Approx( 2.34 ).epsilon( 0.03 ) );

        // The center is on the neutral axis. The area is the 0.2 that the volume limit asks for, with straight edges in the cut cells.
        CHECK( tADVs[ 1 ] == Approx( 0.5 ).epsilon( 0.01 ) );
        CHECK( tADVs[ 2 ] == Approx( 0.253 ).epsilon( 0.005 ) );

        // Strain energy in mJ of the last design. The plate without a hole stores 0.277 mJ.
        boost::property_tree::ptree tRun;
        boost::property_tree::read_json( "run.json", tRun );
        const real tStrainEnergy = 1.0e3 * tRun.get_child( "criteria" ).front().second.get_value< real >();
        CHECK( tStrainEnergy == Approx( 0.293 ).epsilon( 0.005 ) );
        CHECK( tStrainEnergy > 0.277 );
    }
}    // namespace exa_cantilever_from_xml
