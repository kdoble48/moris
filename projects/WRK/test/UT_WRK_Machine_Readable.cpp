/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_WRK_Machine_Readable.cpp
 *
 */

#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <sstream>

#include <boost/property_tree/json_parser.hpp>
#include <boost/property_tree/ptree.hpp>

#include "catch.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Library_Factory.hpp"
#include "cl_WRK_Command_Line.hpp"
#include "cl_WRK_Json_Writer.hpp"
#include "cl_WRK_Run_Reporter.hpp"
#include "fn_WRK_Geometry_Check.hpp"
#include "fn_WRK_Parameter_Schema.hpp"
#include "fn_WRK_Narrowest_Neck.hpp"
#include "fn_WRK_Wall_Thickness.hpp"
#include "paths.hpp"

namespace moris::wrk
{
    //--------------------------------------------------------------------------------------------------------------

    using Tree = boost::property_tree::ptree;

    // Parses command line arguments, with the name of the executable added
    static Command_Line parse( const std::vector< const char* >& aArguments )
    {
        std::vector< const char* > tArguments = { "moris" };
        tArguments.insert( tArguments.end(), aArguments.begin(), aArguments.end() );
        return parse_command_line( static_cast< int >( tArguments.size() ), tArguments.data() );
    }

    // Reads a whole file
    static std::string read_file( const std::string& aFile )
    {
        std::stringstream tContent;
        tContent << std::ifstream( aFile ).rdbuf();
        return tContent.str();
    }

    // Parses a JSON string, throws if it is invalid
    static Tree parse_json( const std::string& aJson )
    {
        std::istringstream tStream( aJson );
        Tree               tTree;
        boost::property_tree::read_json( tStream, tTree );
        return tTree;
    }

    // Finds the element of a list which has the given name, throws if there is none
    static const Tree& find_by_name( const Tree& aList, const std::string& aName )
    {
        for ( const auto& iElement : aList )
        {
            if ( iElement.second.get< std::string >( "name" ) == aName )
            {
                return iElement.second;
            }
        }
        throw std::runtime_error( aName + " is not in the list" );
    }

    // Working directory of a test. Different for each processor, as all of them run every test.
    struct Test_Directory
    {
        std::filesystem::path mPath;

        Test_Directory()
                : mPath( std::filesystem::absolute( "machine_readable_test_" + std::to_string( par_rank() ) ) )
        {
            std::filesystem::remove_all( mPath );
            std::filesystem::create_directory( mPath );
        }

        ~Test_Directory()
        {
            std::filesystem::remove_all( mPath );
        }

        std::string write( const std::string& aFile, const std::string& aContent ) const
        {
            std::ofstream( mPath / aFile ) << aContent;
            return ( mPath / aFile ).string();
        }
    };

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK geometry check", "[wrk][machine_readable]" )
    {
        // A plate with a hole, where phase 0 is the hole
        Geometry_Summary tSummary;
        tSummary.mNumberOfDimensions = 3;
        tSummary.mPhases             = { { 0, 0.5 }, { 1, 2.5 } };
        tSummary.mSets               = {
            { "HMR_dummy_n_p1", true, 2.0 },
            { "HMR_dummy_c_p1", true, 0.5 },
            { "SideSet_4_n_p1", false, 1.0 },
            { "SideSet_4_c_p1", false, 0.0 },
            { "iside_b0_1_b1_0_bore", false, 0.0 }
        };

        Module_Parameter_Lists tFEM( Module_Type::FEM );
        auto                   tAddTerm = [ &tFEM ]( const std::string& aName, const std::string& aSets ) {
            tFEM( FEM_Submodule::IWG ).add_parameter_list();
            tFEM( FEM_Submodule::IWG ).set( "IWG_name", aName );
            tFEM( FEM_Submodule::IWG ).set( "mesh_set_names", aSets );
        };
        tAddTerm( "Bulk", "HMR_dummy_n_p1,HMR_dummy_c_p1" );
        tAddTerm( "Support", "SideSet_4_n_p1,SideSet_4_c_p1" );
        tAddTerm( "Ghost", "ghost_p1" );
        tAddTerm( "Of_A_Phase", "" );
        CHECK( find_empty_regions( tSummary, tFEM ).empty() );

        // A load on an empty set, and one on a set that does not exist
        tAddTerm( "Load", "iside_b0_1_b1_0_bore" );
        tAddTerm( "Pressure", "SideSet_4_c_p1,iside_b0_1_b1_0_boer" );
        Vector< std::string > tFindings = find_empty_regions( tSummary, tFEM );
        REQUIRE( tFindings.size() == 2 );
        CHECK( tFindings( 0 ).find( "Load acts on nothing" ) != std::string::npos );
        CHECK( tFindings( 1 ).find( "The mesh does not have iside_b0_1_b1_0_boer" ) != std::string::npos );

        // A phase without any material
        tSummary.mPhases[ 2 ] = 0.0;
        CHECK( find_empty_regions( tSummary, tFEM ).size() == 3 );

        const std::string tText = print_geometry_summary( tSummary );
        CHECK( tText.find( "phase 1: volume 2.5" ) != std::string::npos );
        CHECK( tText.find( "SideSet_4_n_p1: area 1" ) != std::string::npos );
        CHECK( tText.find( "bore" ) == std::string::npos );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK lost features", "[wrk][machine_readable]" )
    {
        // an exact shape without and with lost features, and one that cannot be sampled
        const Vector< Lost_Features > tLost = { { true, 0, 0, 0 }, { true, 4, 1, 2 }, { false, 0, 0, 0 } };

        const Vector< std::string > tDescriptions = describe_lost_features( tLost );
        REQUIRE( tDescriptions.size() == 1 );
        CHECK( tDescriptions( 0 ).find( "Geometry 1 has walls or gaps" ) == 0 );
        CHECK( tDescriptions( 0 ).find( "at 4 cell edges and in 3 cells" ) != std::string::npos );

        CHECK( describe_blind_spots( tLost ).find( "not at all for geometry 2," ) != std::string::npos );
        CHECK( describe_blind_spots( { { true, 0, 0, 0 } } ).find( "not at all" ) == std::string::npos );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK wall thickness", "[wrk][machine_readable]" )
    {
        using Point = std::array< real, 3 >;

        CHECK( get_default_minimum_wall_cells( 1 ) == 4.0 );
        CHECK( get_default_minimum_wall_cells( 2 ) == 2.0 );

        // cells with an edge length of 1; every processor has the same surface
        auto tAddFacet = []( Vector< Wall_Facet >& aFacets, const std::array< Point, 3 >& aCorners, const Point& aNormal ) {
            aFacets.push_back( { 1, aCorners, aNormal, 1.0 } );
        };
        const Point tUp   = { 0.0, 1.0, 0.0 };
        const Point tDown = { 0.0, -1.0, 0.0 };

        SECTION( "Strips in 2D" )
        {
            Vector< Wall_Facet > tFacets;

            // 1.5 cells thick, with the lower surface in two pieces that meet opposite of the middle of the upper one
            tAddFacet( tFacets, { { { 0.0, 1.5, 0.0 }, { 1.0, 1.5, 0.0 } } }, tUp );
            tAddFacet( tFacets, { { { 0.0, 0.0, 0.0 }, { 0.5, 0.0, 0.0 } } }, tDown );
            tAddFacet( tFacets, { { { 0.5, 0.0, 0.0 }, { 1.0, 0.0, 0.0 } } }, tDown );

            // exactly 2 cells thick
            tAddFacet( tFacets, { { { 10.0, 2.0, 0.0 }, { 11.0, 2.0, 0.0 } } }, tUp );
            tAddFacet( tFacets, { { { 10.0, 0.0, 0.0 }, { 11.0, 0.0, 0.0 } } }, tDown );

            // a gap, with the material on the outside
            tAddFacet( tFacets, { { { 20.0, 0.5, 0.0 }, { 21.0, 0.5, 0.0 } } }, tDown );
            tAddFacet( tFacets, { { { 20.0, 0.0, 0.0 }, { 21.0, 0.0, 0.0 } } }, tUp );

            // a corner of 63 degrees
            tAddFacet( tFacets, { { { 30.0, 0.0, 0.0 }, { 31.0, 2.0, 0.0 } } }, { -2.0 / std::sqrt( 5.0 ), 1.0 / std::sqrt( 5.0 ), 0.0 } );
            tAddFacet( tFacets, { { { 30.0, 0.0, 0.0 }, { 31.0, 0.0, 0.0 } } }, tDown );

            Vector< Thin_Walls > tWalls = find_thin_walls( tFacets, { 0, 1 }, 2, 2.0 );
            REQUIRE( tWalls.size() == 2 );
            CHECK( tWalls( 0 ).mSurface == 0.0 );
            CHECK( describe_thin_walls( tWalls( 0 ), 2, 2.0 ).empty() );
            CHECK( tWalls( 1 ).mPhase == 1 );
            CHECK( tWalls( 1 ).mCells == Approx( 1.5 ) );
            CHECK( tWalls( 1 ).mThickness == Approx( 1.5 ) );
            CHECK( tWalls( 1 ).mThinSurface == Approx( 2.0 * par_size() ) );
            CHECK( tWalls( 1 ).mSurface == Approx( ( 7.0 + std::sqrt( 5.0 ) ) * par_size() ) );
            CHECK( describe_thin_walls( tWalls( 1 ), 2, 2.0 ).find( "is 1.5 cells (1.5) thick at (0.5, 1.5)" ) != std::string::npos );

            // a share of the surface may be thinner
            const real tShare = tWalls( 1 ).mThinSurface / tWalls( 1 ).mSurface;
            CHECK( describe_thin_walls( tWalls( 1 ), 2, 2.0, 1.01 * tShare ).empty() );
            CHECK_FALSE( describe_thin_walls( tWalls( 1 ), 2, 2.0, 0.99 * tShare ).empty() );

            // the other strip counts with a higher minimum
            CHECK( find_thin_walls( tFacets, { 1 }, 2, 3.0 )( 0 ).mThinSurface == Approx( 4.0 * par_size() ) );
        }

        SECTION( "Plate in 3D" )
        {
            Vector< Wall_Facet > tFacets;
            tAddFacet( tFacets, { { { 0.0, 0.8, 0.0 }, { 1.0, 0.8, 0.0 }, { 0.0, 0.8, 1.0 } } }, tUp );
            tAddFacet( tFacets, { { { 1.0, 0.8, 1.0 }, { 1.0, 0.8, 0.0 }, { 0.0, 0.8, 1.0 } } }, tUp );
            tAddFacet( tFacets, { { { 0.0, 0.0, 0.0 }, { 1.0, 0.0, 0.0 }, { 1.0, 0.0, 1.0 } } }, tDown );
            tAddFacet( tFacets, { { { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 1.0 }, { 1.0, 0.0, 1.0 } } }, tDown );

            // slivers that the cut leaves at a sharp edge are no wall, alone or next to one
            Vector< Wall_Facet > tSlivers;
            tAddFacet( tSlivers, { { { 5.0, 0.1, 0.0 }, { 5.05, 0.1, 0.0 }, { 5.0, 0.1, 0.05 } } }, tUp );
            tAddFacet( tSlivers, { { { 5.0, 0.0, 0.0 }, { 5.05, 0.0, 0.0 }, { 5.0, 0.0, 0.05 } } }, tDown );
            CHECK( find_thin_walls( tSlivers, { 1 }, 3, 2.0 )( 0 ).mThinSurface == 0.0 );
            tSlivers.append( tFacets );
            CHECK( find_thin_walls( tSlivers, { 1 }, 3, 2.0 )( 0 ).mCells == Approx( 0.8 ) );

            const Thin_Walls tWalls = find_thin_walls( tFacets, { 1 }, 3, 2.0 )( 0 );
            CHECK( tWalls.mCells == Approx( 0.8 ) );
            CHECK( tWalls.mSurface == Approx( 2.0 * par_size() ) );
            CHECK( tWalls.mThinSurface == Approx( 2.0 * par_size() ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK narrowest neck", "[wrk][machine_readable]" )
    {
        using Point = std::array< real, 3 >;

        const uint tDimensions = GENERATE( 2, 3 );

        // Boxes of phase 1, given by two corners, with cells of the length 1. Every processor has a part of them. The boxes only touch at
        // sides across x, so all of their other sides are surface, and those across x where nothing touches them.
        Vector< Wall_Facet >    tFacets;
        Vector< Material_Cell > tCells;
        uint                    tNumFacets = 0;
        const auto              tAddFacet  = [ & ]( const Vector< Point >& aCorners, const Point& aNormal ) {
            for ( uint iPiece = 0; iPiece + tDimensions <= aCorners.size(); iPiece++ )
            {
                if ( (sint)( tNumFacets++ ) % par_size() == par_rank() )
                {
                    tFacets.push_back( { 1, { aCorners( 0 ), aCorners( iPiece + 1 ), tDimensions == 3 ? aCorners( iPiece + 2 ) : Point{} }, aNormal, 1.0, 0 } );
                }
            }
        };

        // one side across x, from y = aLow to y = aHigh and with the depth 3 along z
        const auto tAddEnd = [ & ]( real aX, real aLow, real aHigh, real aSign ) {
            const Vector< Point > tCorners = { { aX, aLow, 0.0 }, { aX, aHigh, 0.0 }, { aX, aHigh, 3.0 }, { aX, aLow, 3.0 } };
            tAddFacet( tDimensions == 2 ? Vector< Point >{ tCorners( 0 ), tCorners( 1 ) } : tCorners, { aSign, 0.0, 0.0 } );
        };
        const auto tAddBox = [ & ]( real aStart, real aEnd, real aLow, real aHigh ) {
            for ( const real iY : { aLow, aHigh } )
            {
                const Vector< Point > tCorners = { { aStart, iY, 0.0 }, { aEnd, iY, 0.0 }, { aEnd, iY, 3.0 }, { aStart, iY, 3.0 } };
                tAddFacet( tDimensions == 2 ? Vector< Point >{ tCorners( 0 ), tCorners( 1 ) } : tCorners, { 0.0, iY == aLow ? -1.0 : 1.0, 0.0 } );
            }
            if ( tDimensions == 3 )
            {
                for ( const real iZ : { 0.0, 3.0 } )
                {
                    tAddFacet( { { aStart, aLow, iZ }, { aEnd, aLow, iZ }, { aEnd, aHigh, iZ }, { aStart, aHigh, iZ } }, { 0.0, 0.0, iZ == 0.0 ? -1.0 : 1.0 } );
                }
            }
            if ( par_rank() == par_size() - 1 )
            {
                Material_Cell tCell{ 1, {} };
                for ( const real iX : { aStart, aEnd } )
                {
                    for ( const real iY : { aLow, aHigh } )
                    {
                        for ( const real iZ : { 0.0, 3.0 } )
                        {
                            if ( tDimensions == 3 or iZ == 0.0 )
                            {
                                tCell.mCorners.push_back( { iX, iY, iZ } );
                            }
                        }
                    }
                }
                tCells.push_back( tCell );
            }
        };

        // two blocks
        tAddEnd( 0.0, 0.0, 3.0, -1.0 );
        tAddBox( 0.0, 3.0, 0.0, 3.0 );
        tAddBox( 5.0, 8.0, 0.0, 3.0 );
        tAddEnd( 8.0, 0.0, 3.0, 1.0 );

        SECTION( "Joined by a neck" )
        {
            const real tWidth = GENERATE( 0.75, 1.0, 1.6 );
            const real tLow   = 1.4;
            tAddBox( 3.0, 5.0, tLow, tLow + tWidth );
            for ( const real iX : { 3.0, 5.0 } )
            {
                tAddEnd( iX, 0.0, tLow, iX == 3.0 ? 1.0 : -1.0 );
                tAddEnd( iX, tLow + tWidth, 3.0, iX == 3.0 ? 1.0 : -1.0 );
            }

            const Narrowest_Neck tNeck = find_narrowest_necks( tFacets, tCells, { 1 }, tDimensions, 2.0 )( 0 );
            CHECK( tNeck.mPhase == 1 );
            CHECK( tNeck.mPieces == 1 );
            CHECK( tNeck.mCells <= tWidth + 1e-6 );
            CHECK( tNeck.mCells > tWidth - 0.35 );
            CHECK( tNeck.mWidth == Approx( tNeck.mCells ) );
            CHECK( tNeck.mPosition[ 0 ] > 2.9 );
            CHECK( tNeck.mPosition[ 0 ] < 5.1 );
            CHECK( tNeck.mPosition[ 1 ] == Approx( tLow + 0.5 * tWidth ).margin( 0.2 ) );
            CHECK( describe_neck( tNeck, tDimensions, 2.0 ).find( "Phase 1 hangs together by a neck that is only" ) == 0 );
            CHECK( describe_neck( tNeck, tDimensions, 0.4 ).empty() );

            // half of it, if the lower side of the neck is a side of the domain
            CHECK( not tNeck.mIsAtSide );
            for ( Wall_Facet& iFacet : tFacets )
            {
                if ( iFacet.mCorners[ 0 ][ 1 ] == tLow and iFacet.mCorners[ 1 ][ 1 ] == tLow )
                {
                    iFacet.mNeighbor = MORIS_UINT_MAX;
                }
            }
            const Narrowest_Neck tHalf = find_narrowest_necks( tFacets, tCells, { 1 }, tDimensions, 2.0 )( 0 );
            CHECK( tHalf.mCells == tNeck.mCells );
            CHECK( tHalf.mIsAtSide );
            CHECK( describe_neck( tHalf, tDimensions, 2.0 ).find( "symmetry plane" ) != std::string::npos );

            // wider necks than asked for are not found
            CHECK( find_narrowest_necks( tFacets, tCells, { 1 }, tDimensions, 0.4 )( 0 ).mCells == MORIS_REAL_MAX );
        }

        SECTION( "Too large" )
        {
            // two small cells far from each other
            Vector< Wall_Facet >    tFar;
            Vector< Material_Cell > tFarCells;
            for ( const real iX : { 0.0, 1.0e8 } )
            {
                tFar.push_back( { 1, { { { iX, 0.0, 0.0 }, { iX, 1.0, 0.0 }, { iX, 0.0, 1.0 } } }, { -1.0, 0.0, 0.0 }, 1.0, 0 } );
                tFarCells.push_back( { 1, { { iX, 0.0, 0.0 }, { iX + 1.0, 0.0, 0.0 }, { iX, 1.0, 0.0 }, { iX, 0.0, 1.0 } } } );
            }
            const Narrowest_Neck tNeck = find_narrowest_necks( tFar, tFarCells, { 1 }, tDimensions, 2.0 )( 0 );
            CHECK( tNeck.mSamples > 1.0e8 );
            CHECK( describe_neck( tNeck, tDimensions, 2.0 ).find( "Phase 1 is too large" ) == 0 );
        }

        SECTION( "Joined almost as wide as they are" )
        {
            tAddBox( 3.0, 5.0, 0.1, 3.0 );
            for ( const real iX : { 3.0, 5.0 } )
            {
                tAddEnd( iX, 0.0, 0.1, iX == 3.0 ? 1.0 : -1.0 );
            }
            const Narrowest_Neck tNeck = find_narrowest_necks( tFacets, tCells, { 1 }, tDimensions, 4.0 )( 0 );
            CHECK( tNeck.mPieces == 1 );
            CHECK( tNeck.mCells == MORIS_REAL_MAX );
        }

        SECTION( "Loose" )
        {
            tAddEnd( 3.0, 0.0, 3.0, 1.0 );
            tAddEnd( 5.0, 0.0, 3.0, -1.0 );
            const Vector< Narrowest_Neck > tNecks = find_narrowest_necks( tFacets, tCells, { 1, 2 }, tDimensions, 2.0 );
            CHECK( tNecks( 0 ).mPieces == 2 );
            CHECK( tNecks( 0 ).mCells == MORIS_REAL_MAX );
            CHECK( describe_neck( tNecks( 0 ), tDimensions, 2.0 ) == "Phase 1 is in 2 loose pieces." );

            // a phase without material
            CHECK( tNecks( 1 ).mPieces == 0 );
            CHECK( describe_neck( tNecks( 1 ), tDimensions, 2.0 ).empty() );
        }

        SECTION( "Material in simplices" )
        {
            // a triangle or a tetrahedron, which holds together
            Vector< Material_Cell > tSimplex = { { 3, { { 0.0, 0.0, 0.0 }, { 4.0, 0.0, 0.0 }, { 0.0, 4.0, 0.0 } } } };
            if ( tDimensions == 3 )
            {
                tSimplex( 0 ).mCorners.push_back( { 0.0, 0.0, 4.0 } );
            }
            const Vector< Wall_Facet > tSide = { { 3, { { { 0.0, 0.0, 0.0 }, { 4.0, 0.0, 0.0 }, { 0.0, 0.0, 4.0 } } }, { 0.0, -1.0, 0.0 }, 1.0 } };
            const Narrowest_Neck       tNeck = find_narrowest_necks( tSide, tSimplex, { 3 }, tDimensions, 2.0 )( 0 );
            CHECK( tNeck.mPieces == 1 );
            CHECK( tNeck.mCells == MORIS_REAL_MAX );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK command line", "[wrk][machine_readable]" )
    {
        SECTION( "Input files and options" )
        {
            Command_Line tOptions = parse( { "--check", "--status", "status.jsonl", "input.so", "input.xml" } );
            CHECK( tOptions.mError == "" );
            CHECK( tOptions.mCheck );
            CHECK_FALSE( tOptions.mMeshgen );
            CHECK_FALSE( tOptions.mCheckGeometry );
            CHECK( parse( { "--check-geometry", "input.so" } ).mCheckGeometry );
            CHECK( tOptions.mStatusFile == "status.jsonl" );
            CHECK( tOptions.mSoFile == "input.so" );
            CHECK( tOptions.mXmlFile == "input.xml" );
        }

        SECTION( "Existing command lines" )
        {
            CHECK( parse( { "./input.so" } ).mSoFile == "./input.so" );
            CHECK( parse( { "input.XML" } ).mXmlFile == "input.XML" );
            CHECK( parse( { "--meshgen", "input.xml" } ).mMeshgen );
            CHECK( parse( { "-mg", "input.xml" } ).mMeshgen );
            CHECK( parse( { "-p", "-ol", "log.txt", "-sl", "1", "-do", "2", "input.so" } ).mError == "" );
            CHECK( parse( { "--outputlog", "log.xml", "input.so" } ).mXmlFile == "" );

            Command_Line tOptions = parse( { "--perf-level", "-1", "--perf-report", "perf.json", "input.so" } );
            CHECK( tOptions.mError == "" );
            CHECK( tOptions.mPerfLevelSet );
            CHECK( tOptions.mPerfLevel == -1 );
            CHECK( tOptions.mPerfFile == "perf.json" );

            // stray arguments are still ignored, but known
            tOptions = parse( { "input.so", "something" } );
            CHECK( tOptions.mError == "" );
            REQUIRE( tOptions.mIgnoredArguments.size() == 1 );
            CHECK( tOptions.mIgnoredArguments( 0 ) == "something" );
        }

        SECTION( "Help is given even if something else is wrong" )
        {
            CHECK( parse( { "--help" } ).mHelp );
            CHECK( parse( { "-h" } ).mError == "" );
            CHECK( parse( { "input.so", "--help", "--unknown" } ).mError == "" );
        }

        SECTION( "Errors" )
        {
            CHECK( parse( {} ).mError != "" );
            CHECK( parse( { "--check" } ).mError != "" );
            CHECK( parse( { "--check-geometry" } ).mError != "" );
            CHECK( parse( { "--check-geometry", "--check", "input.so" } ).mError != "" );
            CHECK( parse( { "--check-geometry", "--meshgen", "input.xml" } ).mError != "" );
            CHECK( parse( { "--chekc", "input.so" } ).mError.find( "--chekc" ) != std::string::npos );
            CHECK( parse( { "one.so", "two.so" } ).mError != "" );
            CHECK( parse( { "one.xml", "two.xml" } ).mError != "" );
            CHECK( parse( { "input.so", "--status" } ).mError != "" );
            CHECK( parse( { "--status", "--check", "input.so" } ).mError != "" );
            CHECK( parse( { "input.so", "--perf-level", "high" } ).mError != "" );
            CHECK( parse( { "--schema" } ).mError != "" );
            CHECK( parse( { "--schema", "schema.json", "input.so" } ).mError != "" );
        }

        SECTION( "Schema needs no input file" )
        {
            Command_Line tOptions = parse( { "--schema", "schema.json" } );
            CHECK( tOptions.mError == "" );
            CHECK( tOptions.mSchemaFile == "schema.json" );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK JSON writer", "[wrk][machine_readable]" )
    {
        std::ostringstream tStream;

        SECTION( "Values keep their type" )
        {
            Json_Writer( tStream )
                    .begin_object()
                    .entry( "string", "1" )
                    .entry( "bool", true )
                    .entry( "uint", uint( 3 ) )
                    .entry( "int", sint( -3 ) )
                    .entry( "real", 0.1 )
                    .entry( "whole", 2.0 )
                    .entry( "nan", std::numeric_limits< real >::quiet_NaN() )
                    .entry( "infinity", std::numeric_limits< real >::infinity() )
                    .entry( "list", Vector< uint >( { 1, 2 } ) )
                    .entry( "empty", Vector< real >() )
                    .end_object();
            CHECK( tStream.str() == R"({"string":"1","bool":true,"uint":3,"int":-3,"real":0.1,"whole":2.0,"nan":null,"infinity":null,"list":[1,2],"empty":[]})" );
        }

        SECTION( "Special characters" )
        {
            const std::string tString = "quote \" backslash \\ line\nbreak tab\t bell\a";
            Json_Writer( tStream ).begin_object().entry( tString, tString ).end_object();
            CHECK( tStream.str().find( '\n' ) == std::string::npos );

            Tree tTree = parse_json( tStream.str() );
            REQUIRE( tTree.size() == 1 );
            CHECK( tTree.front().first == tString );
            CHECK( tTree.front().second.data() == tString );
        }

        SECTION( "Real values are not rounded" )
        {
            const real tValue = 1.0 / 3.0;
            Json_Writer( tStream ).value( tValue );
            CHECK( std::stod( tStream.str() ) == tValue );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK output identification", "[wrk][machine_readable]" )
    {
        Run_Output tOutput;

        CHECK( identify_output( "mesh.exo", 4, tOutput ) );
        CHECK( tOutput.mKind == "exodus" );
        CHECK( tOutput.mIteration == 4 );

        CHECK( identify_output( "mesh.exo.e-s.0012", 4, tOutput ) );
        CHECK( tOutput.mKind == "exodus" );
        CHECK( tOutput.mIteration == 12 );

        CHECK( identify_output( "mesh.exo.2.1", 0, tOutput ) );
        CHECK( tOutput.mKind == "exodus" );

        CHECK( identify_output( "restart.hdf5", 0, tOutput ) );
        CHECK( tOutput.mKind == "hdf5" );

        CHECK( identify_output( "surface.vtk", 0, tOutput ) );
        CHECK( tOutput.mKind == "vtk" );

        CHECK_FALSE( identify_output( "input.xml", 0, tOutput ) );
        CHECK_FALSE( identify_output( "exo", 0, tOutput ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK run reporter", "[wrk][machine_readable]" )
    {
        Test_Directory    tDirectory;
        const std::string tStatusFile = ( tDirectory.mPath / "status.jsonl" ).string();
        const std::string tRunFile    = ( tDirectory.mPath / "run.json" ).string();

        // left over from before the run
        tDirectory.write( "run.json", "old" );
        tDirectory.write( "old.exo", "old" );
        tDirectory.write( "overwritten.exo", "old" );

        SECTION( "Successful run" )
        {
            {
                Run_Reporter tReporter( tStatusFile, tRunFile, true );
                CHECK_FALSE( std::filesystem::exists( tRunFile ) );

                tReporter.start( "run", { "input.xml" }, 1 );
                tReporter.add_output_directories( { tDirectory.mPath.string(), tDirectory.mPath.string() + "/" } );
                tReporter.set_criteria_names( { "Volume", "Energy" } );
                tReporter.stage( "HMR", "Refinement", "Perform" );
                tReporter.stage( "HMR", "Mesh", "Create" );
                tReporter.stage( "GEN", "Engine", "Create" );
                tReporter.criteria( 0, { 1.0, 0.5 } );
                tReporter.set_design_variables( { "radius", "", "wall" }, { 0.5, 7.0, 0.1, 8.0 } );
                tReporter.criteria( 1, { 2.0, 0.25 } );
                tDirectory.write( "new.exo.e-s.0001", "new" );
                tDirectory.write( "overwritten.exo", "something longer" );
                tDirectory.write( "notes.txt", "not an output" );
                tReporter.finish( Exit_Code::SUCCESS );
            }

            // Status has one JSON object per line
            std::istringstream         tStatus( read_file( tStatusFile ) );
            std::vector< std::string > tEvents;
            for ( std::string tLine; std::getline( tStatus, tLine ); )
            {
                tEvents.push_back( parse_json( tLine ).get< std::string >( "event" ) );
            }
            CHECK( tEvents == std::vector< std::string >( { "start", "stage", "stage", "iteration", "criteria", "iteration", "criteria", "finish" } ) );

            // Result, checked as a string first since the parser does not distinguish types
            const std::string tRun = read_file( tRunFile );
            CHECK( tRun.find( "\"exit_code\": 0" ) != std::string::npos );
            Tree tTree = parse_json( tRun );
            CHECK( tTree.get< std::string >( "status" ) == "ok" );
            CHECK( tTree.get_child( "criteria" ).size() == 2 );
            CHECK( tTree.get_child( "criteria" ).front().second.get_value< real >() == 2.0 );
            CHECK( tTree.get_child( "criteria_names" ).front().second.data() == "Volume" );
            REQUIRE( tTree.get_child( "design_variables" ).size() == 2 );
            CHECK( tTree.get_child( "design_variables" ).back().second.get_value< real >() == 0.1 );
            CHECK( tTree.get_child( "design_variable_names" ).back().second.data() == "wall" );

            const Tree& tOutputs = tTree.get_child( "outputs" );
            REQUIRE( tOutputs.size() == 2 );
            CHECK( tOutputs.front().second.get< std::string >( "path" ) == "new.exo.e-s.0001" );
            CHECK( tOutputs.front().second.get< uint >( "iteration" ) == 1 );
            CHECK( tOutputs.back().second.get< std::string >( "path" ) == "overwritten.exo" );
        }

        SECTION( "Failure" )
        {
            try
            {
                Run_Reporter tReporter( tStatusFile, tRunFile, true );
                tReporter.start( "run", { "input.xml" }, 1 );
                tReporter.set_failure_code( Exit_Code::RUN_ERROR );
                throw std::runtime_error( "test" );
            } catch ( const std::runtime_error& )
            {
            }

            Tree tTree = parse_json( read_file( tRunFile ) );
            CHECK( tTree.get< std::string >( "status" ) == "failed" );
            CHECK( tTree.get< int >( "exit_code" ) == 4 );
            CHECK( read_file( tStatusFile ).find( "\"event\":\"finish\"" ) != std::string::npos );
        }

        SECTION( "Only the writer touches files" )
        {
            Run_Reporter tReporter( tStatusFile, tRunFile, false );
            tReporter.start( "run", { "input.xml" }, 2 );
            tReporter.criteria( 0, { 1.0 } );
            tReporter.finish( Exit_Code::SUCCESS );
            CHECK( read_file( tRunFile ) == "old" );
            CHECK_FALSE( std::filesystem::exists( tStatusFile ) );
        }

        SECTION( "Status of several runs is appended" )
        {
            for ( uint iRun = 0; iRun < 2; iRun++ )
            {
                Run_Reporter tReporter( tStatusFile, "", true );
                tReporter.start( "check", { "input.xml" }, 1 );
                tReporter.finish( Exit_Code::SUCCESS );
            }
            const std::string tStatus = read_file( tStatusFile );
            CHECK( std::count( tStatus.begin(), tStatus.end(), '\n' ) == 4 );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK parameter schema", "[wrk][machine_readable]" )
    {
        std::ostringstream tStream;
        write_parameter_schema( tStream );
        const Tree  tSchema  = parse_json( tStream.str() );
        const Tree& tModules = tSchema.get_child( "modules" );

        SECTION( "Complete" )
        {
            CHECK( tSchema.get< std::string >( "schema" ) == "moris-parameters/1" );
            CHECK( tModules.size() == static_cast< uint >( Module_Type::END_ENUM ) );
            for ( const auto& iModule : tModules )
            {
                for ( const auto& iSubmodule : iModule.second.get_child( "submodules" ) )
                {
                    CHECK( iSubmodule.second.get_child( "variants" ).size() > 0 );
                    for ( const auto& iVariant : iSubmodule.second.get_child( "variants" ) )
                    {
                        // names must be unique
                        std::set< std::string > tNames;
                        for ( const auto& iParameter : iVariant.second.get_child( "parameters" ) )
                        {
                            CHECK( tNames.insert( iParameter.second.get< std::string >( "name" ) ).second );
                            CHECK( iParameter.second.count( "type" ) == 1 );
                            CHECK( iParameter.second.count( "default" ) == 1 );
                        }
                    }
                }
            }
        }

        SECTION( "Parameters" )
        {
            const Tree& tGEN = find_by_name( tModules, "GEN" ).get_child( "submodules" );

            // Enum with its names
            const Tree& tFEM  = find_by_name( tModules, "FEM" ).get_child( "submodules" );
            const Tree& tIWG  = find_by_name( find_by_name( tFEM, "IWG" ).get_child( "variants" ), "IWG" );
            const Tree& tType = find_by_name( tIWG.get_child( "parameters" ), "IWG_type" );
            CHECK( tType.get< std::string >( "type" ) == "enum" );
            CHECK( tType.get< std::string >( "default" ) == "0" );
            CHECK( tType.get< std::string >( "default_name" ) == tType.get_child( "allowed" ).front().second.data() );
            CHECK( tType.get_child( "allowed" ).size() > 1 );

            // Variant with its selector
            const Tree& tLevelSet = find_by_name( find_by_name( tGEN, "GEOMETRIES" ).get_child( "variants" ), "LEVEL_SET_CIRCLE" );
            CHECK( tLevelSet.get< bool >( "xml_supported" ) );
            CHECK( tLevelSet.get< std::string >( "xml_selector.field_type" ) == find_by_name( tLevelSet.get_child( "parameters" ), "field_type" ).get< std::string >( "default" ) );

            // Design variable
            CHECK( find_by_name( tLevelSet.get_child( "parameters" ), "radius" ).get< std::string >( "type" ) == "design_variable" );
        }

        SECTION( "Sample is up to date" )
        {
            // To update the sample, copy the generated file to projects/WRK/test/data
            std::ostringstream tSampleStream;
            write_parameter_schema( tSampleStream, { Module_Type::HMR, Module_Type::GEN } );
            const std::string tGenerated = tSampleStream.str();

            if ( tGenerated != read_file( get_base_moris_dir() + "/projects/WRK/test/data/moris_schema_gen_hmr.json" ) )
            {
                if ( par_rank() == 0 )
                {
                    std::ofstream( "moris_schema_gen_hmr.json" ) << tGenerated;
                }
                FAIL( "The sample schema differs from the parameter lists. The current schema is in moris_schema_gen_hmr.json." );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "WRK ignored XML entries", "[wrk][machine_readable]" )
    {
        Test_Directory    tDirectory;
        const std::string tFile = tDirectory.write( "input.xml",
                "<?xml version=\"1.0\"?>\n"
                "<ParameterLists>\n"
                "  <!-- comment -->\n"
                "  <HMR>\n"
                "    <GENERAL><General><refinement_buffer>1</refinement_buffer><refinment_buffer>1</refinment_buffer></General></GENERAL>\n"
                "  </HMR>\n"
                "  <GEN>\n"
                "    <GEOMETRIES>\n"
                "      <Geometry><field_type>3</field_type><radius>0.5</radius><radus>0.5</radus></Geometry>\n"
                "      <Geometri/>\n"
                "    </GEOMETRIES>\n"
                "  </GEN>\n"
                "  <FEM>\n"
                "    <IWG><IWG><IWG_type>2</IWG_type></IWG></IWG>\n"
                "  </FEM>\n"
                "  <HRM/>\n"
                "</ParameterLists>\n" );

        Library_Factory tFactory;
        auto            tLibrary = tFactory.create_Library( Library_Type::STANDARD );
        tLibrary->load_parameter_list( tFile, File_Type::XML_FILE );
        tLibrary->finalize();

        const Vector< std::string > tFindings = find_ignored_xml_entries( tFile, tLibrary->get_parameter_lists() );
        auto                        tContains = [ &tFindings ]( const std::string& aText ) {
            return std::any_of( tFindings.begin(), tFindings.end(), [ &aText ]( const std::string& aFinding ) {
                return aFinding.find( aText ) != std::string::npos;
            } );
        };
        CHECK( tFindings.size() == 4 );
        CHECK( tContains( "refinment_buffer" ) );
        CHECK( tContains( "radus" ) );
        CHECK( tContains( "Geometri," ) );
        CHECK( tContains( "HRM" ) );

        // everything else has been read, including the enum
        CHECK( tLibrary->get_parameters_for_module( Module_Type::GEN )( GEN::GEOMETRIES )( 0 ).get< Design_Variable >( "radius" ).get_value() == 0.5 );
        CHECK( tLibrary->get_parameters_for_module( Module_Type::FEM )( FEM::IWG )( 0 ).get< uint >( "IWG_type" ) == 2 );
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
