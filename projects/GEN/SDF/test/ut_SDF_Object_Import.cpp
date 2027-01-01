/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_SDF_Object_Import.cpp
 *
 */

#include <catch.hpp>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <unistd.h>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "paths.hpp"

#include "cl_SDF_Object.hpp"
#include "fn_SDF_Raycast.hpp"

namespace moris::sdf
{
    namespace
    {
        // File which is removed at the end of the scope. The process id keeps parallel tests apart.
        struct Temporary_File
        {
            std::filesystem::path mPath;

            Temporary_File(
                    const std::string& aName,
                    const std::string& aContent )
                    : mPath( std::filesystem::temp_directory_path() / ( "moris_" + std::to_string( getpid() ) + "_" + aName ) )
            {
                std::ofstream( mPath, std::ios::binary ) << aContent;
            }

            ~Temporary_File()
            {
                std::filesystem::remove( mPath );
            }
        };

        Object
        load(
                const std::string&    aName,
                const std::string&    aContent,
                const Vector< real >& aOffsets = { 0, 0, 0 },
                const Vector< real >& aScale   = { 1.0, 1.0, 1.0 } )
        {
            Temporary_File tFile( aName, aContent );
            return Object( tFile.mPath.string(), aOffsets, aScale );
        }

        //-------------------------------------------------------------------------------

        // unit cube
        const std::string gCubeVertices =
                "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\n"
                "v 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\n";

        // corners of the sides, counter-clockwise from the outside
        using Side                             = std::array< int, 4 >;
        const std::array< Side, 6 > gCubeSides = { { { 1, 4, 3, 2 }, { 5, 6, 7, 8 }, { 1, 2, 6, 5 }, { 2, 3, 7, 6 }, { 3, 4, 8, 7 }, { 4, 1, 5, 8 } } };

        // the cube as triangles, with a suffix for every index and a shift of the indices
        std::string
        cube_triangles(
                const std::string& aSuffix     = "",
                int                aIndexShift = 0 )
        {
            std::string tFaces;
            for ( const Side& iSide : gCubeSides )
            {
                for ( int iTriangle = 0; iTriangle < 2; iTriangle++ )
                {
                    tFaces += "f";
                    for ( int iCorner : { 0, iTriangle + 1, iTriangle + 2 } )
                    {
                        tFaces += " " + std::to_string( iSide[ iCorner ] + aIndexShift ) + aSuffix;
                    }
                    tFaces += "\n";
                }
            }
            return tFaces;
        }

        std::string
        cube_quads( const std::string& aSuffix = "" )
        {
            std::string tFaces;
            for ( const Side& iSide : gCubeSides )
            {
                tFaces += "f";
                for ( int iCorner : iSide )
                {
                    tFaces += " " + std::to_string( iCorner ) + aSuffix;
                }
                tFaces += "\n";
            }
            return tFaces;
        }

        //-------------------------------------------------------------------------------

        std::string
        replace_all( std::string aString, const std::string& aOld, const std::string& aNew )
        {
            for ( size_t tPosition = 0; ( tPosition = aString.find( aOld, tPosition ) ) != std::string::npos; tPosition += aNew.size() )
            {
                aString.replace( tPosition, aOld.size(), aNew );
            }
            return aString;
        }

        std::string
        to_ascii_stl( Object& aObject )
        {
            std::string tContent = "solid cube with a facet and a vertex in its name\n";
            for ( uint iFacet = 0; iFacet < aObject.get_num_facets(); iFacet++ )
            {
                Matrix< DDRMat > tCoordinates = aObject.get_facet( iFacet ).get_vertex_coords();
                tContent += "  facet normal 0 0 0\n    outer loop\n";
                for ( uint iVertex = 0; iVertex < 3; iVertex++ )
                {
                    char tLine[ 200 ];
                    std::snprintf( tLine, sizeof( tLine ), "      vertex %.9e %.9e %.9e\n", tCoordinates( iVertex, 0 ), tCoordinates( iVertex, 1 ), tCoordinates( iVertex, 2 ) );
                    tContent += tLine;
                }
                tContent += "    endloop\n  endfacet\n";
            }
            return tContent + "endsolid cube\n";
        }

        std::string
        to_binary_stl( Object& aObject, std::string aHeader = "" )
        {
            aHeader.resize( 80, '\0' );
            uint32_t tNumTriangles = aObject.get_num_facets();
            aHeader.append( reinterpret_cast< const char* >( &tNumTriangles ), 4 );
            for ( uint iFacet = 0; iFacet < tNumTriangles; iFacet++ )
            {
                Matrix< DDRMat >        tCoordinates = aObject.get_facet( iFacet ).get_vertex_coords();
                std::array< float, 12 > tValues      = {};
                for ( uint iValue = 0; iValue < 9; iValue++ )
                {
                    tValues[ iValue + 3 ] = tCoordinates( iValue / 3, iValue % 3 );
                }
                aHeader.append( reinterpret_cast< const char* >( tValues.data() ), sizeof( tValues ) );
                aHeader.append( 2, '\0' );
            }
            return aHeader;
        }

        //-------------------------------------------------------------------------------

        real
        max_facet_difference( Object& aFirst, Object& aSecond )
        {
            REQUIRE( aFirst.get_num_facets() == aSecond.get_num_facets() );
            real tDifference = 0.0;
            for ( uint iFacet = 0; iFacet < aFirst.get_num_facets(); iFacet++ )
            {
                Matrix< DDRMat > tFirst  = aFirst.get_facet( iFacet ).get_vertex_coords();
                Matrix< DDRMat > tSecond = aSecond.get_facet( iFacet ).get_vertex_coords();
                for ( uint iVertex = 0; iVertex < tFirst.n_rows(); iVertex++ )
                {
                    for ( uint iAxis = 0; iAxis < tFirst.n_cols(); iAxis++ )
                    {
                        tDifference = std::max( tDifference, std::abs( tFirst( iVertex, iAxis ) - tSecond( iVertex, iAxis ) ) );
                    }
                }
            }
            return tDifference;
        }

        real
        compute_volume( Object& aObject )
        {
            real tVolume = 0.0;
            for ( uint iFacet = 0; iFacet < aObject.get_num_facets(); iFacet++ )
            {
                Matrix< DDRMat > tX = aObject.get_facet( iFacet ).get_vertex_coords();
                tVolume += ( tX( 0, 0 ) * ( tX( 1, 1 ) * tX( 2, 2 ) - tX( 1, 2 ) * tX( 2, 1 ) )
                                   + tX( 0, 1 ) * ( tX( 1, 2 ) * tX( 2, 0 ) - tX( 1, 0 ) * tX( 2, 2 ) )
                                   + tX( 0, 2 ) * ( tX( 1, 0 ) * tX( 2, 1 ) - tX( 1, 1 ) * tX( 2, 0 ) ) )
                         / 6.0;
            }
            return tVolume;
        }

        uint
        count_vertices( const Object& aObject, uint aNumFacets )
        {
            moris_index tMaxIndex = -1;
            for ( uint iFacet = 0; iFacet < aNumFacets; iFacet++ )
            {
                Matrix< IndexMat > tIndices = aObject.get_nodes_connected_to_element_loc_inds( iFacet );
                for ( uint iVertex = 0; iVertex < tIndices.numel(); iVertex++ )
                {
                    tMaxIndex = std::max( tMaxIndex, tIndices( iVertex ) );
                }
            }
            return tMaxIndex + 1;
        }
    }    // namespace

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: one cube in every format", "[gen],[sdf],[object import]" )
    {
        Object tReference = load( "reference.obj", gCubeVertices + cube_triangles() );
        REQUIRE( tReference.get_dimension() == 3 );
        REQUIRE( tReference.get_num_facets() == 12 );
        REQUIRE( compute_volume( tReference ) == Approx( 1.0 ) );

        // every face with its own vertices, as in exports with split normals
        std::string tSplitVertices;
        for ( const Side& iSide : gCubeSides )
        {
            for ( int iCorner : iSide )
            {
                int tLine = 0;
                for ( size_t tStart = 0; tStart < gCubeVertices.size(); tStart = gCubeVertices.find( '\n', tStart ) + 1 )
                {
                    if ( ++tLine == iCorner )
                    {
                        tSplitVertices += gCubeVertices.substr( tStart, gCubeVertices.find( '\n', tStart ) - tStart + 1 );
                    }
                }
            }
            tSplitVertices += "f -4 -3 -2 -1\n";
        }

        // name of the file and its content
        Vector< std::pair< std::string, std::string > > tVariants = {
            { "texture.obj", gCubeVertices + "vt 0 0\n" + cube_triangles( "/1" ) },
            { "normal.obj", gCubeVertices + "vn 0 0 1\n" + cube_triangles( "//1" ) },
            { "texture_normal.obj", gCubeVertices + "vt 0 0\nvn 0 0 1\n" + cube_triangles( "/1/1" ) },
            { "relative.obj", gCubeVertices + cube_triangles( "", -9 ) },
            { "quads.obj", gCubeVertices + cube_quads() },
            { "quads_texture_normal.obj", gCubeVertices + "vt 0 0\nvn 0 0 1\n" + cube_quads( "/1/1" ) },
            { "faces_first.obj", cube_quads() + gCubeVertices },
            { "split_vertices.obj", tSplitVertices },
            { "windows.obj", replace_all( gCubeVertices + cube_triangles(), "\n", "\r\n" ) },
            { "whitespace.obj", replace_all( replace_all( gCubeVertices + cube_triangles(), " ", " \t  " ), "\n", "  \n" ) },
            { "comments.obj", "# cube\nmtllib a.mtl\no cube\ns off\n" + replace_all( gCubeVertices + cube_triangles(), "\n", " # comment\n" ) },
            { "colors.obj", replace_all( gCubeVertices, "\n", " 0.5 0.5 0.5\n" ) + cube_triangles() },
            { "continued.obj", gCubeVertices + replace_all( cube_quads(), "f ", "f \\\n" ) },
            { "no_final_newline.OBJ", ( gCubeVertices + cube_quads() ).substr( 0, ( gCubeVertices + cube_quads() ).size() - 1 ) },
            { "ascii.stl", to_ascii_stl( tReference ) },
            { "ascii_windows.stl", replace_all( to_ascii_stl( tReference ), "\n", "\r\n" ) },
            { "binary.stl", to_binary_stl( tReference ) },
            { "binary_solid.STL", to_binary_stl( tReference, "solid facet vertex" ) }
        };

        for ( const auto& [ tName, tContent ] : tVariants )
        {
            INFO( tName );
            Object tObject = load( tName, tContent );
            CHECK( max_facet_difference( tReference, tObject ) == 0.0 );
            CHECK( tObject.get_import_report().is_watertight() );
            CHECK_FALSE( tObject.get_import_report().mIsInverted );
            CHECK( count_vertices( tObject, tObject.get_num_facets() ) == 8 );
        }
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: files written by Blender", "[gen],[sdf],[object import]" )
    {
        for ( const std::string tName : { "cube_blender.obj", "cube_ascii.stl", "cube_binary.stl" } )
        {
            INFO( tName );
            Object tObject( get_base_moris_dir() + "projects/GEN/SDF/test/data/" + tName );
            CHECK( tObject.get_num_facets() == 12 );
            CHECK( count_vertices( tObject, 12 ) == 8 );
            CHECK( compute_volume( tObject ) == Approx( 1.0 ) );
            CHECK( tObject.get_import_report().is_watertight() );

            // both as column and as row, away from edges
            CHECK( tObject.compute_signed_distance( { { 0.5 }, { 0.4 }, { 0.1 } } ) == Approx( -0.1 ) );
            CHECK( tObject.compute_signed_distance( { { 0.45, 0.55, 1.5 } } ) == Approx( 0.5 ) );
            CHECK( tObject.compute_signed_distance( { { 4.0, 5.0, 0.3 } } ) == Approx( 5.0 ) );
        }
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: coordinates", "[gen],[sdf],[object import]" )
    {
        SECTION( "Coordinates are read in double precision" )
        {
            Object tObject = load( "precision.obj", "v 0.1234567890123 0 0\nv 1 0 0\nv 0 1 0\nf 1 2 3\n" );
            CHECK( tObject.get_facet( 0 ).get_vertex_coords()( 0, 0 ) == 0.1234567890123 );
        }

        SECTION( "Offset and scale apply to all formats" )
        {
            Object         tReference = load( "reference.obj", gCubeVertices + cube_triangles() );
            Vector< real > tOffset    = { 1.0, -2.0, 3.0 };
            Vector< real > tScale     = { 2.0, 3.0, 0.5 };

            Vector< std::pair< std::string, std::string > > tFiles = {
                { "transformed.obj", gCubeVertices + cube_triangles() },
                { "transformed_ascii.stl", to_ascii_stl( tReference ) },
                { "transformed_binary.stl", to_binary_stl( tReference ) }
            };
            for ( const auto& [ tName, tContent ] : tFiles )
            {
                INFO( tName );
                Object           tObject      = load( tName, tContent, tOffset, tScale );
                Matrix< DDRMat > tCoordinates = tObject.get_facet( 0 ).get_vertex_coords();

                // third corner of the first triangle is ( 1, 1, 0 )
                CHECK( tCoordinates( 2, 0 ) == Approx( 3.0 ) );
                CHECK( tCoordinates( 2, 1 ) == Approx( 1.0 ) );
                CHECK( tCoordinates( 2, 2 ) == Approx( 3.0 ) );
                CHECK( compute_volume( tObject ) == Approx( 3.0 ) );
            }
        }

        SECTION( "Vertices of STL files are merged despite round-off" )
        {
            Object      tReference = load( "reference.obj", gCubeVertices + cube_triangles(), { 0, 0, 0 }, { 100.0, 100.0, 100.0 } );
            std::string tContent   = to_ascii_stl( tReference );
            size_t      tPosition  = tContent.find( "1.000000000e+02" );
            tContent.replace( tPosition, 15, "1.000000080e+02" );
            Object tObject = load( "round_off.stl", tContent );
            CHECK( tObject.get_import_report().is_watertight() );
            CHECK( count_vertices( tObject, 12 ) == 8 );
        }

        SECTION( "Vertices of OBJ files are only merged if they are identical" )
        {
            Object tObject = load( "close.obj", "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1.00000001 0 0\nv 1 1 0\nf 1 2 3\nf 4 5 3\n" );
            CHECK( tObject.get_import_report().mNumMergedVertices == 0 );
        }

        SECTION( "Transformations move merged vertices only once" )
        {
            Object tReference = load( "reference.obj", gCubeVertices + cube_triangles() );
            Object tObject    = load( "shifted.stl", to_binary_stl( tReference ) );
            tObject.shift( { 1.0, 0.0, 0.0 } );
            tObject.scale( { 2.0, 1.0, 1.0 } );
            CHECK( tObject.get_facet( 0 ).get_vertex_coords()( 0, 0 ) == Approx( 2.0 ) );
            CHECK( compute_volume( tObject ) == Approx( 2.0 ) );
            tObject.reset_coordinates();
            CHECK( max_facet_difference( tReference, tObject ) == 0.0 );
        }
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: polygons which are not convex", "[gen],[sdf],[object import]" )
    {
        // extruded L, U and arrow shapes, with every corner as the first one in turn
        Vector< std::pair< Vector< Vector< real > >, real > > tOutlines = {
            { { { 0, 0 }, { 2, 0 }, { 2, 1 }, { 1, 1 }, { 1, 2 }, { 0, 2 } }, 3.0 },
            { { { 0, 0 }, { 3, 0 }, { 3, 3 }, { 2, 3 }, { 2, 1 }, { 1, 1 }, { 1, 3 }, { 0, 3 } }, 7.0 },
            { { { 0, 0 }, { 2, 1 }, { 0, 2 }, { 1, 1 } }, 1.0 }
        };

        for ( const auto& [ tOutline, tArea ] : tOutlines )
        {
            int tNumCorners = tOutline.size();
            for ( int iFirst = 0; iFirst < tNumCorners; iFirst++ )
            {
                std::string tVertices;
                std::string tBottom = "f";
                std::string tTop    = "f";
                std::string tSides;
                for ( int iCorner = 0; iCorner < tNumCorners; iCorner++ )
                {
                    const Vector< real >& tPoint = tOutline( ( iFirst + iCorner ) % tNumCorners );
                    std::string           tXY    = "v " + std::to_string( tPoint( 0 ) ) + " " + std::to_string( tPoint( 1 ) );
                    tVertices += tXY + " 0\n" + tXY + " 1\n";

                    int tNext = ( iCorner + 1 ) % tNumCorners;
                    tBottom += " " + std::to_string( 2 * ( tNumCorners - iCorner ) - 1 );
                    tTop += " " + std::to_string( 2 * iCorner + 2 );
                    tSides += "f " + std::to_string( 2 * iCorner + 1 ) + " " + std::to_string( 2 * tNext + 1 ) + " "
                            + std::to_string( 2 * tNext + 2 ) + " " + std::to_string( 2 * iCorner + 2 ) + "\n";
                }

                INFO( "Area " << tArea << ", first corner " << iFirst );
                Object tObject = load( "polygon.obj", tVertices + tBottom + "\n" + tTop + "\n" + tSides );
                CHECK( tObject.get_num_facets() == (uint)( 4 * tNumCorners - 4 ) );
                CHECK( tObject.get_import_report().is_watertight() );
                CHECK( tObject.get_import_report().mNumDegenerateFacets == 0 );
                CHECK( compute_volume( tObject ) == Approx( tArea ) );

                // the unsigned area of the top and bottom reveals overlapping triangles, which cancel in the volume
                real tFlatArea = 0.0;
                for ( uint iFacet = 0; iFacet < tObject.get_num_facets(); iFacet++ )
                {
                    Matrix< DDRMat > tX = tObject.get_facet( iFacet ).get_vertex_coords();
                    if ( tX( 0, 2 ) == tX( 1, 2 ) and tX( 0, 2 ) == tX( 2, 2 ) )
                    {
                        tFlatArea += 0.5 * std::abs( ( tX( 1, 0 ) - tX( 0, 0 ) ) * ( tX( 2, 1 ) - tX( 0, 1 ) ) - ( tX( 2, 0 ) - tX( 0, 0 ) ) * ( tX( 1, 1 ) - tX( 0, 1 ) ) );
                    }
                }
                CHECK( tFlatArea == Approx( 2.0 * tArea ) );
            }
        }
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: named groups", "[gen],[sdf],[object import]" )
    {
        // Every side of the cube is a polygon. The bottom comes before the first group, and the top is in a group without a name.
        // The group wall is used twice, and one name has two words.
        Object tObject = load( "groups.obj",
                gCubeVertices
                        + "f 1 4 3 2\n"
                          "g\nf 5 6 7 8\n"
                          "g wall\nf 1 2 6 5\n"
                          "g mounting face\nf 2 3 7 6\n"
                          "g wall\nf 3 4 8 7\nf 4 1 5 8\n" );

        REQUIRE( tObject.get_group_names().size() == 2 );
        CHECK( tObject.get_group_names()( 0 ) == "wall" );
        CHECK( tObject.get_group_names()( 1 ) == "mounting_face" );

        // the closest facet to points on, inside and outside of the sides
        const real tPoints[ 8 ][ 3 ] = {
            { 0.3, 0.4, 0.0 }, { 0.3, 0.4, 1.2 }, { 0.3, 0.0, 0.6 }, { 1.0, 0.3, 0.6 }, { 1.7, 0.3, 0.6 }, { 0.9, 0.3, 0.6 }, { 0.4, 1.1, 0.2 }, { 0.05, 0.4, 0.3 }
        };
        const uint tGroups[ 8 ] = { MORIS_UINT_MAX, MORIS_UINT_MAX, 0, 1, 1, 1, 0, 0 };
        for ( uint iPoint = 0; iPoint < 8; iPoint++ )
        {
            CHECK( tObject.get_facet_group( get_bvh( tObject ).find_closest_facet( tPoints[ iPoint ] ) ) == tGroups[ iPoint ] );
        }

        // files without groups
        Object tPlainObject = load( "no_groups.obj", gCubeVertices + cube_triangles() );
        CHECK( tPlainObject.get_group_names().size() == 0 );
        CHECK( tPlainObject.get_facet_group( 3 ) == MORIS_UINT_MAX );
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: defects are reported", "[gen],[sdf],[object import]" )
    {
        std::string tTriangles = cube_triangles();

        SECTION( "Missing side" )
        {
            std::string tQuads  = cube_quads();
            Object      tObject = load( "open.obj", gCubeVertices + tQuads.substr( tQuads.find( '\n' ) + 1 ) );
            CHECK( tObject.get_num_facets() == 10 );
            CHECK( tObject.get_import_report().mNumOpenEdges == 4 );
            CHECK_FALSE( tObject.get_import_report().is_watertight() );
        }

        SECTION( "Flipped triangle" )
        {
            Object tObject = load( "flipped.obj", gCubeVertices + replace_all( tTriangles, "f 1 4 3\n", "f 1 3 4\n" ) );
            CHECK( tObject.get_import_report().mNumInconsistentEdges == 3 );
            CHECK( tObject.get_import_report().mNumOpenEdges == 0 );
        }

        SECTION( "Triangle inside of the cube" )
        {
            Object tObject = load( "branch.obj", gCubeVertices + tTriangles + "f 1 3 7\n" );
            CHECK( tObject.get_import_report().mNumNonManifoldEdges > 0 );
        }

        SECTION( "Normals pointing inwards" )
        {
            Object tObject = load( "inverted.obj", gCubeVertices + cube_triangles(), { 5, 5, 5 }, { -1.0, 1.0, 1.0 } );
            CHECK( tObject.get_import_report().is_watertight() );
            CHECK( tObject.get_import_report().mIsInverted );
        }

        SECTION( "Facets without area" )
        {
            Object tReference = load( "reference.obj", gCubeVertices + tTriangles );
            Object tObject    = load( "degenerate.obj", gCubeVertices + "v 0.5 0 0\nf 1 1 2\nf 3 3 3 3\n" + tTriangles );
            CHECK( tObject.get_import_report().mNumDegenerateFacets == 2 );
            CHECK( tObject.get_import_report().is_watertight() );
            CHECK( max_facet_difference( tReference, tObject ) == 0.0 );

            // a sliver that closes the gap between one long edge and two short ones
            Object tSliver = load( "sliver.obj", gCubeVertices + "v 0.5 0 0\nf 1 2 9\n" + replace_all( tTriangles, "f 1 2 6\n", "f 1 9 6\nf 9 2 6\n" ) );
            CHECK( tSliver.get_import_report().mNumDegenerateFacets == 1 );
            CHECK( tSliver.get_import_report().is_watertight() );
        }
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: overlapping bodies are reported", "[gen],[sdf],[object import]" )
    {
        // two boxes, given by their lowest and highest corners
        auto tNumOverlappingFacets = []( const Vector< real >& aLow, const Vector< real >& aHigh, const Vector< real >& aOtherLow, const Vector< real >& aOtherHigh, bool aIsCavity = false ) {
            std::ostringstream tVertices;
            for ( const auto& [ tLow, tHigh ] : { std::make_pair( aLow, aHigh ), std::make_pair( aOtherLow, aOtherHigh ) } )
            {
                for ( real tZ : { tLow( 2 ), tHigh( 2 ) } )
                {
                    tVertices << "v " << tLow( 0 ) << " " << tLow( 1 ) << " " << tZ << "\nv " << tHigh( 0 ) << " " << tLow( 1 ) << " " << tZ << "\n"
                              << "v " << tHigh( 0 ) << " " << tHigh( 1 ) << " " << tZ << "\nv " << tLow( 0 ) << " " << tHigh( 1 ) << " " << tZ << "\n";
                }
            }
            std::istringstream tTriangles( cube_triangles( "", 8 ) );
            std::string        tSecondBox;
            std::string        tKey;
            std::string        tA;
            std::string        tB;
            std::string        tC;
            while ( tTriangles >> tKey >> tA >> tB >> tC )
            {
                tSecondBox += "f " + tA + " " + ( aIsCavity ? tC + " " + tB : tB + " " + tC ) + "\n";
            }
            Object tObject = load( "two_boxes.obj", tVertices.str() + cube_triangles() + tSecondBox );
            REQUIRE( tObject.get_num_facets() == 24 );
            REQUIRE( tObject.get_import_report().is_watertight() );
            return tObject.get_import_report().mNumOverlappingFacets;
        };

        // corner in corner, a pin that sticks out, a pin flush with both sides, bars with the same section, bars that cross
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 1, 1, 1 }, { 0.3, 0.4, 0.45 }, { 1.3, 1.4, 1.45 } ) > 0 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1.5, 1, 0.4 }, { 2.5, 2, 3 } ) > 0 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1.5, 1, 0 }, { 2.5, 2, 1 } ) > 0 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 3, 0, 0 }, { 7, 3, 1 } ) > 0 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 40, 1, 1 }, { 3, -2, 0.2 }, { 4, 30, 0.8 } ) > 0 );

        // a body inside of another one, which is a cavity if its normals point inwards
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1, 1, 0.2 }, { 2, 2, 0.8 } ) == 12 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1, 1, 0.2 }, { 2, 2, 0.8 }, true ) == 0 );

        // separate, touching, and touching with round-off
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1, 1, 1.2 }, { 2, 2, 2 } ) == 0 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1, 1, 1 }, { 2, 2, 2 } ) == 0 );
        CHECK( tNumOverlappingFacets( { 0, 0, 0 }, { 4, 3, 1 }, { 1, 1, 1 - 1e-7 }, { 2, 2, 2 } ) == 0 );

        // two wedges with an angle of 20 degrees, one along x and one along y, whose sharp edges pass each other by the given depth
        auto tWedges = []( real aDepth ) {
            std::ostringstream tContent;
            for ( real tX : { -20.0, 20.0 } )
            {
                tContent << "v " << tX << " 0 " << -aDepth << "\nv " << tX << " -1.763 " << 10.0 - aDepth << "\nv " << tX << " 1.763 " << 10.0 - aDepth << "\n";
            }
            for ( real tY : { -20.0, 20.0 } )
            {
                tContent << "v 0 " << tY << " 0\nv 1.763 " << tY << " -10\nv -1.763 " << tY << " -10\n";
            }
            tContent << "f 1 2 3\nf 4 6 5\nf 1 4 5\nf 1 5 2\nf 2 5 6\nf 2 6 3\nf 3 6 4\nf 3 4 1\n"
                     << "f 9 8 7\nf 11 12 10\nf 11 10 7\nf 8 11 7\nf 12 11 8\nf 9 12 8\nf 10 12 9\nf 7 10 9\n";
            Object tObject = load( "wedges.obj", tContent.str() );
            REQUIRE( tObject.get_import_report().is_watertight() );
            return tObject.get_import_report().mNumOverlappingFacets;
        };
        CHECK( tWedges( 2.0 ) > 0 );
        CHECK( tWedges( -0.1 ) == 0 );

        // 2D: a square with a second one that overlaps it, and one that does not
        const std::string tSquare = "v 0 0\nv 1 0\nv 1 1\nv 0 1\nf 1 2\nf 2 3\nf 3 4\nf 4 1\n";
        const std::string tSecond = "f 5 6\nf 6 7\nf 7 8\nf 8 5\n";
        CHECK( load( "squares.obj", tSquare + "v 0.5 0.4\nv 1.5 0.4\nv 1.5 1.4\nv 0.5 1.4\n" + tSecond ).get_import_report().mNumOverlappingFacets == 4 );
        CHECK( load( "squares.obj", tSquare + "v 1.5 0.4\nv 2.5 0.4\nv 2.5 1.4\nv 1.5 1.4\n" + tSecond ).get_import_report().mNumOverlappingFacets == 0 );
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object: thinnest wall or gap along a line", "[gen],[sdf],[object import]" )
    {
        Object tObject   = load( "cube.obj", gCubeVertices + cube_triangles() );
        auto   tThinnest = [ &tObject ]( const Vector< real >& aStart, const Vector< real >& aEnd ) {
            Matrix< DDRMat > tStart( 1, 3 );
            Matrix< DDRMat > tEnd( 1, 3 );
            for ( uint iAxis = 0; iAxis < 3; iAxis++ )
            {
                tStart( iAxis ) = aStart( iAxis );
                tEnd( iAxis )   = aEnd( iAxis );
            }
            return find_thinnest_feature( tObject, tStart, tEnd );
        };

        // straight through the cube, and through two opposite sides at an angle
        CHECK( tThinnest( { -0.5, 0.3, 0.4 }, { 2.0, 0.3, 0.4 } ) == Approx( 1.0 ) );
        CHECK( tThinnest( { -0.5, 0.1, 0.4 }, { 1.5, 0.9, 0.4 } ) == Approx( std::hypot( 1.0, 0.4 ) ) );

        // ends inside, passes the cube, cuts off a corner, and has both ends on the surface
        CHECK( tThinnest( { -0.5, 0.3, 0.4 }, { 0.5, 0.3, 0.4 } ) == MORIS_REAL_MAX );
        CHECK( tThinnest( { -0.5, 1.3, 0.4 }, { 2.0, 1.3, 0.4 } ) == MORIS_REAL_MAX );
        CHECK( tThinnest( { -0.4, 0.5, 0.4 }, { 0.6, 1.5, 0.4 } ) == MORIS_REAL_MAX );
        CHECK( tThinnest( { 0.0, 0.3, 0.4 }, { 1.0, 0.3, 0.4 } ) == MORIS_REAL_MAX );
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: 2D", "[gen],[sdf],[object import]" )
    {
        // an offset with three entries is the default, and the third is ignored
        Object tObject = load( "square.obj", "v 0 0 \nv\t1  0\nv 1 1\nv 0 1\nf 1 2\nf 2/1 3/1\nf 3 4\nf -1 -4\n", { 1.0, 2.0, 3.0 } );
        CHECK( tObject.get_dimension() == 2 );
        CHECK( tObject.get_num_facets() == 4 );
        CHECK( tObject.get_import_report().is_watertight() );
        CHECK_FALSE( tObject.get_import_report().mIsInverted );
        CHECK( tObject.get_facet( 1 ).get_vertex_coords()( 0, 0 ) == 2.0 );
        CHECK( tObject.get_facet( 1 ).get_vertex_coords()( 1, 1 ) == 3.0 );

        Object tOpen = load( "open_curve.obj", "v 0 0\nv 1 0\nv 1 1\nf 1 2\nf 2 3\n" );
        CHECK( tOpen.get_import_report().mNumOpenEdges == 2 );

        Object tClockwise = load( "clockwise.obj", "v 0 0\nv 1 0\nv 1 1\nf 2 1\nf 3 2\nf 1 3\n" );
        CHECK( tClockwise.get_import_report().mIsInverted );
    }

    //-------------------------------------------------------------------------------

    TEST_CASE( "SDF::Object import: invalid files", "[gen],[sdf],[object import]" )
    {
        Object      tCube      = load( "cube.obj", gCubeVertices + cube_triangles() );
        std::string tAsciiStl  = to_ascii_stl( tCube );
        std::string tBinaryStl = to_binary_stl( tCube );

        Vector< std::pair< std::string, std::string > > tFiles = {
            { "empty.obj", "" },
            { "no_faces.obj", gCubeVertices },
            { "one_coordinate.obj", "v 1\nf 1 1 1\n" },
            { "mixed_dimensions.obj", "v 0 0 0\nv 1 0\nv 0 1 0\nf 1 2 3\n" },
            { "text_coordinate.obj", "v 0 0 zero\nv 1 0 0\nv 0 1 0\nf 1 2 3\n" },
            { "not_a_number.obj", "v 0 0 nan\nv 1 0 0\nv 0 1 0\nf 1 2 3\n" },
            { "zero_index.obj", gCubeVertices + "f 0 1 2\n" },
            { "large_index.obj", gCubeVertices + "f 1 2 9\n" },
            { "large_negative_index.obj", gCubeVertices + "f 1 2 -9\n" },
            { "text_index.obj", gCubeVertices + "f 1 2 x\n" },
            { "two_corners.obj", gCubeVertices + "f 1 2\n" },
            { "triangle_in_2d.obj", "v 0 0\nv 1 0\nv 1 1\nf 1 2 3\n" },
            { "all_degenerate.obj", gCubeVertices + "f 1 1 1\n" },
            { "empty.stl", "" },
            { "not_an.stl", "This is not a surface." },
            { "no_facets.stl", "solid facet\nendsolid\n" },
            { "truncated_ascii.stl", tAsciiStl.substr( 0, tAsciiStl.rfind( "endloop" ) ) },
            { "missing_vertex.stl", replace_all( tAsciiStl, "      vertex 0.000000000e+00 0.000000000e+00 0.000000000e+00\n", "" ) },
            { "truncated_binary.stl", tBinaryStl.substr( 0, tBinaryStl.size() - 10 ) },
            { "unknown.ply", "ply\n" }
        };
        for ( const auto& [ tName, tContent ] : tFiles )
        {
            INFO( tName );
            CHECK_THROWS( load( tName, tContent ) );
        }

        CHECK_THROWS( Object( "/this/file/does/not/exist.obj" ) );

        // offset and scale need an entry for every dimension
        CHECK_THROWS( load( "cube.obj", gCubeVertices + cube_triangles(), { 0.0, 0.0 } ) );
        CHECK_THROWS( load( "cube.obj", gCubeVertices + cube_triangles(), { 0.0, 0.0, 0.0 }, { 1.0, 1.0 } ) );
    }
}    // namespace moris::sdf
