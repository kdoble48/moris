/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_Object.cpp
 *
 */

#include <cl_SDF_Object.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"

#include "SDF_Tools.hpp"
#include "cl_SDF_Facet_Vertex.hpp"
#include "fn_SDF_Raycast.hpp"

namespace moris::sdf
{
    //-------------------------------------------------------------------------------
    // Helper functions for reading files
    //-------------------------------------------------------------------------------

    namespace
    {
        // size of the header and of one triangle in a binary .stl file, see https://en.wikipedia.org/wiki/STL_(file_format)
        constexpr size_t gStlHeaderSize   = 84;
        constexpr size_t gStlTriangleSize = 50;

        //-------------------------------------------------------------------------------

        std::string
        to_lower_case( std::string aString )
        {
            std::transform( aString.begin(), aString.end(), aString.begin(), []( unsigned char aChar ) { return std::tolower( aChar ); } );
            return aString;
        }

        //-------------------------------------------------------------------------------

        std::string
        read_file( const std::string& aFilePath )
        {
            std::ifstream tFile( aFilePath, std::ios::binary );
            MORIS_ERROR( tFile.good(), "SDF - Object(): Could not open file %s.", aFilePath.c_str() );
            return { std::istreambuf_iterator< char >( tFile ), std::istreambuf_iterator< char >() };
        }

        //-------------------------------------------------------------------------------

        /**
         * Gets the next line of a text, with any line ending. Advances the position and the line number.
         *
         * @return False if there are no lines left
         */
        bool
        get_line(
                const std::string& aContent,
                size_t&            aPosition,
                uint&              aLineNumber,
                std::string&       aLine )
        {
            if ( aPosition >= aContent.size() )
            {
                return false;
            }

            size_t tEnd = std::min( aContent.find_first_of( "\r\n", aPosition ), aContent.size() );
            aLine       = aContent.substr( aPosition, tEnd - aPosition );

            // a Windows line ending counts as one
            bool tIsWindowsEnding = aContent.compare( tEnd, 2, "\r\n" ) == 0;
            aPosition             = tEnd + ( tIsWindowsEnding ? 2 : 1 );
            aLineNumber++;
            return true;
        }

        //-------------------------------------------------------------------------------

        void
        split_words(
                const std::string&     aLine,
                Vector< std::string >& aWords )
        {
            aWords.clear();
            const char* tWhitespace = " \t\v\f";
            size_t      tStart      = aLine.find_first_not_of( tWhitespace );
            while ( tStart != std::string::npos )
            {
                size_t tEnd = std::min( aLine.find_first_of( tWhitespace, tStart ), aLine.size() );
                aWords.push_back( aLine.substr( tStart, tEnd - tStart ) );
                tStart = aLine.find_first_not_of( tWhitespace, tEnd );
            }
        }

        //-------------------------------------------------------------------------------

        real
        parse_coordinate(
                const std::string& aWord,
                const std::string& aFilePath,
                uint               aLineNumber )
        {
            char* tEnd   = nullptr;
            real  tValue = std::strtod( aWord.c_str(), &tEnd );
            MORIS_ERROR( tEnd != aWord.c_str() and *tEnd == '\0' and std::isfinite( tValue ),
                    "SDF - Object(): Invalid coordinate '%s' in line %u of %s.",
                    aWord.c_str(),
                    aLineNumber,
                    aFilePath.c_str() );
            return tValue;
        }

        //-------------------------------------------------------------------------------

        using Point = std::array< real, 3 >;

        Point
        operator-( const Point& aA, const Point& aB )
        {
            return { aA[ 0 ] - aB[ 0 ], aA[ 1 ] - aB[ 1 ], aA[ 2 ] - aB[ 2 ] };
        }

        Point
        cross_product( const Point& aA, const Point& aB )
        {
            return { aA[ 1 ] * aB[ 2 ] - aA[ 2 ] * aB[ 1 ],
                aA[ 2 ] * aB[ 0 ] - aA[ 0 ] * aB[ 2 ],
                aA[ 0 ] * aB[ 1 ] - aA[ 1 ] * aB[ 0 ] };
        }

        real
        dot_product( const Point& aA, const Point& aB )
        {
            return aA[ 0 ] * aB[ 0 ] + aA[ 1 ] * aB[ 1 ] + aA[ 2 ] * aB[ 2 ];
        }

        //-------------------------------------------------------------------------------

        /**
         * Maps every point to the first point within the given distance (possibly itself). Uses a grid with the
         * tolerance as spacing, so only neighboring grid cells need to be searched.
         */
        Vector< uint >
        weld_points(
                const Vector< Point >& aPoints,
                real                   aTolerance )
        {
            using Key = std::array< real, 3 >;
            struct Hash
            {
                size_t
                operator()( const Key& aKey ) const
                {
                    size_t tHash = 0;
                    for ( real iValue : aKey )
                    {
                        tHash ^= std::hash< real >()( iValue ) + 0x9e3779b97f4a7c15ULL + ( tHash << 6 ) + ( tHash >> 2 );
                    }
                    return tHash;
                }
            };

            // without a tolerance, the coordinates themselves are the key (adding zero turns -0 into 0)
            bool tExact  = aTolerance <= 0.0;
            auto get_key = [ & ]( const Point& aPoint ) {
                Key tKey;
                for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                {
                    tKey[ iAxis ] = ( tExact ? aPoint[ iAxis ] : std::floor( aPoint[ iAxis ] / aTolerance ) ) + 0.0;
                }
                return tKey;
            };

            std::unordered_map< Key, Vector< uint >, Hash > tGrid;
            tGrid.reserve( aPoints.size() );
            Vector< uint > tRepresentatives( aPoints.size() );

            int tReach = tExact ? 0 : 1;
            for ( uint iPoint = 0; iPoint < aPoints.size(); iPoint++ )
            {
                Key  tKey   = get_key( aPoints( iPoint ) );
                uint tFirst = iPoint;
                for ( int iX = -tReach; iX <= tReach; iX++ )
                {
                    for ( int iY = -tReach; iY <= tReach; iY++ )
                    {
                        for ( int iZ = -tReach; iZ <= tReach; iZ++ )
                        {
                            auto tCell = tGrid.find( { tKey[ 0 ] + iX, tKey[ 1 ] + iY, tKey[ 2 ] + iZ } );
                            if ( tCell == tGrid.end() )
                            {
                                continue;
                            }
                            for ( uint iCandidate : tCell->second )
                            {
                                Point tDifference = aPoints( iCandidate ) - aPoints( iPoint );
                                if ( dot_product( tDifference, tDifference ) <= aTolerance * aTolerance )
                                {
                                    tFirst = std::min( tFirst, iCandidate );
                                }
                            }
                        }
                    }
                }

                tRepresentatives( iPoint ) = tFirst;

                // points which are merged do not attract others, so that chains of close points do not collapse
                if ( tFirst == iPoint )
                {
                    tGrid[ tKey ].push_back( iPoint );
                }
            }
            return tRepresentatives;
        }

        //-------------------------------------------------------------------------------

        /**
         * Splits a polygon into triangles with the same orientation. Polygons become a fan around the first corner if
         * possible, others are split by cutting off ears.
         */
        void
        triangulate_polygon(
                Vector< uint >            aPolygon,
                const Vector< Point >&    aPoints,
                Vector< Vector< uint > >& aTriangles )
        {
            // normal of the polygon, scaled with its area. Works for polygons which are not convex or not quite flat.
            Point tNormal = { 0.0, 0.0, 0.0 };
            for ( uint iCorner = 1; iCorner + 1 < aPolygon.size(); iCorner++ )
            {
                Point tCross = cross_product(
                        aPoints( aPolygon( iCorner ) ) - aPoints( aPolygon( 0 ) ),
                        aPoints( aPolygon( iCorner + 1 ) ) - aPoints( aPolygon( 0 ) ) );
                for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                {
                    tNormal[ iAxis ] += tCross[ iAxis ];
                }
            }

            // twice the signed area of a triangle, as seen along the normal of the polygon
            auto get_area = [ & ]( uint aA, uint aB, uint aC ) {
                return dot_product( tNormal, cross_product( aPoints( aB ) - aPoints( aA ), aPoints( aC ) - aPoints( aA ) ) );
            };

            // areas below this are round-off
            real tAreaTolerance = 1e-12 * dot_product( tNormal, tNormal );

            // cut off ears until the rest can be split into a fan
            while ( aPolygon.size() > 3 )
            {
                uint tNumCorners = aPolygon.size();
                auto get_corner  = [ & ]( uint aIndex ) { return aPolygon( aIndex % tNumCorners ); };

                // a fan is valid if all of its triangles have the orientation of the polygon
                bool tIsFan = true;
                for ( uint iCorner = 1; iCorner + 1 < tNumCorners and tIsFan; iCorner++ )
                {
                    tIsFan = get_area( aPolygon( 0 ), aPolygon( iCorner ), aPolygon( iCorner + 1 ) ) > tAreaTolerance;
                }
                if ( tIsFan )
                {
                    break;
                }

                // an ear is a convex corner whose triangle contains no other corner. The second corner is used
                // if there is none, which only happens for polygons without area or which intersect themselves.
                uint tEar = 1;
                for ( uint iCorner = 1; iCorner <= tNumCorners; iCorner++ )
                {
                    uint tA = get_corner( iCorner - 1 );
                    uint tB = get_corner( iCorner );
                    uint tC = get_corner( iCorner + 1 );

                    bool tIsEar = get_area( tA, tB, tC ) > tAreaTolerance;
                    for ( uint iOther = 0; iOther < tNumCorners and tIsEar; iOther++ )
                    {
                        uint tP = aPolygon( iOther );
                        tIsEar  = tP == tA or tP == tB or tP == tC
                              or get_area( tA, tB, tP ) < -tAreaTolerance
                              or get_area( tB, tC, tP ) < -tAreaTolerance
                              or get_area( tC, tA, tP ) < -tAreaTolerance;
                    }
                    if ( tIsEar )
                    {
                        tEar = iCorner % tNumCorners;
                        break;
                    }
                }

                aTriangles.push_back( { get_corner( tEar + tNumCorners - 1 ), get_corner( tEar ), get_corner( tEar + 1 ) } );
                aPolygon.erase( tEar );
            }

            for ( uint iCorner = 1; iCorner + 1 < aPolygon.size(); iCorner++ )
            {
                aTriangles.push_back( { aPolygon( 0 ), aPolygon( iCorner ), aPolygon( iCorner + 1 ) } );
            }
        }

        //-------------------------------------------------------------------------------

        /**
         * @return Whether a facet has no length (2D) or no area (3D), up to round-off
         */
        bool
        is_degenerate(
                const Vector< uint >&  aFacet,
                const Vector< Point >& aPoints )
        {
            Point tFirstEdge = aPoints( aFacet( 1 ) ) - aPoints( aFacet( 0 ) );
            if ( aFacet.size() == 2 )
            {
                return dot_product( tFirstEdge, tFirstEdge ) == 0.0;
            }

            Point tSecondEdge  = aPoints( aFacet( 2 ) ) - aPoints( aFacet( 0 ) );
            Point tThirdEdge   = aPoints( aFacet( 2 ) ) - aPoints( aFacet( 1 ) );
            Point tNormal      = cross_product( tFirstEdge, tSecondEdge );
            real  tLongestEdge = std::max( { dot_product( tFirstEdge, tFirstEdge ), dot_product( tSecondEdge, tSecondEdge ), dot_product( tThirdEdge, tThirdEdge ) } );
            return std::sqrt( dot_product( tNormal, tNormal ) ) <= 1e-14 * tLongestEdge;
        }

        //-------------------------------------------------------------------------------

        /**
         * Finds the body of every facet. Facets that share a vertex belong to the same body, which is named after one of its vertices.
         */
        Vector< moris_index >
        find_bodies( const Vector< std::shared_ptr< Facet > >& aFacets )
        {
            std::unordered_map< moris_index, moris_index > tParents;

            auto tFindBody = [ &tParents ]( moris_index aVertex ) {
                tParents.emplace( aVertex, aVertex );
                while ( tParents[ aVertex ] != aVertex )
                {
                    tParents[ aVertex ] = tParents[ tParents[ aVertex ] ];
                    aVertex             = tParents[ aVertex ];
                }
                return aVertex;
            };
            for ( const std::shared_ptr< Facet >& iFacet : aFacets )
            {
                Matrix< IndexMat > tVertices = iFacet->get_vertex_inds();
                for ( uint iVertex = 1; iVertex < tVertices.numel(); iVertex++ )
                {
                    moris_index tBody                             = tFindBody( tVertices( 0 ) );
                    tParents[ tFindBody( tVertices( iVertex ) ) ] = tBody;
                }
            }
            Vector< moris_index > tBodies( aFacets.size() );
            for ( uint iFacet = 0; iFacet < aFacets.size(); iFacet++ )
            {
                tBodies( iFacet ) = tFindBody( aFacets( iFacet )->get_vertex_inds()( 0 ) );
            }
            return tBodies;
        }
    }    // namespace

    //-------------------------------------------------------------------------------

    Object::Object( const std::string& aFilePath,
            const Vector< real >&      aOffsets,
            const Vector< real >&      aScale )
            : mDimension( 0 )
            , mNumberOfFacets( 0 )
    {
        MORIS_ERROR( aOffsets.size() > 0, "SDF - Object(): Null offset matrix provided. If no offset is needed, use the default value" );

        // check the file extension
        std::string tFileExt = to_lower_case( aFilePath.substr( aFilePath.find_last_of( '.' ) + 1 ) );
        MORIS_ERROR( tFileExt == "obj" or tFileExt == "stl",
                "SDF - Object(): File type of %s is not supported, use .obj or .stl.",
                aFilePath.c_str() );

        std::string tContent = read_file( aFilePath );
        File_Data   tData;

        if ( tFileExt == "obj" )
        {
            tData = this->read_obj_file( aFilePath, tContent );
        }
        else
        {
            // The first word is no reliable indicator, as many programs start binary files with "solid" as well.
            // Hence, the size is checked first, as it follows from the number of triangles in a binary file.
            uint32_t tNumTriangles = 0;
            if ( tContent.size() >= gStlHeaderSize )
            {
                std::memcpy( &tNumTriangles, tContent.data() + gStlHeaderSize - sizeof( tNumTriangles ), sizeof( tNumTriangles ) );
            }
            bool tHasBinarySize = tContent.size() >= gStlHeaderSize
                              and tContent.size() == gStlHeaderSize + gStlTriangleSize * (size_t)tNumTriangles;
            bool tLooksLikeText = tContent.find( '\0' ) == std::string::npos
                              and to_lower_case( tContent ).find( "facet" ) != std::string::npos;

            if ( tHasBinarySize or not tLooksLikeText )
            {
                tData = this->read_binary_stl_file( aFilePath, tContent );
            }
            else
            {
                tData = this->read_ascii_stl_file( aFilePath, tContent );
            }

            // Every triangle in an .stl file has its own vertices, usually in single precision. Copies of a vertex can
            // thus differ by round-off, which is relative to the largest coordinate.
            real tLargestCoordinate = 0.0;
            for ( real iCoordinate : tData.mCoordinates )
            {
                tLargestCoordinate = std::max( tLargestCoordinate, std::abs( iCoordinate ) );
            }
            tData.mWeldTolerance = 2.0 * FLT_EPSILON * tLargestCoordinate;
        }

        this->create_facets( aFilePath, tData, aOffsets, aScale );
    }

    //-------------------------------------------------------------------------------

    Object::File_Data
    Object::read_obj_file(
            const std::string& aFilePath,
            const std::string& aContent ) const
    {
        File_Data tData;

        // corners are checked once all vertices are known, as faces may come first
        Vector< uint > tPolygonLines;

        size_t                tPosition   = 0;
        uint                  tLineNumber = 0;
        std::string           tLine;
        std::string           tNextLine;
        Vector< std::string > tWords;
        uint                  tGroup = MORIS_UINT_MAX;

        while ( get_line( aContent, tPosition, tLineNumber, tLine ) )
        {
            uint tFirstLineNumber = tLineNumber;

            // remove comments
            tLine.erase( std::min( tLine.find( '#' ), tLine.size() ) );

            // a backslash at the end continues the line
            while ( not tLine.empty() and tLine.back() == '\\' )
            {
                tLine.back() = ' ';
                if ( not get_line( aContent, tPosition, tLineNumber, tNextLine ) )
                {
                    break;
                }
                tLine += tNextLine.substr( 0, tNextLine.find( '#' ) );
            }

            split_words( tLine, tWords );
            if ( tWords.size() == 0 )
            {
                continue;
            }

            if ( tWords( 0 ) == "v" )
            {
                // The first vertex determines the dimension. More than three values are a weight or a color.
                uint tNumValues = tWords.size() - 1;
                if ( tData.mDimension == 0 )
                {
                    tData.mDimension = std::min( tNumValues, (uint)3 );
                }
                MORIS_ERROR( tData.mDimension >= 2,
                        "SDF - Object(): Vertex with %u coordinates in line %u of %s, but 2 or 3 are needed.",
                        tNumValues,
                        tFirstLineNumber,
                        aFilePath.c_str() );
                MORIS_ERROR( tData.mDimension == 3 ? tNumValues >= 3 : tNumValues == 2,
                        "SDF - Object(): Vertex with %u coordinates in line %u of %s, but the first vertex has %u.",
                        tNumValues,
                        tFirstLineNumber,
                        aFilePath.c_str(),
                        tData.mDimension );

                for ( uint iAxis = 0; iAxis < tData.mDimension; iAxis++ )
                {
                    real tValue = parse_coordinate( tWords( iAxis + 1 ), aFilePath, tFirstLineNumber );

                    // treat tiny values as zero
                    tData.mCoordinates.push_back( std::abs( tValue ) > mMeshHighPass ? tValue : 0.0 );
                }
            }
            else if ( tWords( 0 ) == "f" )
            {
                Vector< uint > tPolygon;
                for ( uint iWord = 1; iWord < tWords.size(); iWord++ )
                {
                    // only the vertex index is needed, which comes before the first slash
                    const char* tStart = tWords( iWord ).c_str();
                    char*       tEnd   = nullptr;
                    long        tIndex = std::strtol( tStart, &tEnd, 10 );
                    MORIS_ERROR( tEnd != tStart and ( *tEnd == '\0' or *tEnd == '/' ),
                            "SDF - Object(): Invalid face corner '%s' in line %u of %s.",
                            tStart,
                            tFirstLineNumber,
                            aFilePath.c_str() );

                    // indices are one-based. Negative ones count backwards from the latest vertex.
                    long tZeroBasedIndex = tIndex > 0 ? tIndex - 1 : (long)tData.get_num_points() + tIndex;
                    MORIS_ERROR( tIndex != 0 and tZeroBasedIndex >= 0 and tZeroBasedIndex < (long)MORIS_INDEX_MAX,
                            "SDF - Object(): Invalid vertex index %ld in line %u of %s.",
                            tIndex,
                            tFirstLineNumber,
                            aFilePath.c_str() );
                    tPolygon.push_back( tZeroBasedIndex );
                }
                tData.mPolygons.push_back( tPolygon );
                tData.mPolygonGroups.push_back( tGroup );
                tPolygonLines.push_back( tFirstLineNumber );
            }
            else if ( tWords( 0 ) == "g" )
            {
                // the group of all following faces. Without a name, they are in no group.
                tGroup = MORIS_UINT_MAX;
                if ( tWords.size() > 1 )
                {
                    std::string tName = tWords( 1 );
                    for ( uint iWord = 2; iWord < tWords.size(); iWord++ )
                    {
                        tName += "_" + tWords( iWord );
                    }
                    tGroup = std::find( tData.mGroupNames.begin(), tData.mGroupNames.end(), tName ) - tData.mGroupNames.begin();
                    if ( tGroup == tData.mGroupNames.size() )
                    {
                        tData.mGroupNames.push_back( tName );
                    }
                }
            }
        }

        // check the faces
        for ( uint iPolygon = 0; iPolygon < tData.mPolygons.size(); iPolygon++ )
        {
            uint tNumCorners = tData.mPolygons( iPolygon ).size();
            MORIS_ERROR( tData.mDimension == 2 ? tNumCorners == 2 : tNumCorners >= 3,
                    "SDF - Object(): Face with %u vertices in line %u of %s. Faces need two vertices in 2D and at least three in 3D.",
                    tNumCorners,
                    tPolygonLines( iPolygon ),
                    aFilePath.c_str() );
            for ( uint iPoint : tData.mPolygons( iPolygon ) )
            {
                MORIS_ERROR( iPoint < tData.get_num_points(),
                        "SDF - Object(): Face in line %u of %s uses vertex %u, but there are only %u vertices.",
                        tPolygonLines( iPolygon ),
                        aFilePath.c_str(),
                        iPoint + 1,
                        tData.get_num_points() );
            }
        }

        return tData;
    }

    //-------------------------------------------------------------------------------

    Object::File_Data
    Object::read_ascii_stl_file(
            const std::string& aFilePath,
            const std::string& aContent ) const
    {
        File_Data tData;
        tData.mDimension = 3;

        size_t                tPosition   = 0;
        uint                  tLineNumber = 0;
        std::string           tLine;
        Vector< std::string > tWords;
        Vector< uint >        tCorners;
        bool                  tInFacet = false;

        while ( get_line( aContent, tPosition, tLineNumber, tLine ) )
        {
            split_words( tLine, tWords );
            if ( tWords.size() == 0 )
            {
                continue;
            }

            std::string tKeyword = to_lower_case( tWords( 0 ) );
            if ( tKeyword == "facet" )
            {
                MORIS_ERROR( not tInFacet, "SDF - Object(): Facet in line %u of %s starts before the previous one ends.", tLineNumber, aFilePath.c_str() );
                tInFacet = true;
                tCorners.clear();
            }
            else if ( tKeyword == "vertex" )
            {
                MORIS_ERROR( tInFacet and tWords.size() == 4,
                        "SDF - Object(): Invalid vertex in line %u of %s. Vertices need three coordinates and must be part of a facet.",
                        tLineNumber,
                        aFilePath.c_str() );
                tCorners.push_back( tData.get_num_points() );
                for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                {
                    tData.mCoordinates.push_back( parse_coordinate( tWords( iAxis + 1 ), aFilePath, tLineNumber ) );
                }
            }
            else if ( tKeyword == "endfacet" )
            {
                MORIS_ERROR( tInFacet and tCorners.size() == 3,
                        "SDF - Object(): Facet which ends in line %u of %s does not have three vertices.",
                        tLineNumber,
                        aFilePath.c_str() );
                tInFacet = false;
                tData.mPolygons.push_back( tCorners );
            }
        }
        MORIS_ERROR( not tInFacet, "SDF - Object(): The last facet of %s is incomplete.", aFilePath.c_str() );

        return tData;
    }

    //-------------------------------------------------------------------------------

    Object::File_Data
    Object::read_binary_stl_file(
            const std::string& aFilePath,
            const std::string& aContent ) const
    {
        MORIS_ERROR( aContent.size() >= gStlHeaderSize, "SDF - Object(): %s is neither an ASCII nor a binary STL file.", aFilePath.c_str() );

        // binary files are little-endian, as are all platforms that MORIS runs on
        uint32_t tNumTriangles = 0;
        std::memcpy( &tNumTriangles, aContent.data() + gStlHeaderSize - sizeof( tNumTriangles ), sizeof( tNumTriangles ) );

        MORIS_ERROR( aContent.size() >= gStlHeaderSize + gStlTriangleSize * (size_t)tNumTriangles,
                "SDF - Object(): %s is not a valid STL file. As a binary file, it should have %u triangles but is too short for them.",
                aFilePath.c_str(),
                tNumTriangles );

        File_Data tData;
        tData.mDimension = 3;
        tData.mCoordinates.reserve( 9 * (size_t)tNumTriangles );
        tData.mPolygons.reserve( tNumTriangles );

        for ( uint iTriangle = 0; iTriangle < tNumTriangles; iTriangle++ )
        {
            // three values for the normal, which follows from the vertices, and three for each vertex
            std::array< float, 12 > tValues;
            std::memcpy( tValues.data(), aContent.data() + gStlHeaderSize + gStlTriangleSize * (size_t)iTriangle, sizeof( tValues ) );

            uint tFirstPoint = tData.get_num_points();
            for ( uint iValue = 3; iValue < tValues.size(); iValue++ )
            {
                MORIS_ERROR( std::isfinite( tValues[ iValue ] ), "SDF - Object(): Invalid coordinate in triangle %u of %s.", iTriangle + 1, aFilePath.c_str() );
                tData.mCoordinates.push_back( tValues[ iValue ] );
            }
            tData.mPolygons.push_back( { tFirstPoint, tFirstPoint + 1, tFirstPoint + 2 } );
        }

        return tData;
    }

    //-------------------------------------------------------------------------------

    void
    Object::create_facets(
            const std::string&    aFilePath,
            const File_Data&      aData,
            const Vector< real >& aOffsets,
            const Vector< real >& aScale )
    {
        mDimension = aData.mDimension;

        MORIS_ERROR( aData.mPolygons.size() > 0, "SDF - Object(): No facets found in %s.", aFilePath.c_str() );
        MORIS_ERROR( aOffsets.size() >= mDimension and aScale.size() >= mDimension,
                "SDF - Object(): %s is %uD, but the offset has %zu entries and the scale has %zu.",
                aFilePath.c_str(),
                mDimension,
                (size_t)aOffsets.size(),
                (size_t)aScale.size() );

        // collect points, the third coordinate is zero in 2D
        uint            tNumPoints = aData.get_num_points();
        Vector< Point > tPoints( tNumPoints, Point{ 0.0, 0.0, 0.0 } );
        for ( uint iPoint = 0; iPoint < tNumPoints; iPoint++ )
        {
            for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                tPoints( iPoint )[ iAxis ] = aData.mCoordinates( iPoint * mDimension + iAxis );
            }
        }

        // merge coincident points and number the remaining ones, keeping their order
        Vector< uint >  tRepresentatives = weld_points( tPoints, aData.mWeldTolerance );
        Vector< uint >  tVertexIndices( tNumPoints );
        Vector< Point > tVertexPoints;
        for ( uint iPoint = 0; iPoint < tNumPoints; iPoint++ )
        {
            if ( tRepresentatives( iPoint ) == iPoint )
            {
                tVertexIndices( iPoint ) = tVertexPoints.size();

                // apply scale and offset
                Point tPoint = tPoints( iPoint );
                for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
                {
                    tPoint[ iAxis ] = tPoint[ iAxis ] * aScale( iAxis ) + aOffsets( iAxis );
                }
                tVertexPoints.push_back( tPoint );
            }
            else
            {
                tVertexIndices( iPoint ) = tVertexIndices( tRepresentatives( iPoint ) );
            }
        }
        mImportReport.mNumMergedVertices = tNumPoints - tVertexPoints.size();

        // create vertices
        Vector< std::shared_ptr< Facet_Vertex > > tVertices( tVertexPoints.size() );
        for ( uint iVertex = 0; iVertex < tVertices.size(); iVertex++ )
        {
            Matrix< DDRMat > tCoordinates( mDimension, 1 );
            for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                tCoordinates( iAxis ) = tVertexPoints( iVertex )[ iAxis ];
            }
            tVertices( iVertex ) = std::make_shared< Facet_Vertex >( iVertex, tCoordinates );
        }

        // split polygons into facets
        Vector< Vector< uint > > tConnectivity;
        Vector< uint >           tConnectivityGroups;
        tConnectivity.reserve( aData.mPolygons.size() );
        for ( uint iPolygonIndex = 0; iPolygonIndex < aData.mPolygons.size(); iPolygonIndex++ )
        {
            const Vector< uint >& iPolygon = aData.mPolygons( iPolygonIndex );

            // remove repeated corners
            Vector< uint > tCorners;
            for ( uint iPoint : iPolygon )
            {
                uint tVertex = tVertexIndices( iPoint );
                if ( tCorners.size() == 0 or tCorners( tCorners.size() - 1 ) != tVertex )
                {
                    tCorners.push_back( tVertex );
                }
            }
            while ( tCorners.size() > 1 and tCorners( 0 ) == tCorners( tCorners.size() - 1 ) )
            {
                tCorners.pop_back();
            }

            if ( tCorners.size() < mDimension )
            {
                mImportReport.mNumDegenerateFacets++;
            }
            else if ( mDimension == 2 )
            {
                tConnectivity.push_back( tCorners );
            }
            else
            {
                triangulate_polygon( tCorners, tVertexPoints, tConnectivity );
            }

            // all facets of the polygon are in its group
            if ( aData.mGroupNames.size() > 0 )
            {
                tConnectivityGroups.resize( tConnectivity.size(), aData.mPolygonGroups( iPolygonIndex ) );
            }
        }
        mGroupNames = aData.mGroupNames;

        // create facets, except for those without area, for which there is no normal
        mFacets.reserve( tConnectivity.size() );
        for ( uint iFacetIndex = 0; iFacetIndex < tConnectivity.size(); iFacetIndex++ )
        {
            const Vector< uint >& iFacet = tConnectivity( iFacetIndex );
            if ( is_degenerate( iFacet, tVertexPoints ) )
            {
                mImportReport.mNumDegenerateFacets++;
                continue;
            }
            if ( mGroupNames.size() > 0 )
            {
                mFacetGroups.push_back( tConnectivityGroups( iFacetIndex ) );
            }

            Vector< std::shared_ptr< Facet_Vertex > > tFacetVertices( mDimension );
            for ( uint iVertex = 0; iVertex < mDimension; iVertex++ )
            {
                tFacetVertices( iVertex ) = tVertices( iFacet( iVertex ) );
            }

            if ( mDimension == 2 )
            {
                mFacets.push_back( std::make_shared< Line >( mFacets.size(), tFacetVertices ) );
            }
            else
            {
                mFacets.push_back( std::make_shared< Triangle >( mFacets.size(), tFacetVertices ) );
            }
        }
        mNumberOfFacets = mFacets.size();
        MORIS_ERROR( mNumberOfFacets > 0, "SDF - Object(): All facets in %s are degenerate.", aFilePath.c_str() );

        this->check_surface( aFilePath, tConnectivity );
    }

    //-------------------------------------------------------------------------------

    void
    Object::check_surface(
            const std::string&              aFilePath,
            const Vector< Vector< uint > >& aConnectivity )
    {
        // Every edge of a closed surface is used once in each direction. In 2D, the same holds for the vertices of a
        // closed curve, which are the end of one line and the start of another. For these, both entries of the key are equal.
        std::map< std::pair< uint, uint >, std::pair< uint, uint > > tEdgeUses;
        for ( const Vector< uint >& iFacet : aConnectivity )
        {
            if ( mDimension == 2 )
            {
                tEdgeUses[ { iFacet( 0 ), iFacet( 0 ) } ].first++;
                tEdgeUses[ { iFacet( 1 ), iFacet( 1 ) } ].second++;
                continue;
            }
            for ( uint iEdge = 0; iEdge < 3; iEdge++ )
            {
                uint tStart = iFacet( iEdge );
                uint tEnd   = iFacet( ( iEdge + 1 ) % 3 );
                if ( tStart < tEnd )
                {
                    tEdgeUses[ { tStart, tEnd } ].first++;
                }
                else
                {
                    tEdgeUses[ { tEnd, tStart } ].second++;
                }
            }
        }

        for ( const auto& [ tEdge, tUses ] : tEdgeUses )
        {
            uint tNumUses = tUses.first + tUses.second;
            if ( tNumUses == 1 )
            {
                mImportReport.mNumOpenEdges++;
            }
            else if ( tNumUses > 2 )
            {
                mImportReport.mNumNonManifoldEdges++;
            }
            else if ( tUses.first != tUses.second )
            {
                mImportReport.mNumInconsistentEdges++;
            }
        }

        // the enclosed volume (or area in 2D) is negative if the normals point inwards
        if ( mImportReport.is_watertight() )
        {
            // measure from a point on the surface to limit round-off
            Matrix< DDRMat > tReference = mFacets( 0 )->get_vertex_coords();
            real             tVolume    = 0.0;
            for ( const std::shared_ptr< Facet >& iFacet : mFacets )
            {
                Matrix< DDRMat >       tCoordinates = iFacet->get_vertex_coords();
                std::array< Point, 3 > tCorners     = {};
                for ( uint iVertex = 0; iVertex < mDimension; iVertex++ )
                {
                    for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
                    {
                        tCorners[ iVertex ][ iAxis ] = tCoordinates( iVertex, iAxis ) - tReference( 0, iAxis );
                    }
                }

                // in 2D, the third direction is the unit vector normal to the plane
                if ( mDimension == 2 )
                {
                    tCorners[ 2 ] = { 0.0, 0.0, 1.0 };
                }
                tVolume += dot_product( tCorners[ 2 ], cross_product( tCorners[ 0 ], tCorners[ 1 ] ) );
            }
            mImportReport.mIsInverted = tVolume < 0.0;

            this->check_overlap( aFilePath );
        }

        // report
        if ( mImportReport.mNumDegenerateFacets > 0 )
        {
            MORIS_LOG_WARNING( "%s: dropped %u facets without area.", aFilePath.c_str(), mImportReport.mNumDegenerateFacets );
        }
        if ( not mImportReport.is_watertight() )
        {
            MORIS_LOG_WARNING(
                    "%s: surface is not watertight, so inside and outside may be wrong. "
                    "It has %u open, %u non-manifold, and %u inconsistently oriented %s.",
                    aFilePath.c_str(),
                    mImportReport.mNumOpenEdges,
                    mImportReport.mNumNonManifoldEdges,
                    mImportReport.mNumInconsistentEdges,
                    mDimension == 2 ? "vertices" : "edges" );
        }
        if ( mImportReport.mIsInverted )
        {
            MORIS_LOG_WARNING( "%s: normals point inwards.", aFilePath.c_str() );
        }
    }

    //-------------------------------------------------------------------------------

    void
    Object::check_overlap( const std::string& aFilePath )
    {
        Vector< moris_index > tBodies = find_bodies( mFacets );

        // A search tree for each body. Points closer to its surface than the tolerance are neither inside nor outside, so bodies
        // that only touch do not overlap by round-off.
        const BVH&                                             tTree = get_bvh( *this );
        std::unordered_map< moris_index, std::vector< real > > tBodyCoordinates;
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            std::vector< real >& tCoordinates = tBodyCoordinates[ tBodies( iFacet ) ];
            const real*          tFirst       = tTree.get_vertex( iFacet, 0 );
            tCoordinates.insert( tCoordinates.end(), tFirst, tFirst + mDimension * mDimension );
        }
        if ( tBodyCoordinates.size() < 2 )
        {
            return;
        }
        std::unordered_map< moris_index, BVH > tBodyTrees;
        for ( const auto& [ tBody, tCoordinates ] : tBodyCoordinates )
        {
            tBodyTrees.emplace( tBody, BVH( mDimension, tCoordinates ) );
            tBodyTrees.at( tBody ).set_surface_tolerance( 1e-6 * tTree.get_diagonal() );
        }

        // follow every edge through the other bodies that it meets
        std::vector< BVH_Hit > tHits;
        std::vector< BVH_Hit > tBodyHits;
        Point                  tLocation = {};
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            Matrix< IndexMat > tVertices = mFacets( iFacet )->get_vertex_inds();
            for ( uint iEdge = 0; iEdge < ( mDimension == 2 ? 1 : 3 ); iEdge++ )
            {
                // the other facet at this edge has it in the opposite direction
                uint iNext = ( iEdge + 1 ) % mDimension;
                if ( mDimension == 3 and tVertices( iEdge ) > tVertices( iNext ) )
                {
                    continue;
                }
                Point tStart     = {};
                Point tDirection = {};
                for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
                {
                    tStart[ iAxis ]     = tTree.get_vertex( iFacet, iEdge )[ iAxis ];
                    tDirection[ iAxis ] = tTree.get_vertex( iFacet, iNext )[ iAxis ] - tStart[ iAxis ];
                }
                tTree.intersect_line( tStart.data(), tDirection.data(), 0.0, 1.0, tHits );
                std::set< moris_index > tOtherBodies;
                for ( const BVH_Hit& iHit : tHits )
                {
                    tOtherBodies.insert( tBodies( iHit.mFacet ) );
                }
                tOtherBodies.erase( tBodies( iFacet ) );

                for ( moris_index iBody : tOtherBodies )
                {
                    // look at the middle of each piece of the edge between two crossings
                    const BVH& tBodyTree = tBodyTrees.at( iBody );
                    tBodyTree.intersect_line( tStart.data(), tDirection.data(), 0.0, 1.0, tBodyHits );
                    bool tIsInside   = false;
                    bool tIsOutside  = false;
                    real tPieceStart = 0.0;
                    for ( uint iPiece = 0; iPiece <= tBodyHits.size(); iPiece++ )
                    {
                        real  tPieceEnd = iPiece < tBodyHits.size() ? tBodyHits[ iPiece ].mParameter : 1.0;
                        Point tMiddle   = {};
                        for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
                        {
                            tMiddle[ iAxis ] = tStart[ iAxis ] + 0.5 * ( tPieceStart + tPieceEnd ) * tDirection[ iAxis ];
                        }
                        tPieceStart        = tPieceEnd;
                        BVH_Region tRegion = tBodyTree.get_region( tMiddle.data() );
                        tIsOutside         = tIsOutside or tRegion == BVH_Region::OUTSIDE;
                        if ( tRegion == BVH_Region::INSIDE )
                        {
                            tIsInside = true;
                            tLocation = tMiddle;
                        }
                    }
                    if ( tIsInside and tIsOutside )
                    {
                        mImportReport.mNumOverlappingEdges++;
                        break;
                    }
                }
            }
        }

        if ( mImportReport.mNumOverlappingEdges > 0 )
        {
            MORIS_LOG_WARNING(
                    "%s: bodies overlap, for example at ( %g, %g, %g ), and %u edges pass through another body. "
                    "The overlap becomes a hole. Join the bodies into one before exporting them.",
                    aFilePath.c_str(),
                    tLocation[ 0 ],
                    tLocation[ 1 ],
                    tLocation[ 2 ],
                    mImportReport.mNumOverlappingEdges );
        }
    }

    //-------------------------------------------------------------------------------

    Matrix< IndexMat >
    Object::get_nodes_connected_to_element_loc_inds( moris_index aElementIndex ) const
    {
        // get pointer to facet
        return mFacets( aElementIndex )->get_vertex_inds();
    }

    //-------------------------------------------------------------------------------

    void
    Object::rotate( const Matrix< DDRMat >& aRotationMatrix )
    {
        // the search tree holds a copy of the coordinates, it is rebuilt on next use
        mBVH.reset();

        // go through each facet and rotate its vertices
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->rotate( aRotationMatrix );

            // recompute information about the facet (normal, center, etc.)
            mFacets( iFacet )->update_data();
        }

        // reset the transformed flags for all the vertices
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->reset_vertex_transformed_flags();
        }
    }

    //-------------------------------------------------------------------------------

    void
    Object::scale( const Vector< real >& aScaling )
    {
        // the search tree holds a copy of the coordinates, it is rebuilt on next use
        mBVH.reset();

        MORIS_ASSERT( aScaling.size() == mDimension, "SDF_Object: scale_object() - Scaling factors must be equal to object dimension." );

        // go through each facet and scale its vertices
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->scale( aScaling );

            // recompute information about the facet (normal, center, etc.)
            mFacets( iFacet )->update_data();
        }

        // reset the transformed flags for all the vertices
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->reset_vertex_transformed_flags();
        }
    }

    //-------------------------------------------------------------------------------

    void
    Object::shift( const Vector< real >& aShift )
    {
        // the search tree holds a copy of the coordinates, it is rebuilt on next use
        mBVH.reset();

        MORIS_ASSERT( aShift.size() == mDimension, "SDF_Object::shift_object() - Shift must be equal to object dimension." );

        // go through each facet and shift its vertices
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->shift( aShift );

            // recompute information about the facet (normal, center, etc.)
            mFacets( iFacet )->update_data();
        }

        // reset the transformed flags for all the vertices
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->reset_vertex_transformed_flags();
        }
    }

    //-------------------------------------------------------------------------------

    void
    Object::reset_coordinates()
    {
        // the search tree holds a copy of the coordinates, it is rebuilt on next use
        mBVH.reset();

        // go through each facet and reset its coordinates
        for ( uint iFacet = 0; iFacet < mFacets.size(); iFacet++ )
        {
            mFacets( iFacet )->reset_coordinates();

            // recompute information about the facet (normal, center, etc.)
            mFacets( iFacet )->update_data();
        }
    }

    //-------------------------------------------------------------------------------

    real
    Object::compute_signed_distance( const Matrix< DDRMat >& aPoint )
    {
        MORIS_ERROR( mDimension == 3 and aPoint.numel() == 3, "SDF_Object::compute_signed_distance() - Only implemented for 3D objects and points." );

        // the raycast needs a column vector, but the nodes of some meshes provide rows
        Matrix< DDRMat > tPoint = { { aPoint( 0 ) }, { aPoint( 1 ) }, { aPoint( 2 ) } };

        real tDistance = MORIS_REAL_MAX;

        for ( const std::shared_ptr< Facet >& iFacet : mFacets )
        {
            // distance to the bounding box, which is a cheap lower bound for the distance to the facet
            real tSquaredBoxDistance = 0.0;
            for ( uint iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                real tGap = std::max( { iFacet->get_min_coord( iAxis ) - tPoint( iAxis ),
                        tPoint( iAxis ) - iFacet->get_max_coord( iAxis ),
                        0.0 } );
                tSquaredBoxDistance += tGap * tGap;
            }

            if ( std::sqrt( tSquaredBoxDistance ) < tDistance )
            {
                tDistance = std::min( tDistance, iFacet->get_distance_to_point( tPoint ) );
            }
        }

        return raycast_point( *this, tPoint ) == Object_Region::INSIDE ? -tDistance : tDistance;
    }

    //-------------------------------------------------------------------------------

    real
    Object::get_facet_min_coord(
            uint aFacetIndex,
            uint aAxis )
    {
        MORIS_ASSERT( aFacetIndex >= 0, "SDF_Object:get_facet_min_coord() - aFacetIndex must be >= 0. Current index: %u", aFacetIndex );
        MORIS_ASSERT( aFacetIndex >= 0, "SDF_Object:get_facet_min_coord() - aAxis must be >= 0. Current index: %u", aAxis );

        return mFacets( aFacetIndex )->get_min_coord( aAxis );
    }

    //-------------------------------------------------------------------------------

    real
    Object::get_facet_max_coord(
            uint aFacetIndex,
            uint aAxis )

    {
        MORIS_ASSERT( aFacetIndex >= 0, "SDF_Object:get_facet_max_coord() - aFacetIndex must be >= 0. Current index: %u", aFacetIndex );
        MORIS_ASSERT( aFacetIndex >= 0, "SDF_Object:get_facet_max_coord() - aAxis must be >= 0. Current index: %u", aAxis );

        return mFacets( aFacetIndex )->get_max_coord( aAxis );
    }

    //-------------------------------------------------------------------------------

}    // namespace moris::sdf
