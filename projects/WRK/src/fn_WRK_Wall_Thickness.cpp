/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Wall_Thickness.cpp
 *
 */

#include "fn_WRK_Wall_Thickness.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <regex>
#include <vector>

#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Cell.hpp"
#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Integration_Mesh.hpp"
#include "cl_MTK_Set.hpp"
#include "cl_MTK_Vertex.hpp"

namespace moris::wrk
{
    using Point = std::array< real, 3 >;

    // Cosine of the largest angle between the two surfaces of a wall, 60 degrees. The sides of a short neck are not parallel: in 14
    // optimized designs with 34 necks, 30 degrees finds 26 of them, 45 degrees 31, and 60 degrees 33.
    static constexpr real sParallelCosine = 0.5;

    // The cut leaves slivers of surface at the rims of holes, each about 0.001 to 0.003 of one side of a cell in two CAD parts, and a few
    // look like a wall. A real wall is about as long as a cell, so the thinnest pieces only count from this share of a side on, together.
    static constexpr real sSmallestThinSurface = 0.05;

    //--------------------------------------------------------------------------------------------------------------

    static Point operator-( const Point& aA, const Point& aB )
    {
        return { aA[ 0 ] - aB[ 0 ], aA[ 1 ] - aB[ 1 ], aA[ 2 ] - aB[ 2 ] };
    }

    static real dot( const Point& aA, const Point& aB )
    {
        return aA[ 0 ] * aB[ 0 ] + aA[ 1 ] * aB[ 1 ] + aA[ 2 ] * aB[ 2 ];
    }

    static Point cross( const Point& aA, const Point& aB )
    {
        return { aA[ 1 ] * aB[ 2 ] - aA[ 2 ] * aB[ 1 ], aA[ 2 ] * aB[ 0 ] - aA[ 0 ] * aB[ 2 ], aA[ 0 ] * aB[ 1 ] - aA[ 1 ] * aB[ 0 ] };
    }

    static Point get_center( const Vector< Point >& aPoints )
    {
        Point tCenter{};
        for ( const Point& iPoint : aPoints )
        {
            for ( uint iAxis = 0; iAxis < 3; iAxis++ )
            {
                tCenter[ iAxis ] += iPoint[ iAxis ] / static_cast< real >( aPoints.size() );
            }
        }
        return tCenter;
    }

    static Point get_center( const Wall_Facet& aFacet, uint aNumberOfDimensions )
    {
        Vector< Point > tCorners( aNumberOfDimensions );
        std::copy_n( aFacet.mCorners.begin(), aNumberOfDimensions, tCorners.begin() );
        return get_center( tCorners );
    }

    static real get_measure( const Wall_Facet& aFacet, uint aNumberOfDimensions )
    {
        const Point tA = aFacet.mCorners[ 1 ] - aFacet.mCorners[ 0 ];
        if ( aNumberOfDimensions == 2 )
        {
            return std::sqrt( dot( tA, tA ) );
        }
        const Point tNormal = cross( tA, aFacet.mCorners[ 2 ] - aFacet.mCorners[ 0 ] );
        return 0.5 * std::sqrt( dot( tNormal, tNormal ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    template< typename T >
    static Vector< Point > get_points( const Vector< T* >& aVertices )
    {
        Vector< Point > tPoints;
        for ( const mtk::Vertex* iVertex : aVertices )
        {
            const Matrix< DDRMat > tCoordinates = iVertex->get_coords();
            Point                  tPoint{};
            for ( uint iAxis = 0; iAxis < tCoordinates.numel(); iAxis++ )
            {
                tPoint[ iAxis ] = tCoordinates( iAxis );
            }
            tPoints.push_back( tPoint );
        }
        return tPoints;
    }

    //--------------------------------------------------------------------------------------------------------------

    real get_default_minimum_wall_cells( uint aOrder )
    {
        return aOrder > 1 ? 2.0 : 4.0;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Wall_Facet >
    get_wall_facets(
            const mtk::Integration_Mesh& aMesh,
            const Vector< uint >&        aPhases )
    {
        const uint tNumberOfDimensions = aMesh.get_spatial_dim();

        // all surfaces of a phase; other names are for parts of these surfaces
        const std::regex tSurfaceName( "(?:iside_b0_([0-9]+)_b1_([0-9]+)|SideSet_[0-9]+_[nc]_p([0-9]+))" );

        Vector< Wall_Facet > tFacets;
        for ( uint iSet = 0; iSet < aMesh.get_num_sets(); iSet++ )
        {
            const mtk::Set*   tSet  = aMesh.get_set_by_index( iSet );
            const std::string tName = tSet->get_set_name();
            std::smatch       tMatch;
            if ( tSet->get_set_type() != mtk::SetType::SIDESET or !std::regex_match( tName, tMatch, tSurfaceName ) )
            {
                continue;
            }
            const uint tPhase    = static_cast< uint >( std::stoul( tMatch[ 1 ].matched ? tMatch[ 1 ].str() : tMatch[ 3 ].str() ) );
            const uint tNeighbor = tMatch[ 2 ].matched ? static_cast< uint >( std::stoul( tMatch[ 2 ].str() ) ) : MORIS_UINT_MAX;
            if ( std::find( aPhases.begin(), aPhases.end(), tPhase ) == aPhases.end() )
            {
                continue;
            }

            for ( const mtk::Cluster* iCluster : tSet->get_clusters_on_set() )
            {
                // size of the background cell
                const Vector< Point > tCellPoints = get_points( iCluster->get_interpolation_cell().get_vertex_pointers() );
                Point                 tCellSize{};
                for ( uint iAxis = 0; iAxis < tNumberOfDimensions; iAxis++ )
                {
                    const auto [ tMinimum, tMaximum ] = std::minmax_element( tCellPoints.begin(), tCellPoints.end(), [ iAxis ]( const Point& aA, const Point& aB ) {
                        return aA[ iAxis ] < aB[ iAxis ];
                    } );
                    tCellSize[ iAxis ] = ( *tMaximum )[ iAxis ] - ( *tMinimum )[ iAxis ];
                }

                const Vector< const mtk::Cell* >& tCells = iCluster->get_primary_cells_in_cluster();
                for ( uint iCell = 0; iCell < tCells.size(); iCell++ )
                {
                    // the corners are the first vertices of a side
                    const uint      tNumberOfCorners = tNumberOfDimensions == 2 ? 2 : tCells( iCell )->get_geometry_type() == mtk::Geometry_Type::TET ? 3
                                                                                                                                                      : 4;
                    Vector< Point > tCorners         = get_points( tCells( iCell )->get_vertices_on_side_ordinal( iCluster->get_cell_side_ordinal( iCell ) ) );
                    tCorners.resize( tNumberOfCorners );
                    const Point tInside = get_center( get_points( tCells( iCell )->get_vertex_pointers() ) );

                    // a line, a triangle, or a rectangle with two triangles
                    for ( uint iPiece = 0; iPiece + tNumberOfDimensions <= tCorners.size(); iPiece++ )
                    {
                        Wall_Facet tFacet;
                        tFacet.mPhase        = tPhase;
                        tFacet.mNeighbor     = tNeighbor;
                        tFacet.mCorners[ 0 ] = tCorners( 0 );
                        tFacet.mCorners[ 1 ] = tCorners( iPiece + 1 );
                        if ( tNumberOfDimensions == 3 )
                        {
                            tFacet.mCorners[ 2 ] = tCorners( iPiece + 2 );
                        }

                        const Point tEdge   = tFacet.mCorners[ 1 ] - tFacet.mCorners[ 0 ];
                        Point       tNormal = tNumberOfDimensions == 2 ? Point{ tEdge[ 1 ], -tEdge[ 0 ], 0.0 } : cross( tEdge, tFacet.mCorners[ 2 ] - tFacet.mCorners[ 0 ] );
                        const real  tLength = std::sqrt( dot( tNormal, tNormal ) );
                        if ( tLength == 0.0 )
                        {
                            continue;
                        }
                        const real tSign = dot( tNormal, tFacet.mCorners[ 0 ] - tInside ) < 0.0 ? -1.0 : 1.0;

                        real tSum = 0.0;
                        for ( uint iAxis = 0; iAxis < tNumberOfDimensions; iAxis++ )
                        {
                            tFacet.mNormal[ iAxis ] = tSign * tNormal[ iAxis ] / tLength;
                            tSum += std::pow( tFacet.mNormal[ iAxis ] / tCellSize[ iAxis ], 2 );
                        }
                        tFacet.mCellLength = 1.0 / std::sqrt( tSum );
                        tFacets.push_back( tFacet );
                    }
                }
            }
        }

        return tFacets;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Collects the values of all processors on all processors.
     */
    static Vector< real > gather_all( const Vector< real >& aValues )
    {
        int                tSize = static_cast< int >( aValues.size() );
        std::vector< int > tSizes( par_size() );
        MPI_Allgather( &tSize, 1, MPI_INT, tSizes.data(), 1, MPI_INT, get_comm() );

        std::vector< int > tOffsets( par_size() + 1, 0 );
        for ( int iProcessor = 0; iProcessor < par_size(); iProcessor++ )
        {
            tOffsets[ iProcessor + 1 ] = tOffsets[ iProcessor ] + tSizes[ iProcessor ];
        }

        Vector< real > tAllValues( tOffsets.back() );
        MPI_Allgatherv( aValues.memptr(), tSize, MPI_DOUBLE, tAllValues.memptr(), tSizes.data(), tOffsets.data(), MPI_DOUBLE, get_comm() );
        return tAllValues;
    }

    //--------------------------------------------------------------------------------------------------------------

    static Vector< Wall_Facet > gather_all( const Vector< Wall_Facet >& aFacets )
    {
        if ( par_size() == 1 )
        {
            return aFacets;
        }

        Vector< real > tValues;
        for ( const Wall_Facet& iFacet : aFacets )
        {
            tValues.push_back( iFacet.mPhase );
            for ( const Point& iPoint : { iFacet.mCorners[ 0 ], iFacet.mCorners[ 1 ], iFacet.mCorners[ 2 ], iFacet.mNormal } )
            {
                for ( real iValue : iPoint )
                {
                    tValues.push_back( iValue );
                }
            }
            tValues.push_back( iFacet.mCellLength );
        }
        tValues = gather_all( tValues );

        Vector< Wall_Facet > tFacets( tValues.size() / 14 );
        for ( uint iFacet = 0; iFacet < tFacets.size(); iFacet++ )
        {
            const real* tValue             = tValues.memptr() + 14 * iFacet;
            tFacets( iFacet ).mPhase       = static_cast< uint >( tValue[ 0 ] );
            std::array< Point, 4 > tPoints = {};
            for ( uint iPoint = 0; iPoint < 4; iPoint++ )
            {
                std::copy_n( tValue + 1 + 3 * iPoint, 3, tPoints[ iPoint ].begin() );
            }
            tFacets( iFacet ).mCorners    = { tPoints[ 0 ], tPoints[ 1 ], tPoints[ 2 ] };
            tFacets( iFacet ).mNormal     = tPoints[ 3 ];
            tFacets( iFacet ).mCellLength = tValue[ 13 ];
        }
        return tFacets;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the distance from a point to a surface piece.
     *
     * @return Distance in the direction, MORIS_REAL_MAX if the line does not go through the piece
     */
    static real get_distance( const Point& aStart, const Point& aDirection, const Wall_Facet& aFacet, uint aNumberOfDimensions )
    {
        // a small overlap, so that a line cannot pass between two pieces
        const real tTolerance = 1e-9;

        const real tDistance = dot( aFacet.mCorners[ 0 ] - aStart, aFacet.mNormal ) / dot( aDirection, aFacet.mNormal );
        Point      tHit      = aStart;
        for ( uint iAxis = 0; iAxis < 3; iAxis++ )
        {
            tHit[ iAxis ] += tDistance * aDirection[ iAxis ];
        }

        const Point tA = aFacet.mCorners[ 1 ] - aFacet.mCorners[ 0 ];
        const Point tP = tHit - aFacet.mCorners[ 0 ];
        if ( aNumberOfDimensions == 2 )
        {
            const real tU = dot( tP, tA ) / dot( tA, tA );
            return tU < -tTolerance or tU > 1.0 + tTolerance ? MORIS_REAL_MAX : tDistance;
        }

        const Point tB       = aFacet.mCorners[ 2 ] - aFacet.mCorners[ 0 ];
        const real  tAA      = dot( tA, tA );
        const real  tAB      = dot( tA, tB );
        const real  tBB      = dot( tB, tB );
        const real  tScale   = tAA * tBB - tAB * tAB;
        const real  tU       = ( tBB * dot( tP, tA ) - tAB * dot( tP, tB ) ) / tScale;
        const real  tV       = ( tAA * dot( tP, tB ) - tAB * dot( tP, tA ) ) / tScale;
        const bool  tIsInside = tU >= -tTolerance and tV >= -tTolerance and tU + tV <= 1.0 + tTolerance;
        return tIsInside ? tDistance : MORIS_REAL_MAX;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Thin_Walls >
    find_thin_walls(
            const Vector< Wall_Facet >& aFacets,
            const Vector< uint >&       aPhases,
            uint                        aNumberOfDimensions,
            real                        aMinimumCells )
    {
        // the opposite surface can be on another processor
        const Vector< Wall_Facet > tOpposites = gather_all( aFacets );

        // sort the pieces into boxes with the size of the largest cell
        real tBoxSize = 0.0;
        for ( const Wall_Facet& iFacet : tOpposites )
        {
            tBoxSize = std::max( tBoxSize, iFacet.mCellLength );
        }
        using Box      = std::array< long, 3 >;
        auto tGetBoxes = [ tBoxSize ]( const Vector< Point >& aPoints ) {
            Vector< Box > tBoxes;
            Box           tFirst{};
            Box           tLast{};
            for ( uint iAxis = 0; iAxis < 3; iAxis++ )
            {
                const auto [ tMinimum, tMaximum ] = std::minmax_element( aPoints.begin(), aPoints.end(), [ iAxis ]( const Point& aA, const Point& aB ) {
                    return aA[ iAxis ] < aB[ iAxis ];
                } );
                tFirst[ iAxis ] = std::lround( std::floor( ( *tMinimum )[ iAxis ] / tBoxSize - 1e-6 ) );
                tLast[ iAxis ]  = std::lround( std::floor( ( *tMaximum )[ iAxis ] / tBoxSize + 1e-6 ) );
            }
            for ( long iX = tFirst[ 0 ]; iX <= tLast[ 0 ]; iX++ )
            {
                for ( long iY = tFirst[ 1 ]; iY <= tLast[ 1 ]; iY++ )
                {
                    for ( long iZ = tFirst[ 2 ]; iZ <= tLast[ 2 ]; iZ++ )
                    {
                        tBoxes.push_back( { iX, iY, iZ } );
                    }
                }
            }
            return tBoxes;
        };
        std::map< Box, std::vector< uint > > tFacetsInBox;
        for ( uint iFacet = 0; iFacet < tOpposites.size(); iFacet++ )
        {
            Vector< Point > tCorners( aNumberOfDimensions );
            std::copy_n( tOpposites( iFacet ).mCorners.begin(), aNumberOfDimensions, tCorners.begin() );
            for ( const Box& iBox : tGetBoxes( tCorners ) )
            {
                tFacetsInBox[ iBox ].push_back( iFacet );
            }
        }

        // measure from the pieces of this processor. For each thin one: thickness in cells and as a length, size in sides of a cell, position
        Vector< Thin_Walls >     tWalls( aPhases.size() );
        Vector< Vector< real > > tPieces( aPhases.size() );
        for ( uint iPhase = 0; iPhase < aPhases.size(); iPhase++ )
        {
            tWalls( iPhase ).mPhase = aPhases( iPhase );
        }
        for ( const Wall_Facet& iFacet : aFacets )
        {
            const uint  tIndex   = std::distance( aPhases.begin(), std::find( aPhases.begin(), aPhases.end(), iFacet.mPhase ) );
            Thin_Walls& tWall    = tWalls( tIndex );
            const real  tMeasure = get_measure( iFacet, aNumberOfDimensions );
            tWall.mSurface += tMeasure;

            const Point tStart     = get_center( iFacet, aNumberOfDimensions );
            const Point tDirection = Point{} - iFacet.mNormal;
            const real  tReach     = aMinimumCells * iFacet.mCellLength;
            Point       tEnd       = tStart;
            for ( uint iAxis = 0; iAxis < 3; iAxis++ )
            {
                tEnd[ iAxis ] += tReach * tDirection[ iAxis ];
            }

            real tThickness = MORIS_REAL_MAX;
            for ( const Box& iBox : tGetBoxes( { tStart, tEnd } ) )
            {
                const auto tFound = tFacetsInBox.find( iBox );
                if ( tFound == tFacetsInBox.end() )
                {
                    continue;
                }
                for ( uint iOpposite : tFound->second )
                {
                    const Wall_Facet& tOpposite = tOpposites( iOpposite );
                    if ( tOpposite.mPhase == iFacet.mPhase and dot( tOpposite.mNormal, tDirection ) > sParallelCosine )
                    {
                        const real tDistance = get_distance( tStart, tDirection, tOpposite, aNumberOfDimensions );
                        if ( tDistance >= 0.0 )
                        {
                            tThickness = std::min( tThickness, tDistance );
                        }
                    }
                }
            }

            // without the tolerance, rounding decides for a wall with exactly the minimum
            if ( tThickness < tReach * ( 1.0 - 1e-6 ) )
            {
                tWall.mThinSurface += tMeasure;
                tPieces( tIndex ).append( { tThickness / iFacet.mCellLength,
                        tThickness,
                        tMeasure / std::pow( iFacet.mCellLength, aNumberOfDimensions - 1 ),
                        tStart[ 0 ],
                        tStart[ 1 ],
                        tStart[ 2 ] } );
            }
        }

        // combine the processors
        for ( uint iPhase = 0; iPhase < aPhases.size(); iPhase++ )
        {
            Thin_Walls& tWall  = tWalls( iPhase );
            tWall.mSurface     = sum_all( tWall.mSurface );
            tWall.mThinSurface = sum_all( tWall.mThinSurface );

            // go from the thinnest wall up, until the pieces are more than slivers
            const Vector< real > tAll = gather_all( tPieces( iPhase ) );
            std::vector< uint >  tOrder( tAll.size() / 6 );
            std::iota( tOrder.begin(), tOrder.end(), 0 );
            std::stable_sort( tOrder.begin(), tOrder.end(), [ &tAll ]( uint aA, uint aB ) {
                return tAll( 6 * aA ) < tAll( 6 * aB );
            } );
            real tSides = 0.0;
            for ( uint iPiece : tOrder )
            {
                tSides += tAll( 6 * iPiece + 2 );
                if ( tSides >= sSmallestThinSurface )
                {
                    tWall.mCells     = tAll( 6 * iPiece );
                    tWall.mThickness = tAll( 6 * iPiece + 1 );
                    tWall.mPosition  = { tAll( 6 * iPiece + 3 ), tAll( 6 * iPiece + 4 ), tAll( 6 * iPiece + 5 ) };
                    break;
                }
            }
            if ( tSides < sSmallestThinSurface )
            {
                tWall.mThinSurface = 0.0;
            }
        }

        return tWalls;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string
    describe_thin_walls(
            const Thin_Walls& aWalls,
            uint              aNumberOfDimensions,
            real              aMinimumCells,
            real              aShare )
    {
        if ( aWalls.mThinSurface <= aShare * aWalls.mSurface )
        {
            return "";
        }

        char        tText[ 512 ];
        std::string tPosition;
        for ( uint iAxis = 0; iAxis < aNumberOfDimensions; iAxis++ )
        {
            std::snprintf( tText, sizeof( tText ), "%s%.4g", iAxis == 0 ? "" : ", ", aWalls.mPosition[ iAxis ] );
            tPosition += tText;
        }
        std::snprintf( tText,
                sizeof( tText ),
                "Phase %u has walls that are too thin for the cells. The thinnest one is %.3g cells (%.4g) thick at (%s). %.2g%% of the surface has a wall below %.3g cells.",
                aWalls.mPhase,
                aWalls.mCells,
                aWalls.mThickness,
                tPosition.c_str(),
                100.0 * aWalls.mThinSurface / aWalls.mSurface,
                aMinimumCells );
        return tText;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
