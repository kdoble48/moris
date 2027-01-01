/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Narrowest_Neck.cpp
 *
 */

#include "fn_WRK_Narrowest_Neck.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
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

    // Sample points per cell, in each direction.
    static constexpr real sSamplesPerCell = 4.0;

    // A piece of the phase needs this many cells of material, or it is a corner of the cut and holds nothing.
    static constexpr real sSmallestPiece = 0.25;

    // Both sides of a neck have to be deeper than the neck by this share of a cell. Without it, every little bump along an arm of even
    // width would count as a piece, and the arm as a neck between bumps. It is half the distance of the sample points.
    static constexpr real sDeeper = 0.125;

    // The largest number of sample points. Every processor needs about 25 bytes for each, so up to 1.3 GB.
    static constexpr real sMaximumSamples = 5e7;

    //--------------------------------------------------------------------------------------------------------------

    static Point operator-( const Point& aA, const Point& aB )
    {
        return { aA[ 0 ] - aB[ 0 ], aA[ 1 ] - aB[ 1 ], aA[ 2 ] - aB[ 2 ] };
    }

    static real dot( const Point& aA, const Point& aB )
    {
        return aA[ 0 ] * aB[ 0 ] + aA[ 1 ] * aB[ 1 ] + aA[ 2 ] * aB[ 2 ];
    }

    static real get_length( const Point& aA )
    {
        return std::sqrt( dot( aA, aA ) );
    }

    static real determinant( const Point& aA, const Point& aB, const Point& aC )
    {
        return aA[ 0 ] * ( aB[ 1 ] * aC[ 2 ] - aB[ 2 ] * aC[ 1 ] )
             - aA[ 1 ] * ( aB[ 0 ] * aC[ 2 ] - aB[ 2 ] * aC[ 0 ] )
             + aA[ 2 ] * ( aB[ 0 ] * aC[ 1 ] - aB[ 1 ] * aC[ 0 ] );
    }

    //--------------------------------------------------------------------------------------------------------------

    static real get_distance_to_edge( const Point& aPoint, const Point& aStart, const Point& aEnd )
    {
        const Point tEdge  = aEnd - aStart;
        const Point tOff   = aPoint - aStart;
        const real  tAlong = std::clamp( dot( tOff, tEdge ) / dot( tEdge, tEdge ), 0.0, 1.0 );
        return get_length( tOff - Point{ tAlong * tEdge[ 0 ], tAlong * tEdge[ 1 ], tAlong * tEdge[ 2 ] } );
    }

    static real get_distance( const Point& aPoint, const Wall_Facet& aFacet, uint aNumberOfDimensions )
    {
        const auto& [ tA, tB, tC ] = aFacet.mCorners;
        if ( aNumberOfDimensions == 2 )
        {
            return get_distance_to_edge( aPoint, tA, tB );
        }

        // above the triangle, if the point is on the same side of the planes through all edges
        const Point tOff  = aPoint - tA;
        const real  tArea = determinant( tB - tA, tC - tA, aFacet.mNormal );
        const real  tU    = determinant( tOff, tC - tA, aFacet.mNormal ) / tArea;
        const real  tV    = determinant( tB - tA, tOff, aFacet.mNormal ) / tArea;
        if ( tU >= 0.0 and tV >= 0.0 and tU + tV <= 1.0 )
        {
            return std::abs( dot( tOff, aFacet.mNormal ) );
        }
        return std::min( { get_distance_to_edge( aPoint, tA, tB ), get_distance_to_edge( aPoint, tB, tC ), get_distance_to_edge( aPoint, tC, tA ) } );
    }

    //--------------------------------------------------------------------------------------------------------------

    static bool is_inside( const Point& aPoint, const Material_Cell& aCell, uint aNumberOfDimensions )
    {
        const Vector< Point >& tCorners = aCell.mCorners;
        if ( tCorners.size() > aNumberOfDimensions + 1 )
        {
            // a box is as large as its bounding box
            return true;
        }

        // a small overlap, so that no point is lost between two pieces
        const real  tTolerance = -1e-9;
        const Point tA         = tCorners( 1 ) - tCorners( 0 );
        const Point tB         = tCorners( 2 ) - tCorners( 0 );
        const Point tC         = aNumberOfDimensions == 2 ? Point{ 0.0, 0.0, 1.0 } : tCorners( 3 ) - tCorners( 0 );
        const Point tOff       = aPoint - tCorners( 0 );
        const real  tVolume    = determinant( tA, tB, tC );
        if ( tVolume == 0.0 )
        {
            return false;
        }
        const real tU = determinant( tOff, tB, tC ) / tVolume;
        const real tV = determinant( tA, tOff, tC ) / tVolume;
        const real tW = aNumberOfDimensions == 2 ? 0.0 : determinant( tA, tB, tOff ) / tVolume;
        return tU >= tTolerance and tV >= tTolerance and tW >= tTolerance and tU + tV + tW <= 1.0 - tTolerance;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Material_Cell >
    get_material_cells(
            const mtk::Integration_Mesh& aMesh,
            const Vector< uint >&        aPhases )
    {
        // whole cells and cut cells
        const std::regex tBulkName( "HMR_dummy_[nc]_p([0-9]+)" );

        Vector< Material_Cell > tMaterial;
        for ( uint iSet = 0; iSet < aMesh.get_num_sets(); iSet++ )
        {
            const mtk::Set*   tSet  = aMesh.get_set_by_index( iSet );
            const std::string tName = tSet->get_set_name();
            std::smatch       tMatch;
            if ( tSet->get_set_type() != mtk::SetType::BULK or !std::regex_match( tName, tMatch, tBulkName ) )
            {
                continue;
            }
            Material_Cell tCell;
            tCell.mPhase = static_cast< uint >( std::stoul( tMatch[ 1 ].str() ) );
            if ( std::find( aPhases.begin(), aPhases.end(), tCell.mPhase ) == aPhases.end() )
            {
                continue;
            }

            for ( const mtk::Cluster* iCluster : tSet->get_clusters_on_set() )
            {
                for ( const mtk::Cell* iCell : iCluster->get_primary_cells_in_cluster() )
                {
                    // the corners are the first vertices
                    const mtk::Geometry_Type tType       = iCell->get_geometry_type();
                    const uint               tNumCorners = tType == mtk::Geometry_Type::TRI ? 3 : tType == mtk::Geometry_Type::HEX ? 8
                                                                                                                                   : 4;
                    const auto               tVertices   = iCell->get_vertex_pointers();
                    tCell.mCorners.clear();
                    for ( uint iVertex = 0; iVertex < tNumCorners; iVertex++ )
                    {
                        const Matrix< DDRMat > tCoordinates = tVertices( iVertex )->get_coords();
                        Point                  tPoint{};
                        for ( uint iAxis = 0; iAxis < tCoordinates.numel(); iAxis++ )
                        {
                            tPoint[ iAxis ] = tCoordinates( iAxis );
                        }
                        tCell.mCorners.push_back( tPoint );
                    }
                    tMaterial.push_back( tCell );
                }
            }
        }
        return tMaterial;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * A regular grid of points.
     */
    struct Sample_Grid
    {
        uint                   mNumberOfDimensions = 0;
        real                   mStep               = 0.0;
        Point                  mStart{};
        std::array< luint, 3 > mCount = { 1, 1, 1 };

        luint size() const
        {
            return mCount[ 0 ] * mCount[ 1 ] * mCount[ 2 ];
        }

        Point get_point( luint aIndex ) const
        {
            const std::array< luint, 3 > tPlace = { aIndex / ( mCount[ 1 ] * mCount[ 2 ] ), aIndex / mCount[ 2 ] % mCount[ 1 ], aIndex % mCount[ 2 ] };
            Point                        tPoint{};
            for ( uint iAxis = 0; iAxis < mNumberOfDimensions; iAxis++ )
            {
                tPoint[ iAxis ] = mStart[ iAxis ] + mStep * static_cast< real >( tPlace[ iAxis ] );
            }
            return tPoint;
        }

        /**
         * Calls a function with the index of every grid point within a distance of the bounding box of some points.
         */
        template< typename Function >
        void for_each_near( const Point* aCorners, uint aNumberOfCorners, real aDistance, const Function& aFunction ) const
        {
            std::array< luint, 3 > tFirst{};
            std::array< luint, 3 > tEnd = { 1, 1, 1 };
            for ( uint iAxis = 0; iAxis < mNumberOfDimensions; iAxis++ )
            {
                real tMinimum = MORIS_REAL_MAX;
                real tMaximum = -MORIS_REAL_MAX;
                for ( uint iCorner = 0; iCorner < aNumberOfCorners; iCorner++ )
                {
                    tMinimum = std::min( tMinimum, aCorners[ iCorner ][ iAxis ] );
                    tMaximum = std::max( tMaximum, aCorners[ iCorner ][ iAxis ] );
                }
                const real tLimit = static_cast< real >( mCount[ iAxis ] );
                tFirst[ iAxis ]   = static_cast< luint >( std::clamp( std::ceil( ( tMinimum - aDistance - mStart[ iAxis ] ) / mStep ), 0.0, tLimit ) );
                tEnd[ iAxis ]     = static_cast< luint >( std::clamp( std::floor( ( tMaximum + aDistance - mStart[ iAxis ] ) / mStep ) + 1.0, 0.0, tLimit ) );
            }
            for ( luint iX = tFirst[ 0 ]; iX < tEnd[ 0 ]; iX++ )
            {
                for ( luint iY = tFirst[ 1 ]; iY < tEnd[ 1 ]; iY++ )
                {
                    for ( luint iZ = tFirst[ 2 ]; iZ < tEnd[ 2 ]; iZ++ )
                    {
                        aFunction( ( iX * mCount[ 1 ] + iY ) * mCount[ 2 ] + iZ );
                    }
                }
            }
        }
    };

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Puts sample points over the material of all processors.
     *
     * @param aSamples Number of points. If it is above the limit, the grid must not be used.
     */
    static Sample_Grid create_sample_grid( const Vector< const Material_Cell* >& aCells, uint aNumberOfDimensions, real aCellLength, real& aSamples )
    {
        std::array< real, 6 > tBounds;    // the lowest coordinates, and the highest ones with the other sign
        tBounds.fill( MORIS_REAL_MAX );
        for ( const Material_Cell* iCell : aCells )
        {
            for ( const Point& iCorner : iCell->mCorners )
            {
                for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                {
                    tBounds[ iAxis ]     = std::min( tBounds[ iAxis ], iCorner[ iAxis ] );
                    tBounds[ iAxis + 3 ] = std::min( tBounds[ iAxis + 3 ], -iCorner[ iAxis ] );
                }
            }
        }
        MPI_Allreduce( MPI_IN_PLACE, tBounds.data(), 6, MPI_DOUBLE, MPI_MIN, get_comm() );

        Sample_Grid tGrid;
        tGrid.mNumberOfDimensions = aNumberOfDimensions;
        tGrid.mStep               = aCellLength / sSamplesPerCell;
        aSamples                  = 1.0;
        for ( uint iAxis = 0; iAxis < aNumberOfDimensions; iAxis++ )
        {
            // half a step from the sides of the bounding box, which often are surfaces
            const real tCount     = std::max( 1.0, std::ceil( ( -tBounds[ iAxis + 3 ] - tBounds[ iAxis ] ) / tGrid.mStep ) );
            tGrid.mStart[ iAxis ] = 0.5 * ( tBounds[ iAxis ] - tBounds[ iAxis + 3 ] - ( tCount - 1.0 ) * tGrid.mStep );
            tGrid.mCount[ iAxis ] = static_cast< luint >( tCount );
            aSamples *= tCount;
        }
        return tGrid;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets how deep every sample point is inside a phase, up to a largest depth. It is 0 outside.
     */
    static std::vector< float > get_depths(
            const Sample_Grid&                    aGrid,
            const Vector< const Wall_Facet* >&    aFacets,
            const Vector< const Material_Cell* >& aCells,
            real                                  aLargestDepth )
    {
        const uint tNumberOfDimensions = aGrid.mNumberOfDimensions;
        const int  tSize               = static_cast< int >( aGrid.size() );

        std::vector< unsigned char > tIsInside( aGrid.size(), 0 );
        for ( const Material_Cell* iCell : aCells )
        {
            aGrid.for_each_near( iCell->mCorners.memptr(), iCell->mCorners.size(), 0.0, [ & ]( luint aIndex ) {
                if ( tIsInside[ aIndex ] == 0 and is_inside( aGrid.get_point( aIndex ), *iCell, tNumberOfDimensions ) )
                {
                    tIsInside[ aIndex ] = 1;
                }
            } );
        }
        MPI_Allreduce( MPI_IN_PLACE, tIsInside.data(), tSize, MPI_UNSIGNED_CHAR, MPI_MAX, get_comm() );

        std::vector< float > tDepths( aGrid.size() );
        for ( luint iPoint = 0; iPoint < aGrid.size(); iPoint++ )
        {
            tDepths[ iPoint ] = tIsInside[ iPoint ] == 1 ? static_cast< float >( aLargestDepth ) : 0.0f;
        }
        for ( const Wall_Facet* iFacet : aFacets )
        {
            aGrid.for_each_near( iFacet->mCorners.data(), tNumberOfDimensions, aLargestDepth, [ & ]( luint aIndex ) {
                if ( tDepths[ aIndex ] > 0.0f )
                {
                    tDepths[ aIndex ] = std::min( tDepths[ aIndex ], static_cast< float >( get_distance( aGrid.get_point( aIndex ), *iFacet, tNumberOfDimensions ) ) );
                }
            } );
        }
        MPI_Allreduce( MPI_IN_PLACE, tDepths.data(), tSize, MPI_FLOAT, MPI_MIN, get_comm() );
        return tDepths;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Adds the points from the deepest to the shallowest and keeps track of the pieces that they form. The last time that two pieces
     * grow together is at the narrowest neck.
     */
    static void connect( const Sample_Grid& aGrid, const std::vector< float >& aDepths, real aLargestDepth, real aCellLength, Narrowest_Neck& aNeck )
    {
        std::vector< uint > tOrder;
        for ( luint iPoint = 0; iPoint < aGrid.size(); iPoint++ )
        {
            if ( aDepths[ iPoint ] > 0.0f )
            {
                tOrder.push_back( iPoint );
            }
        }
        std::stable_sort( tOrder.begin(), tOrder.end(), [ &aDepths ]( uint aA, uint aB ) { return aDepths[ aA ] > aDepths[ aB ]; } );

        // each point leads to another point of its piece, and in the end to the one that counts the points
        std::vector< uint > tNext( aGrid.size() );
        std::iota( tNext.begin(), tNext.end(), 0 );
        std::vector< uint >  tCount( aGrid.size(), 0 );
        std::vector< float > tDeepest = aDepths;
        auto                 tFind    = [ &tNext ]( luint aPoint ) {
            while ( tNext[ aPoint ] != aPoint )
            {
                tNext[ aPoint ] = tNext[ tNext[ aPoint ] ];
                aPoint          = tNext[ aPoint ];
            }
            return aPoint;
        };

        const real tSmallest = sSmallestPiece * std::pow( sSamplesPerCell, aGrid.mNumberOfDimensions );
        for ( luint iPoint : tOrder )
        {
            tCount[ iPoint ] = 1;

            // the points around this one, also over the corners. Those that are not added yet have no count.
            const Point tPoint = aGrid.get_point( iPoint );
            aGrid.for_each_near( &tPoint, 1, 1.5 * aGrid.mStep, [ & ]( luint aNeighbor ) {
                luint tA = tFind( iPoint );
                luint tB = tFind( aNeighbor );
                if ( tCount[ tB ] == 0 or tA == tB )
                {
                    return;
                }
                if ( tCount[ tA ] < tCount[ tB ] )
                {
                    std::swap( tA, tB );
                }
                const real tDepth = aDepths[ iPoint ];
                if ( tCount[ tB ] >= tSmallest and tDepth < aLargestDepth and std::min( tDeepest[ tA ], tDeepest[ tB ] ) - tDepth > 0.99 * sDeeper * aCellLength )
                {
                    aNeck.mWidth    = 2.0 * tDepth;
                    aNeck.mCells    = aNeck.mWidth / aCellLength;
                    aNeck.mPosition = tPoint;
                }
                tNext[ tB ] = tA;
                tCount[ tA ] += tCount[ tB ];
                tDeepest[ tA ] = std::max( tDeepest[ tA ], tDeepest[ tB ] );
            } );
        }

        aNeck.mPieces = std::count_if( tOrder.begin(), tOrder.end(), [ & ]( luint aPoint ) { return tNext[ aPoint ] == aPoint and tCount[ aPoint ] >= tSmallest; } );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Narrowest_Neck >
    find_narrowest_necks(
            const Vector< Wall_Facet >&    aFacets,
            const Vector< Material_Cell >& aCells,
            const Vector< uint >&          aPhases,
            uint                           aNumberOfDimensions,
            real                           aMaximumCells )
    {
        Vector< Narrowest_Neck > tNecks( aPhases.size() );
        for ( uint iPhase = 0; iPhase < aPhases.size(); iPhase++ )
        {
            tNecks( iPhase ).mPhase = aPhases( iPhase );

            Vector< const Wall_Facet* > tFacets;
            real                        tCellLength = MORIS_REAL_MAX;
            for ( const Wall_Facet& iFacet : aFacets )
            {
                if ( iFacet.mPhase == aPhases( iPhase ) )
                {
                    tFacets.push_back( &iFacet );
                    tCellLength = std::min( tCellLength, iFacet.mCellLength );
                }
            }
            Vector< const Material_Cell* > tCells;
            for ( const Material_Cell& iCell : aCells )
            {
                if ( iCell.mPhase == aPhases( iPhase ) )
                {
                    tCells.push_back( &iCell );
                }
            }
            tCellLength = min_all( tCellLength );
            if ( sum_all( static_cast< uint >( tCells.size() ) ) == 0 or tCellLength == MORIS_REAL_MAX )
            {
                continue;
            }

            const real        tLargestDepth = 0.5 * aMaximumCells * tCellLength;
            real              tSamples      = 0.0;
            const Sample_Grid tGrid         = create_sample_grid( tCells, aNumberOfDimensions, tCellLength, tSamples );
            if ( tSamples > sMaximumSamples )
            {
                tNecks( iPhase ).mSamples = tSamples;
                continue;
            }
            const std::vector< float > tDepths = get_depths( tGrid, tFacets, tCells, tLargestDepth + sDeeper * tCellLength );

            // every processor has all points, so all get the same result
            Narrowest_Neck& tNeck = tNecks( iPhase );
            connect( tGrid, tDepths, tLargestDepth, tCellLength, tNeck );
            if ( tNeck.mWidth == MORIS_REAL_MAX )
            {
                continue;
            }
            const bool tIsAtSide = std::any_of( tFacets.begin(), tFacets.end(), [ & ]( const Wall_Facet* aFacet ) {
                return aFacet->mNeighbor == MORIS_UINT_MAX and get_distance( tNeck.mPosition, *aFacet, aNumberOfDimensions ) < 0.5 * tNeck.mWidth + tGrid.mStep;
            } );
            tNeck.mIsAtSide      = all_lor( tIsAtSide );
        }
        return tNecks;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string
    describe_neck(
            const Narrowest_Neck& aNeck,
            uint                  aNumberOfDimensions,
            real                  aMinimumCells )
    {
        char        tText[ 512 ];
        std::string tDescription;
        if ( aNeck.mSamples > 0.0 )
        {
            std::snprintf( tText,
                    sizeof( tText ),
                    "Phase %u is too large to look for narrow necks. It needs %.2g sample points, and the limit is %.2g.",
                    aNeck.mPhase,
                    aNeck.mSamples,
                    sMaximumSamples );
            return tText;
        }
        if ( aNeck.mPieces > 1 )
        {
            std::snprintf( tText, sizeof( tText ), "Phase %u is in %u loose pieces.", aNeck.mPhase, aNeck.mPieces );
            tDescription = tText;
        }
        if ( aNeck.mCells < aMinimumCells )
        {
            std::string tPosition;
            for ( uint iAxis = 0; iAxis < aNumberOfDimensions; iAxis++ )
            {
                std::snprintf( tText, sizeof( tText ), "%s%.4g", iAxis == 0 ? "" : ", ", aNeck.mPosition[ iAxis ] );
                tPosition += tText;
            }
            std::snprintf( tText,
                    sizeof( tText ),
                    "%sPhase %u hangs together by a neck that is only %.2g cells (%.3g) wide, at (%s). It needs %.3g cells.%s",
                    tDescription.empty() ? "" : " ",
                    aNeck.mPhase,
                    aNeck.mCells,
                    aNeck.mWidth,
                    tPosition.c_str(),
                    aMinimumCells,
                    aNeck.mIsAtSide ? " It is at a side of the domain. If that is a symmetry plane, the whole neck is twice as wide." : "" );
            tDescription += tText;
        }
        return tDescription;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
