/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_BVH.cpp
 *
 */

#include "cl_SDF_BVH.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace moris::sdf
{
    //-------------------------------------------------------------------------------

    namespace
    {
        const real gBVHInfinity = std::numeric_limits< real >::infinity();
        const real gBVHPi       = 3.14159265358979323846;

        // number of entries a traversal stack can hold. The tree is split at the median, so its depth is at most
        // log2( number of facets ) + 1, which is far below this
        const uint gBVHStackSize = 96;

        // directions that are cast in if no coordinate axis gives a consistent crossing count
        const uint gBVHNumObliqueDirections                               = 4;
        const real gBVHObliqueDirections[ gBVHNumObliqueDirections ][ 3 ] = {
            { 0.61803398875, 0.41421356237, 0.73205080757 },
            { -0.31415926535, 0.84775906502, 0.27182818284 },
            { 0.57735026919, -0.70710678118, 0.40824829046 },
            { 0.14285714285, 0.37796447300, -0.91651513899 }
        };

        //-------------------------------------------------------------------------------

        /**
         * Sign of the orientation of the 2D triangle ( A, B, P ), where P is the origin moved by ( e, e^2 ) with e
         * infinitesimal. Never zero unless A == B. Antisymmetric in A and B, and bitwise identical for every facet
         * that uses the edge, which is what makes the crossing count watertight.
         *
         * @param aValue return variable, orientation of ( A, B, origin )
         */
        inline int
        edge_sign(
                real  aAx,
                real  aAy,
                real  aBx,
                real  aBy,
                real& aValue )
        {
            aValue = aAx * aBy - aAy * aBx;

            if ( aValue > 0.0 ) return 1;
            if ( aValue < 0.0 ) return -1;

            // the origin lies on the line through the edge: decide with the first order term of the perturbation ...
            if ( aAy > aBy ) return 1;
            if ( aAy < aBy ) return -1;

            // ... and then with the second order term
            if ( aBx > aAx ) return 1;
            if ( aBx < aAx ) return -1;

            return 0;
        }
    }    // namespace

    //-------------------------------------------------------------------------------

    BVH::BVH(
            uint                       aDimension,
            const std::vector< real >& aFacetCoordinates,
            uint                       aMaxLeafSize )
            : mDimension( aDimension )
            , mNumFacets( 0 )
            , mCoordinates( aFacetCoordinates )
    {
        if ( mDimension != 2 and mDimension != 3 )
        {
            throw std::invalid_argument( "SDF BVH: dimension must be 2 or 3" );
        }

        if ( mCoordinates.size() % ( mDimension * mDimension ) != 0 )
        {
            throw std::invalid_argument( "SDF BVH: size of coordinate array does not match the dimension" );
        }

        mNumFacets = mCoordinates.size() / ( mDimension * mDimension );

        this->build( std::max( aMaxLeafSize, uint( 1 ) ) );
    }

    //-------------------------------------------------------------------------------

    void
    BVH::build( uint aMaxLeafSize )
    {
        mFacetOrder.resize( mNumFacets );
        std::iota( mFacetOrder.begin(), mFacetOrder.end(), 0 );

        mNodes.clear();

        if ( mNumFacets == 0 )
        {
            return;
        }

        mNodes.reserve( 2 * ( mNumFacets / aMaxLeafSize + 1 ) );

        // bounding boxes and centers of the facets
        std::vector< real > tFacetBounds( 9 * mNumFacets, 0.0 );

        real tMin[ 3 ]         = { 0.0, 0.0, 0.0 };
        real tMax[ 3 ]         = { 0.0, 0.0, 0.0 };
        real tMaxAbsCoordinate = 0.0;

        for ( uint iFacet = 0; iFacet < mNumFacets; ++iFacet )
        {
            for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
            {
                real tFacetMin = gBVHInfinity;
                real tFacetMax = -gBVHInfinity;
                for ( uint iVertex = 0; iVertex < mDimension; ++iVertex )
                {
                    real tCoordinate = this->get_vertex( iFacet, iVertex )[ iAxis ];
                    tFacetMin        = std::min( tFacetMin, tCoordinate );
                    tFacetMax        = std::max( tFacetMax, tCoordinate );
                }
                tFacetBounds[ 9 * iFacet + iAxis ]     = tFacetMin;
                tFacetBounds[ 9 * iFacet + 3 + iAxis ] = tFacetMax;
                tFacetBounds[ 9 * iFacet + 6 + iAxis ] = 0.5 * ( tFacetMin + tFacetMax );

                tMin[ iAxis ] = iFacet == 0 ? tFacetMin : std::min( tMin[ iAxis ], tFacetMin );
                tMax[ iAxis ] = iFacet == 0 ? tFacetMax : std::max( tMax[ iAxis ], tFacetMax );

                tMaxAbsCoordinate = std::max( tMaxAbsCoordinate, std::max( std::abs( tFacetMin ), std::abs( tFacetMax ) ) );
            }
        }

        // length scales
        real tSum = 0.0;
        for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
        {
            tSum += ( tMax[ iAxis ] - tMin[ iAxis ] ) * ( tMax[ iAxis ] - tMin[ iAxis ] );
        }
        mDiagonal         = std::sqrt( tSum );
        mSurfaceTolerance = 1e-12 * std::max( mDiagonal, tMaxAbsCoordinate );

        // boxes are stored slightly enlarged, so that round-off in the box test can never reject a facet
        // that the facet test would accept
        real tPadding = 1e-9 * mDiagonal + 1e-12 * tMaxAbsCoordinate + std::numeric_limits< real >::min();

        this->build_node( tFacetBounds, 0, mNumFacets, aMaxLeafSize, tPadding );
    }

    //-------------------------------------------------------------------------------

    uint
    BVH::build_node(
            const std::vector< real >& aFacetBounds,
            uint                       aFirst,
            uint                       aCount,
            uint                       aMaxLeafSize,
            real                       aPadding )
    {
        uint tNodeIndex = mNodes.size();
        mNodes.emplace_back();

        // bounding box of the facets and of their centers
        real tMin[ 3 ]       = { 0.0, 0.0, 0.0 };
        real tMax[ 3 ]       = { 0.0, 0.0, 0.0 };
        real tCenterMin[ 3 ] = { 0.0, 0.0, 0.0 };
        real tCenterMax[ 3 ] = { 0.0, 0.0, 0.0 };

        for ( uint iPosition = aFirst; iPosition < aFirst + aCount; ++iPosition )
        {
            const real* tBounds  = &aFacetBounds[ 9 * mFacetOrder[ iPosition ] ];
            bool        tIsFirst = iPosition == aFirst;
            for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
            {
                tMin[ iAxis ]       = tIsFirst ? tBounds[ iAxis ] : std::min( tMin[ iAxis ], tBounds[ iAxis ] );
                tMax[ iAxis ]       = tIsFirst ? tBounds[ 3 + iAxis ] : std::max( tMax[ iAxis ], tBounds[ 3 + iAxis ] );
                tCenterMin[ iAxis ] = tIsFirst ? tBounds[ 6 + iAxis ] : std::min( tCenterMin[ iAxis ], tBounds[ 6 + iAxis ] );
                tCenterMax[ iAxis ] = tIsFirst ? tBounds[ 6 + iAxis ] : std::max( tCenterMax[ iAxis ], tBounds[ 6 + iAxis ] );
            }
        }

        for ( uint iAxis = 0; iAxis < 3; ++iAxis )
        {
            mNodes[ tNodeIndex ].mMin[ iAxis ] = tMin[ iAxis ] - aPadding;
            mNodes[ tNodeIndex ].mMax[ iAxis ] = tMax[ iAxis ] + aPadding;
        }

        // leaf
        if ( aCount <= aMaxLeafSize )
        {
            mNodes[ tNodeIndex ].mFirst = aFirst;
            mNodes[ tNodeIndex ].mCount = aCount;
            return tNodeIndex;
        }

        // split along the axis in which the facet centers are spread the most
        uint tSplitAxis = 0;
        for ( uint iAxis = 1; iAxis < mDimension; ++iAxis )
        {
            if ( tCenterMax[ iAxis ] - tCenterMin[ iAxis ] > tCenterMax[ tSplitAxis ] - tCenterMin[ tSplitAxis ] )
            {
                tSplitAxis = iAxis;
            }
        }

        // split at the median, this bounds the depth of the tree by log2 of the number of facets
        uint tHalf  = aCount / 2;
        auto tBegin = mFacetOrder.begin() + aFirst;
        std::nth_element( tBegin, tBegin + tHalf, tBegin + aCount, [ & ]( uint aFacetA, uint aFacetB ) {
            real tCenterA = aFacetBounds[ 9 * aFacetA + 6 + tSplitAxis ];
            real tCenterB = aFacetBounds[ 9 * aFacetB + 6 + tSplitAxis ];
            return tCenterA < tCenterB or ( tCenterA == tCenterB and aFacetA < aFacetB );
        } );

        // first child directly follows this node
        this->build_node( aFacetBounds, aFirst, tHalf, aMaxLeafSize, aPadding );
        uint tSecondChild = this->build_node( aFacetBounds, aFirst + tHalf, aCount - tHalf, aMaxLeafSize, aPadding );

        // do not hold a reference to the node across the recursion, the vector may have been reallocated
        mNodes[ tNodeIndex ].mFirst = tSecondChild;
        mNodes[ tNodeIndex ].mCount = 0;

        return tNodeIndex;
    }

    //-------------------------------------------------------------------------------

    BVH::Line
    BVH::setup_line(
            const real* aOrigin,
            const real* aDirection,
            real        aMinParameter,
            real        aMaxParameter ) const
    {
        Line tLine;
        tLine.mOrigin               = aOrigin;
        tLine.mDirection            = aDirection;
        tLine.mMin                  = aMinParameter;
        tLine.mMax                  = aMaxParameter;
        tLine.mKx                   = 0;
        tLine.mKy                   = 1;
        tLine.mKz                   = 2;
        tLine.mSx                   = 0.0;
        tLine.mSy                   = 0.0;
        tLine.mSz                   = 0.0;
        tLine.mInverseLengthSquared = 0.0;

        if ( mDimension == 2 )
        {
            real tLengthSquared = aDirection[ 0 ] * aDirection[ 0 ] + aDirection[ 1 ] * aDirection[ 1 ];
            if ( not( tLengthSquared > 0.0 ) )
            {
                throw std::invalid_argument( "SDF BVH: line direction has zero length" );
            }
            tLine.mInverseLengthSquared = 1.0 / tLengthSquared;
        }
        else
        {
            // the axis in which the direction is largest becomes the third axis
            uint tKz = 0;
            if ( std::abs( aDirection[ 1 ] ) > std::abs( aDirection[ tKz ] ) ) tKz = 1;
            if ( std::abs( aDirection[ 2 ] ) > std::abs( aDirection[ tKz ] ) ) tKz = 2;

            if ( not( std::abs( aDirection[ tKz ] ) > 0.0 ) )
            {
                throw std::invalid_argument( "SDF BVH: line direction has zero length" );
            }

            tLine.mKz = tKz;
            tLine.mKx = ( tKz + 1 ) % 3;
            tLine.mKy = ( tKz + 2 ) % 3;

            // shear that maps the direction on to the third axis. Zero for a cast along a coordinate axis,
            // in which case the facet test only subtracts and multiplies the original coordinates
            tLine.mSx = aDirection[ tLine.mKx ] / aDirection[ tKz ];
            tLine.mSy = aDirection[ tLine.mKy ] / aDirection[ tKz ];
            tLine.mSz = 1.0 / aDirection[ tKz ];
        }

        return tLine;
    }

    //-------------------------------------------------------------------------------

    bool
    BVH::line_hits_node(
            const Line& aLine,
            const Node& aNode ) const
    {
        real tLow  = aLine.mMin;
        real tHigh = aLine.mMax;

        for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
        {
            real tOrigin    = aLine.mOrigin[ iAxis ];
            real tDirection = aLine.mDirection[ iAxis ];

            if ( tDirection == 0.0 )
            {
                if ( tOrigin < aNode.mMin[ iAxis ] or tOrigin > aNode.mMax[ iAxis ] )
                {
                    return false;
                }
            }
            else
            {
                real tFirst  = ( aNode.mMin[ iAxis ] - tOrigin ) / tDirection;
                real tSecond = ( aNode.mMax[ iAxis ] - tOrigin ) / tDirection;
                if ( tFirst > tSecond )
                {
                    std::swap( tFirst, tSecond );
                }
                tLow  = std::max( tLow, tFirst );
                tHigh = std::min( tHigh, tSecond );
                if ( tLow > tHigh )
                {
                    return false;
                }
            }
        }

        return true;
    }

    //-------------------------------------------------------------------------------

    bool
    BVH::intersect_facet(
            const Line& aLine,
            uint        aFacet,
            real&       aParameter ) const
    {
        const real* tOrigin = aLine.mOrigin;

        if ( mDimension == 2 )
        {
            const real* tA = this->get_vertex( aFacet, 0 );
            const real* tB = this->get_vertex( aFacet, 1 );

            const real* tDirection = aLine.mDirection;

            // on which side of the line the two vertices are. Depends on the vertex only, so all facets
            // that share a vertex agree. A vertex on the line counts to the positive side,
            // which is the same as moving the line by an infinitesimal amount to the negative side.
            real tSideA = tDirection[ 0 ] * ( tA[ 1 ] - tOrigin[ 1 ] ) - tDirection[ 1 ] * ( tA[ 0 ] - tOrigin[ 0 ] );
            real tSideB = tDirection[ 0 ] * ( tB[ 1 ] - tOrigin[ 1 ] ) - tDirection[ 1 ] * ( tB[ 0 ] - tOrigin[ 0 ] );

            if ( ( tSideA >= 0.0 ) == ( tSideB >= 0.0 ) )
            {
                return false;
            }

            // line parameters of the vertices, and of the crossing by interpolation
            real tParameterA = ( ( tA[ 0 ] - tOrigin[ 0 ] ) * tDirection[ 0 ] + ( tA[ 1 ] - tOrigin[ 1 ] ) * tDirection[ 1 ] ) * aLine.mInverseLengthSquared;
            real tParameterB = ( ( tB[ 0 ] - tOrigin[ 0 ] ) * tDirection[ 0 ] + ( tB[ 1 ] - tOrigin[ 1 ] ) * tDirection[ 1 ] ) * aLine.mInverseLengthSquared;

            aParameter = tParameterA + ( tParameterB - tParameterA ) * ( tSideA / ( tSideA - tSideB ) );
        }
        else
        {
            const real* tA = this->get_vertex( aFacet, 0 );
            const real* tB = this->get_vertex( aFacet, 1 );
            const real* tC = this->get_vertex( aFacet, 2 );

            // vertices relative to the origin, sheared such that the line becomes the third axis.
            // Depends on the vertex only.
            real tAz = tA[ aLine.mKz ] - tOrigin[ aLine.mKz ];
            real tBz = tB[ aLine.mKz ] - tOrigin[ aLine.mKz ];
            real tCz = tC[ aLine.mKz ] - tOrigin[ aLine.mKz ];

            real tAx = ( tA[ aLine.mKx ] - tOrigin[ aLine.mKx ] ) - aLine.mSx * tAz;
            real tAy = ( tA[ aLine.mKy ] - tOrigin[ aLine.mKy ] ) - aLine.mSy * tAz;
            real tBx = ( tB[ aLine.mKx ] - tOrigin[ aLine.mKx ] ) - aLine.mSx * tBz;
            real tBy = ( tB[ aLine.mKy ] - tOrigin[ aLine.mKy ] ) - aLine.mSy * tBz;
            real tCx = ( tC[ aLine.mKx ] - tOrigin[ aLine.mKx ] ) - aLine.mSx * tCz;
            real tCy = ( tC[ aLine.mKy ] - tOrigin[ aLine.mKy ] ) - aLine.mSy * tCz;

            // the line crosses the triangle if the origin of the sheared plane is on the same side of all three edges
            real tWeightA;
            real tWeightB;
            real tWeightC;
            int  tSignA = edge_sign( tBx, tBy, tCx, tCy, tWeightA );
            int  tSignB = edge_sign( tCx, tCy, tAx, tAy, tWeightB );
            int  tSignC = edge_sign( tAx, tAy, tBx, tBy, tWeightC );

            if ( tSignA == 0 or tSignA != tSignB or tSignA != tSignC )
            {
                return false;
            }

            // twice the area of the triangle as seen along the line. Zero if the triangle is parallel to the line
            real tDeterminant = tWeightA + tWeightB + tWeightC;
            if ( tDeterminant == 0.0 )
            {
                return false;
            }

            // line parameter by barycentric interpolation
            aParameter = ( tWeightA * tAz + tWeightB * tBz + tWeightC * tCz ) / tDeterminant * aLine.mSz;
        }

        return aParameter >= aLine.mMin and aParameter <= aLine.mMax;
    }

    //-------------------------------------------------------------------------------

    void
    BVH::intersect_line(
            const real*             aOrigin,
            const real*             aDirection,
            real                    aMinParameter,
            real                    aMaxParameter,
            std::vector< BVH_Hit >& aHits ) const
    {
        aHits.clear();

        if ( mNodes.empty() )
        {
            return;
        }

        Line tLine = this->setup_line( aOrigin, aDirection, aMinParameter, aMaxParameter );

        uint tStack[ gBVHStackSize ];
        uint tStackSize        = 0;
        tStack[ tStackSize++ ] = 0;

        while ( tStackSize > 0 )
        {
            uint        tNodeIndex = tStack[ --tStackSize ];
            const Node& tNode      = mNodes[ tNodeIndex ];

            if ( not this->line_hits_node( tLine, tNode ) )
            {
                continue;
            }

            if ( tNode.mCount > 0 )
            {
                for ( uint iPosition = tNode.mFirst; iPosition < tNode.mFirst + tNode.mCount; ++iPosition )
                {
                    real tParameter;
                    if ( this->intersect_facet( tLine, mFacetOrder[ iPosition ], tParameter ) )
                    {
                        aHits.push_back( { tParameter, mFacetOrder[ iPosition ] } );
                    }
                }
            }
            else
            {
                tStack[ tStackSize++ ] = tNode.mFirst;
                tStack[ tStackSize++ ] = tNodeIndex + 1;
            }
        }

        std::sort( aHits.begin(), aHits.end(), []( const BVH_Hit& aA, const BVH_Hit& aB ) {
            return aA.mParameter < aB.mParameter or ( aA.mParameter == aB.mParameter and aA.mFacet < aB.mFacet );
        } );
    }

    //-------------------------------------------------------------------------------

    void
    BVH::intersect_line_all_facets(
            const real*             aOrigin,
            const real*             aDirection,
            real                    aMinParameter,
            real                    aMaxParameter,
            std::vector< BVH_Hit >& aHits ) const
    {
        aHits.clear();

        Line tLine = this->setup_line( aOrigin, aDirection, aMinParameter, aMaxParameter );

        for ( uint iFacet = 0; iFacet < mNumFacets; ++iFacet )
        {
            real tParameter;
            if ( this->intersect_facet( tLine, iFacet, tParameter ) )
            {
                aHits.push_back( { tParameter, iFacet } );
            }
        }

        std::sort( aHits.begin(), aHits.end(), []( const BVH_Hit& aA, const BVH_Hit& aB ) {
            return aA.mParameter < aB.mParameter or ( aA.mParameter == aB.mParameter and aA.mFacet < aB.mFacet );
        } );
    }

    //-------------------------------------------------------------------------------

    bool
    BVH::count_crossings(
            const real*             aPoint,
            const real*             aDirection,
            std::vector< BVH_Hit >& aHits,
            uint&                   aNumAhead,
            uint&                   aNumBehind ) const
    {
        this->intersect_line( aPoint, aDirection, -gBVHInfinity, gBVHInfinity, aHits );

        real tLength = 0.0;
        for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
        {
            tLength += aDirection[ iAxis ] * aDirection[ iAxis ];
        }
        tLength = std::sqrt( tLength );

        aNumAhead  = 0;
        aNumBehind = 0;

        for ( const BVH_Hit& tHit : aHits )
        {
            if ( std::abs( tHit.mParameter ) * tLength <= mSurfaceTolerance )
            {
                return false;
            }

            if ( tHit.mParameter > 0.0 )
            {
                ++aNumAhead;
            }
            else
            {
                ++aNumBehind;
            }
        }

        return true;
    }

    //-------------------------------------------------------------------------------

    real
    BVH::compute_squared_distance_to_facet(
            const real* aPoint,
            uint        aFacet ) const
    {
        // vectors from the first vertex. Third component is zero in 2D
        real tAB[ 3 ] = { 0.0, 0.0, 0.0 };
        real tAC[ 3 ] = { 0.0, 0.0, 0.0 };
        real tAP[ 3 ] = { 0.0, 0.0, 0.0 };

        const real* tA = this->get_vertex( aFacet, 0 );
        const real* tB = this->get_vertex( aFacet, 1 );
        for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
        {
            tAB[ iAxis ] = tB[ iAxis ] - tA[ iAxis ];
            tAP[ iAxis ] = aPoint[ iAxis ] - tA[ iAxis ];
        }

        auto tDot = []( const real* aU, const real* aV ) {
            return aU[ 0 ] * aV[ 0 ] + aU[ 1 ] * aV[ 1 ] + aU[ 2 ] * aV[ 2 ];
        };

        // squared distance of P to the point A + aS * AB + aT * AC
        auto tSquaredDistance = [ & ]( real aS, real aT ) {
            real tSum = 0.0;
            for ( uint iAxis = 0; iAxis < 3; ++iAxis )
            {
                real tDifference = tAP[ iAxis ] - aS * tAB[ iAxis ] - aT * tAC[ iAxis ];
                tSum += tDifference * tDifference;
            }
            return tSum;
        };

        // closest point on a segment from the origin along aEdge, as fraction of the segment
        auto tClamp = [ & ]( real aNumerator, real aDenominator ) {
            return aDenominator > 0.0 ? std::min( std::max( aNumerator / aDenominator, 0.0 ), 1.0 ) : 0.0;
        };

        real tD1 = tDot( tAB, tAP );
        real tBB = tDot( tAB, tAB );

        if ( mDimension == 2 )
        {
            return tSquaredDistance( tClamp( tD1, tBB ), 0.0 );
        }

        const real* tC = this->get_vertex( aFacet, 2 );
        for ( uint iAxis = 0; iAxis < 3; ++iAxis )
        {
            tAC[ iAxis ] = tC[ iAxis ] - tA[ iAxis ];
        }

        // projection on to the plane of the triangle in barycentric coordinates
        real tD2          = tDot( tAC, tAP );
        real tCC          = tDot( tAC, tAC );
        real tBC          = tDot( tAB, tAC );
        real tDeterminant = tBB * tCC - tBC * tBC;

        if ( tDeterminant > 0.0 )
        {
            real tS = ( tCC * tD1 - tBC * tD2 ) / tDeterminant;
            real tT = ( tBB * tD2 - tBC * tD1 ) / tDeterminant;
            if ( tS >= 0.0 and tT >= 0.0 and tS + tT <= 1.0 )
            {
                return tSquaredDistance( tS, tT );
            }
        }

        // otherwise the closest point is on one of the three edges
        real tDistanceAB = tSquaredDistance( tClamp( tD1, tBB ), 0.0 );
        real tDistanceAC = tSquaredDistance( 0.0, tClamp( tD2, tCC ) );

        // edge BC: B + u * ( C - B ) = A + ( 1 - u ) * AB + u * AC
        real tU          = tClamp( tBB - tBC - tD1 + tD2, tBB - 2.0 * tBC + tCC );
        real tDistanceBC = tSquaredDistance( 1.0 - tU, tU );

        return std::min( tDistanceAB, std::min( tDistanceAC, tDistanceBC ) );
    }

    //-------------------------------------------------------------------------------

    template< typename Function >
    bool
    BVH::visit_facets_at_point(
            const real* aPoint,
            Function    aFunction ) const
    {
        if ( mNodes.empty() )
        {
            return false;
        }

        real tSquaredTolerance = mSurfaceTolerance * mSurfaceTolerance;

        uint tStack[ gBVHStackSize ];
        uint tStackSize        = 0;
        tStack[ tStackSize++ ] = 0;

        while ( tStackSize > 0 )
        {
            uint        tNodeIndex = tStack[ --tStackSize ];
            const Node& tNode      = mNodes[ tNodeIndex ];

            // boxes are enlarged by much more than the surface tolerance
            bool tIsInBox = true;
            for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
            {
                tIsInBox = tIsInBox and aPoint[ iAxis ] >= tNode.mMin[ iAxis ] and aPoint[ iAxis ] <= tNode.mMax[ iAxis ];
            }
            if ( not tIsInBox )
            {
                continue;
            }

            if ( tNode.mCount > 0 )
            {
                for ( uint iPosition = tNode.mFirst; iPosition < tNode.mFirst + tNode.mCount; ++iPosition )
                {
                    if ( this->compute_squared_distance_to_facet( aPoint, mFacetOrder[ iPosition ] ) <= tSquaredTolerance
                            and aFunction( mFacetOrder[ iPosition ] ) )
                    {
                        return true;
                    }
                }
            }
            else
            {
                tStack[ tStackSize++ ] = tNode.mFirst;
                tStack[ tStackSize++ ] = tNodeIndex + 1;
            }
        }

        return false;
    }

    //-------------------------------------------------------------------------------

    bool
    BVH::is_on_surface( const real* aPoint ) const
    {
        return this->visit_facets_at_point( aPoint, []( uint ) { return true; } );
    }

    //-------------------------------------------------------------------------------

    std::vector< uint >
    BVH::find_facets_at_point( const real* aPoint ) const
    {
        std::vector< uint > tFacets;
        this->visit_facets_at_point( aPoint, [ & ]( uint aFacet ) {
            tFacets.push_back( aFacet );
            return false;
        } );
        std::sort( tFacets.begin(), tFacets.end() );
        return tFacets;
    }

    //-------------------------------------------------------------------------------

    uint
    BVH::find_closest_facet(
            const real* aPoint,
            real*       aDistance ) const
    {
        uint tClosestFacet     = MORIS_UINT_MAX;
        real tSmallestDistance = MORIS_REAL_MAX;
        if ( mNodes.empty() )
        {
            return tClosestFacet;
        }

        // squared distance to the box of a node, which is a lower bound for all facets in it
        auto tGetBoxDistance = [ & ]( uint aNodeIndex ) {
            const Node& tNode     = mNodes[ aNodeIndex ];
            real        tDistance = 0.0;
            for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
            {
                real tOutside = std::max( { tNode.mMin[ iAxis ] - aPoint[ iAxis ], aPoint[ iAxis ] - tNode.mMax[ iAxis ], 0.0 } );
                tDistance += tOutside * tOutside;
            }
            return tDistance;
        };

        uint tStack[ gBVHStackSize ];
        uint tStackSize        = 0;
        tStack[ tStackSize++ ] = 0;

        while ( tStackSize > 0 )
        {
            uint        tNodeIndex = tStack[ --tStackSize ];
            const Node& tNode      = mNodes[ tNodeIndex ];
            if ( tGetBoxDistance( tNodeIndex ) > tSmallestDistance )
            {
                continue;
            }

            if ( tNode.mCount > 0 )
            {
                for ( uint iPosition = tNode.mFirst; iPosition < tNode.mFirst + tNode.mCount; ++iPosition )
                {
                    uint tFacet    = mFacetOrder[ iPosition ];
                    real tDistance = this->compute_squared_distance_to_facet( aPoint, tFacet );
                    if ( tDistance < tSmallestDistance or ( tDistance == tSmallestDistance and tFacet < tClosestFacet ) )
                    {
                        tSmallestDistance = tDistance;
                        tClosestFacet     = tFacet;
                    }
                }
            }
            else
            {
                // visit the closer child first
                uint tFirst  = tNodeIndex + 1;
                uint tSecond = tNode.mFirst;
                if ( tGetBoxDistance( tFirst ) > tGetBoxDistance( tSecond ) )
                {
                    std::swap( tFirst, tSecond );
                }
                tStack[ tStackSize++ ] = tSecond;
                tStack[ tStackSize++ ] = tFirst;
            }
        }
        if ( aDistance )
        {
            *aDistance = std::sqrt( tSmallestDistance );
        }
        return tClosestFacet;
    }

    //-------------------------------------------------------------------------------

    BVH_Region
    BVH::get_region(
            const real*     aPoint,
            BVH_Resolution* aResolution ) const
    {
        BVH_Resolution  tDummy;
        BVH_Resolution& tResolution = aResolution ? *aResolution : tDummy;

        std::vector< BVH_Hit > tHits;
        uint                   tNumAhead;
        uint                   tNumBehind;

        // step 0: a point on a facet is neither inside nor outside
        if ( this->is_on_surface( aPoint ) )
        {
            tResolution = BVH_Resolution::ON_SURFACE;
            return BVH_Region::ON_SURFACE;
        }

        // step 1: coordinate axes
        for ( uint iAxis = 0; iAxis < mDimension; ++iAxis )
        {
            real tDirection[ 3 ] = { 0.0, 0.0, 0.0 };
            tDirection[ iAxis ]  = 1.0;

            if ( not this->count_crossings( aPoint, tDirection, tHits, tNumAhead, tNumBehind ) )
            {
                tResolution = BVH_Resolution::ON_SURFACE;
                return BVH_Region::ON_SURFACE;
            }

            // a closed surface is crossed an even number of times by every line
            if ( ( tNumAhead + tNumBehind ) % 2 == 0 )
            {
                tResolution = BVH_Resolution::AXIS_CAST;
                return tNumAhead % 2 == 1 ? BVH_Region::INSIDE : BVH_Region::OUTSIDE;
            }
        }

        // step 2: fixed oblique directions
        for ( uint iDirection = 0; iDirection < gBVHNumObliqueDirections; ++iDirection )
        {
            if ( not this->count_crossings( aPoint, gBVHObliqueDirections[ iDirection ], tHits, tNumAhead, tNumBehind ) )
            {
                tResolution = BVH_Resolution::ON_SURFACE;
                return BVH_Region::ON_SURFACE;
            }

            if ( ( tNumAhead + tNumBehind ) % 2 == 0 )
            {
                tResolution = BVH_Resolution::OBLIQUE_CAST;
                return tNumAhead % 2 == 1 ? BVH_Region::INSIDE : BVH_Region::OUTSIDE;
            }
        }

        // step 3: the surface is open. Use the winding number
        tResolution = BVH_Resolution::WINDING_NUMBER;
        return std::abs( this->compute_winding_number( aPoint ) ) > 0.5 ? BVH_Region::INSIDE : BVH_Region::OUTSIDE;
    }

    //-------------------------------------------------------------------------------

    real
    BVH::compute_winding_number( const real* aPoint ) const
    {
        real tSum = 0.0;

        if ( mDimension == 2 )
        {
            // sum of the signed angles under which the segments are seen
            for ( uint iFacet = 0; iFacet < mNumFacets; ++iFacet )
            {
                const real* tA = this->get_vertex( iFacet, 0 );
                const real* tB = this->get_vertex( iFacet, 1 );

                real tAx = tA[ 0 ] - aPoint[ 0 ];
                real tAy = tA[ 1 ] - aPoint[ 1 ];
                real tBx = tB[ 0 ] - aPoint[ 0 ];
                real tBy = tB[ 1 ] - aPoint[ 1 ];

                tSum += std::atan2( tAx * tBy - tAy * tBx, tAx * tBx + tAy * tBy );
            }

            return tSum / ( 2.0 * gBVHPi );
        }

        // sum of the signed solid angles under which the triangles are seen (Van Oosterom and Strackee, 1983)
        for ( uint iFacet = 0; iFacet < mNumFacets; ++iFacet )
        {
            real tA[ 3 ];
            real tB[ 3 ];
            real tC[ 3 ];
            for ( uint iAxis = 0; iAxis < 3; ++iAxis )
            {
                tA[ iAxis ] = this->get_vertex( iFacet, 0 )[ iAxis ] - aPoint[ iAxis ];
                tB[ iAxis ] = this->get_vertex( iFacet, 1 )[ iAxis ] - aPoint[ iAxis ];
                tC[ iAxis ] = this->get_vertex( iFacet, 2 )[ iAxis ] - aPoint[ iAxis ];
            }

            real tNormA = std::sqrt( tA[ 0 ] * tA[ 0 ] + tA[ 1 ] * tA[ 1 ] + tA[ 2 ] * tA[ 2 ] );
            real tNormB = std::sqrt( tB[ 0 ] * tB[ 0 ] + tB[ 1 ] * tB[ 1 ] + tB[ 2 ] * tB[ 2 ] );
            real tNormC = std::sqrt( tC[ 0 ] * tC[ 0 ] + tC[ 1 ] * tC[ 1 ] + tC[ 2 ] * tC[ 2 ] );

            real tTriple = tA[ 0 ] * ( tB[ 1 ] * tC[ 2 ] - tB[ 2 ] * tC[ 1 ] )
                         + tA[ 1 ] * ( tB[ 2 ] * tC[ 0 ] - tB[ 0 ] * tC[ 2 ] )
                         + tA[ 2 ] * ( tB[ 0 ] * tC[ 1 ] - tB[ 1 ] * tC[ 0 ] );

            real tDotAB = tA[ 0 ] * tB[ 0 ] + tA[ 1 ] * tB[ 1 ] + tA[ 2 ] * tB[ 2 ];
            real tDotBC = tB[ 0 ] * tC[ 0 ] + tB[ 1 ] * tC[ 1 ] + tB[ 2 ] * tC[ 2 ];
            real tDotCA = tC[ 0 ] * tA[ 0 ] + tC[ 1 ] * tA[ 1 ] + tC[ 2 ] * tA[ 2 ];

            tSum += 2.0 * std::atan2( tTriple, tNormA * tNormB * tNormC + tDotAB * tNormC + tDotBC * tNormA + tDotCA * tNormB );
        }

        return tSum / ( 4.0 * gBVHPi );
    }

    //-------------------------------------------------------------------------------
}    // namespace moris::sdf
