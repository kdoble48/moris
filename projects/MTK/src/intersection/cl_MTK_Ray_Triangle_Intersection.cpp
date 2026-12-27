/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MTK_Ray_Triangle_Intersection.cpp
 *
 */

#include "cl_MTK_Ray_Triangle_Intersection.hpp"

#include <cmath>

namespace moris::mtk
{
    /**
     * @brief Moeller-Trumbore: solves origin + u * direction = p0 + v1 * ( p1 - p0 ) + v2 * ( p2 - p0 )
     */
    void Ray_Triangle_Intersection::perform_raytracing()
    {
        mHasIntersection = false;

        real const tE1[ 3 ] = { mTargetSpan( 0, 0 ), mTargetSpan( 1, 0 ), mTargetSpan( 2, 0 ) };
        real const tE2[ 3 ] = { mTargetSpan( 0, 1 ), mTargetSpan( 1, 1 ), mTargetSpan( 2, 1 ) };
        real const tD[ 3 ]  = { mDirection( 0 ), mDirection( 1 ), mDirection( 2 ) };
        real const tT[ 3 ]  = { mOrigin( 0 ) - mTargetOrigin( 0 ), mOrigin( 1 ) - mTargetOrigin( 1 ), mOrigin( 2 ) - mTargetOrigin( 2 ) };

        auto tDot = []( real const * aA, real const * aB ) { return aA[ 0 ] * aB[ 0 ] + aA[ 1 ] * aB[ 1 ] + aA[ 2 ] * aB[ 2 ]; };

        auto tCross = []( real const * aA, real const * aB, real* aC ) {
            aC[ 0 ] = aA[ 1 ] * aB[ 2 ] - aA[ 2 ] * aB[ 1 ];
            aC[ 1 ] = aA[ 2 ] * aB[ 0 ] - aA[ 0 ] * aB[ 2 ];
            aC[ 2 ] = aA[ 0 ] * aB[ 1 ] - aA[ 1 ] * aB[ 0 ];
        };

        real tP[ 3 ];
        real tQ[ 3 ];
        real tN[ 3 ];
        tCross( tD, tE2, tP );
        tCross( tT, tE1, tQ );
        tCross( tE1, tE2, tN );

        // the determinant is the ray direction projected on the triangle normal, scaled by twice the triangle area
        real const tDet  = tDot( tE1, tP );
        real const tArea = std::sqrt( tDot( tN, tN ) );
        real const tLen  = std::sqrt( tDot( tD, tD ) );

        // no hit for triangles without area and for rays parallel to the triangle
        if ( tArea <= 0.0 || std::abs( tDet ) <= 1.0e-12 * tArea * tLen )
        {
            return;
        }

        real const tV1 = tDot( tT, tP ) / tDet;
        real const tV2 = tDot( tD, tQ ) / tDet;

        if ( tV1 < -mTolerance || tV2 < -mTolerance || tV1 + tV2 > 1.0 + mTolerance )
        {
            return;
        }

        mHasIntersection = true;
        mSignedRayLength = tDot( tE2, tQ ) / tDet * tLen;
        mZeta0           = 1.0 - tV1 - tV2;
        mZeta1           = tV1;
        this->set_intersection_factors( { tV1, tV2 } );
    }

    Matrix< DDRMat > Ray_Triangle_Intersection::get_intersection_parametric() const
    {
        return Matrix< DDRMat >( { { mZeta0 }, { mZeta1 } } );
    }

    real Ray_Triangle_Intersection::get_signed_ray_length() const
    {
        return mSignedRayLength;
    }
}    // namespace moris::mtk
