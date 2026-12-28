/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Strut.cpp
 *
 */

#include "cl_GEN_Strut.hpp"

#include <algorithm>
#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Strut::Strut(
            const Vector< ADV >& aVariables,
            std::string          aName )
            : Field_Analytic< 3 >( aVariables, std::move( aName ) )
    {
        MORIS_ERROR( aVariables.size() == 7, "A GEN Strut must be created with exactly 7 variables: two end points and a radius." );
        MORIS_ERROR( mADVHandler.get_variable( 6 ) > 0.0, "A GEN Strut must be created with a positive radius." );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Strut::get_field_value( const Matrix< DDRMat >& aCoordinates )
    {
        return this->get_closest_point( aCoordinates ).mDistance - mADVHandler.get_variable( 6 );
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >&
    Strut::get_dfield_dadvs( const Matrix< DDRMat >& aCoordinates )
    {
        Closest_Point tClosest = this->get_closest_point( aCoordinates );

        // The closest point is a minimum, so its position along the center line has no first-order effect on the distance
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            mSensitivities( iDimension )     = ( tClosest.mPosition - 1.0 ) * tClosest.mDirection[ iDimension ];
            mSensitivities( 3 + iDimension ) = -tClosest.mPosition * tClosest.mDirection[ iDimension ];
        }
        mSensitivities( 6 ) = -1.0;

        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Strut::get_dfield_dcoordinates(
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        Closest_Point tClosest = this->get_closest_point( aCoordinates );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            aSensitivities( iDimension ) = tClosest.mDirection[ iDimension ];
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Strut::Closest_Point
    Strut::get_closest_point( const Matrix< DDRMat >& aCoordinates )
    {
        // Position of the closest point on the infinite line, cut off at the ends
        real tAlong         = 0.0;
        real tLengthSquared = 0.0;
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            real tStart = mADVHandler.get_variable( iDimension );
            real tLine  = mADVHandler.get_variable( 3 + iDimension ) - tStart;
            tAlong += ( aCoordinates( iDimension ) - tStart ) * tLine;
            tLengthSquared += tLine * tLine;
        }

        // A strut without length is a sphere
        Closest_Point tClosest;
        tClosest.mPosition = tLengthSquared > 0.0 ? std::clamp( tAlong / tLengthSquared, 0.0, 1.0 ) : 0.0;

        // Vector from the closest point to the given point
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            real tStart = mADVHandler.get_variable( iDimension );
            real tLine  = mADVHandler.get_variable( 3 + iDimension ) - tStart;

            tClosest.mDirection[ iDimension ] = aCoordinates( iDimension ) - tStart - tClosest.mPosition * tLine;
        }
        tClosest.mDistance = std::hypot( tClosest.mDirection[ 0 ], tClosest.mDirection[ 1 ], tClosest.mDirection[ 2 ] );
        for ( real& iComponent : tClosest.mDirection )
        {
            iComponent = tClosest.mDistance > 0.0 ? iComponent / tClosest.mDistance : 0.0;
        }

        return tClosest;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
