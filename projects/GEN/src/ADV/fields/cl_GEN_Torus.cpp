/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Torus.cpp
 *
 */

#include "cl_GEN_Torus.hpp"

#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Torus::Torus(
            const ADV&  aXCenter,
            const ADV&  aYCenter,
            const ADV&  aZCenter,
            const ADV&  aXAxis,
            const ADV&  aYAxis,
            const ADV&  aZAxis,
            const ADV&  aMajorRadius,
            const ADV&  aMinorRadius,
            std::string aName )
            : Axisymmetric_Field( { aXCenter, aYCenter, aZCenter, aXAxis, aYAxis, aZAxis, aMajorRadius, aMinorRadius }, std::move( aName ) )
    {
        MORIS_ERROR( mADVHandler.get_variable( 6 ) > 0.0 and mADVHandler.get_variable( 7 ) > 0.0,
                "A GEN Torus must be created with positive radii." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Torus::Torus(
            const Torus&          aCopy,
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
            : Axisymmetric_Field( aCopy, aReplaceVariables, aNewConstants )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Field >
    Torus::copy(
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
    {
        return std::make_shared< Torus >( *this, aReplaceVariables, aNewConstants );
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Torus::evaluate_profile(
            real aRadial,
            real aHeight )
    {
        // Get variables
        real tMajorRadius = mADVHandler.get_variable( 6 );
        real tMinorRadius = mADVHandler.get_variable( 7 );

        // Distance to the center line of the tube
        real tRadial   = aRadial - tMajorRadius;
        real tDistance = std::hypot( tRadial, aHeight );

        Profile tProfile;
        tProfile.mValue = tDistance - tMinorRadius;

        // The direction to the center line is undefined on the center line, where these stay zero
        if ( tDistance > 0.0 )
        {
            tProfile.mDRadial    = tRadial / tDistance;
            tProfile.mDHeight    = aHeight / tDistance;
            tProfile.mDDims[ 0 ] = -tProfile.mDRadial;
        }
        tProfile.mDDims[ 1 ] = -1.0;

        return tProfile;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
