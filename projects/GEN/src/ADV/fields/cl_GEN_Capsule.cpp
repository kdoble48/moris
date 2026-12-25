/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Capsule.cpp
 *
 */

#include "cl_GEN_Capsule.hpp"

#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Capsule::Capsule(
            const ADV&  aXCenter,
            const ADV&  aYCenter,
            const ADV&  aZCenter,
            const ADV&  aXAxis,
            const ADV&  aYAxis,
            const ADV&  aZAxis,
            const ADV&  aRadius,
            const ADV&  aHeight,
            std::string aName )
            : Axisymmetric_Field( { aXCenter, aYCenter, aZCenter, aXAxis, aYAxis, aZAxis, aRadius, aHeight }, std::move( aName ) )
    {
        MORIS_ERROR( mADVHandler.get_variable( 6 ) > 0.0 and mADVHandler.get_variable( 7 ) >= 2.0 * mADVHandler.get_variable( 6 ),
                "A GEN Capsule must be created with a positive radius and a height of at least twice the radius." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Capsule::Capsule(
            const Capsule&        aCopy,
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
            : Axisymmetric_Field( aCopy, aReplaceVariables, aNewConstants )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Field >
    Capsule::copy(
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
    {
        return std::make_shared< Capsule >( *this, aReplaceVariables, aNewConstants );
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Capsule::evaluate_profile(
            real aRadial,
            real aHeight )
    {
        // Get variables
        real tRadius = mADVHandler.get_variable( 6 );
        real tHeight = mADVHandler.get_variable( 7 );

        // Half the distance between the centers of the end spheres. If the height drops below twice the radius, a sphere remains.
        real tHalfLength = 0.5 * tHeight - tRadius;
        bool tIsSphere   = tHalfLength < 0.0;

        // Distance beyond the nearest end of the center line
        real tEnd = std::abs( aHeight ) - ( tIsSphere ? 0.0 : tHalfLength );

        Profile tProfile;
        if ( tEnd > 0.0 )
        {
            // The end sphere is closest
            real tDistance    = std::hypot( aRadial, tEnd );
            real tEndWeight   = tEnd / tDistance;
            tProfile.mValue   = tDistance - tRadius;
            tProfile.mDRadial = aRadial / tDistance;
            tProfile.mDHeight = aHeight < 0.0 ? -tEndWeight : tEndWeight;

            // The radius and height also move the center of the end sphere
            tProfile.mDDims[ 0 ] = tIsSphere ? -1.0 : tEndWeight - 1.0;
            tProfile.mDDims[ 1 ] = tIsSphere ? 0.0 : -0.5 * tEndWeight;
        }
        else
        {
            // The side is closest
            tProfile.mValue      = aRadial - tRadius;
            tProfile.mDRadial    = 1.0;
            tProfile.mDDims[ 0 ] = -1.0;
        }

        return tProfile;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
