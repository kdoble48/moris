/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Cylinder.cpp
 *
 */

#include "cl_GEN_Cylinder.hpp"

#include <algorithm>
#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Cylinder::Cylinder(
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
        MORIS_ERROR( mADVHandler.get_variable( 6 ) > 0.0 and mADVHandler.get_variable( 7 ) > 0.0,
                "A GEN Cylinder must be created with a positive radius and height." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Cylinder::Cylinder(
            const Cylinder&       aCopy,
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
            : Axisymmetric_Field( aCopy, aReplaceVariables, aNewConstants )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Field >
    Cylinder::copy(
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
    {
        return std::make_shared< Cylinder >( *this, aReplaceVariables, aNewConstants );
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Cylinder::evaluate_profile(
            real aRadial,
            real aHeight )
    {
        // Get variables
        real tRadius = mADVHandler.get_variable( 6 );
        real tHeight = mADVHandler.get_variable( 7 );

        // Distances beyond the side and beyond the nearest end
        real tSide = aRadial - tRadius;
        real tEnd  = std::abs( aHeight ) - 0.5 * tHeight;

        // Weights of the side and the end in the distance
        Profile tProfile;
        real    tSideWeight;
        real    tEndWeight;
        if ( tSide > 0.0 and tEnd > 0.0 )
        {
            // The rim is closest
            tProfile.mValue = std::hypot( tSide, tEnd );
            tSideWeight     = tSide / tProfile.mValue;
            tEndWeight      = tEnd / tProfile.mValue;
        }
        else
        {
            // The side or the end is closest, with the side used where both are equally close
            tProfile.mValue = std::max( tSide, tEnd );
            tSideWeight     = tSide >= tEnd ? 1.0 : 0.0;
            tEndWeight      = 1.0 - tSideWeight;
        }

        // Derivatives
        tProfile.mDRadial    = tSideWeight;
        tProfile.mDHeight    = aHeight < 0.0 ? -tEndWeight : tEndWeight;
        tProfile.mDDims[ 0 ] = -tSideWeight;
        tProfile.mDDims[ 1 ] = -0.5 * tEndWeight;

        return tProfile;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Cylinder::get_num_profile_faces() const
    {
        return 3;
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Cylinder::evaluate_profile_face(
            uint aFace,
            real aRadial,
            real aHeight )
    {
        Profile tProfile;
        if ( aFace == 0 )
        {
            tProfile.mValue      = aRadial - mADVHandler.get_variable( 6 );
            tProfile.mDRadial    = 1.0;
            tProfile.mDDims[ 0 ] = -1.0;
        }
        else
        {
            real tSign           = aFace == 1 ? -1.0 : 1.0;
            tProfile.mValue      = tSign * aHeight - 0.5 * mADVHandler.get_variable( 7 );
            tProfile.mDHeight    = tSign;
            tProfile.mDDims[ 1 ] = -0.5;
        }
        return tProfile;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
