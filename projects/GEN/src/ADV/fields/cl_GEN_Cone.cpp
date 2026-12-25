/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Cone.cpp
 *
 */

#include "cl_GEN_Cone.hpp"

#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Cone::Cone(
            const ADV&  aXCenter,
            const ADV&  aYCenter,
            const ADV&  aZCenter,
            const ADV&  aXAxis,
            const ADV&  aYAxis,
            const ADV&  aZAxis,
            const ADV&  aRadius,
            const ADV&  aHeight,
            const ADV&  aTopRadius,
            std::string aName )
            : Axisymmetric_Field( { aXCenter, aYCenter, aZCenter, aXAxis, aYAxis, aZAxis, aRadius, aHeight, aTopRadius }, std::move( aName ) )
    {
        MORIS_ERROR( mADVHandler.get_variable( 6 ) >= 0.0 and mADVHandler.get_variable( 8 ) >= 0.0 and mADVHandler.get_variable( 6 ) + mADVHandler.get_variable( 8 ) > 0.0 and mADVHandler.get_variable( 7 ) > 0.0,
                "A GEN Cone must be created with a positive height and nonnegative radii that are not both zero." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Cone::Cone(
            const Cone&           aCopy,
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
            : Axisymmetric_Field( aCopy, aReplaceVariables, aNewConstants )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Field >
    Cone::copy(
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
    {
        return std::make_shared< Cone >( *this, aReplaceVariables, aNewConstants );
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Cone::evaluate_profile(
            real aRadial,
            real aHeight )
    {
        // Get variables
        real tRadius     = mADVHandler.get_variable( 6 );
        real tHalfHeight = 0.5 * mADVHandler.get_variable( 7 );
        real tTopRadius  = mADVHandler.get_variable( 8 );

        // Distances beyond the planes of the base and the top
        real tBase = -aHeight - tHalfHeight;
        real tTop  = aHeight - tHalfHeight;

        // Outward normal of the side
        real tSideLength   = std::hypot( tRadius - tTopRadius, 2.0 * tHalfHeight );
        real tNormalRadial = 2.0 * tHalfHeight / tSideLength;
        real tNormalHeight = ( tRadius - tTopRadius ) / tSideLength;

        // Distance beyond the side, and position of the closest point along it (0 at the base, 1 at the top)
        real tSide     = tNormalRadial * ( aRadial - tRadius ) + tNormalHeight * ( aHeight + tHalfHeight );
        real tPosition = ( -tNormalHeight * ( aRadial - tRadius ) + tNormalRadial * ( aHeight + tHalfHeight ) ) / tSideLength;

        // Determine whether the closest point is on the side, the base, or the top. Otherwise it is on a rim.
        bool tOnSide = false;
        bool tOnBase = false;
        bool tOnTop  = false;
        if ( tSide <= 0.0 and tBase <= 0.0 and tTop <= 0.0 )
        {
            // Inside, with the side used where it is as close as an end
            tOnSide = tSide >= tBase and tSide >= tTop;
            tOnBase = not tOnSide and tBase >= tTop;
            tOnTop  = not tOnSide and not tOnBase;
        }
        else
        {
            tOnBase = tBase > 0.0 and aRadial <= tRadius;
            tOnTop  = tTop > 0.0 and aRadial <= tTopRadius;
            tOnSide = not tOnBase and not tOnTop and tPosition >= 0.0 and tPosition <= 1.0;
        }

        Profile tProfile;
        if ( tOnSide )
        {
            tProfile.mValue   = tSide;
            tProfile.mDRadial = tNormalRadial;
            tProfile.mDHeight = tNormalHeight;

            // Both ends of the side move the closest point, in proportion to its position
            tProfile.mDDims[ 0 ] = -( 1.0 - tPosition ) * tNormalRadial;
            tProfile.mDDims[ 1 ] = ( 0.5 - tPosition ) * tNormalHeight;
            tProfile.mDDims[ 2 ] = -tPosition * tNormalRadial;
        }
        else if ( tOnBase or tOnTop )
        {
            tProfile.mValue      = tOnBase ? tBase : tTop;
            tProfile.mDHeight    = tOnBase ? -1.0 : 1.0;
            tProfile.mDDims[ 1 ] = -0.5;
        }
        else
        {
            // The rim of the base or the top is closest
            bool tIsBase      = tPosition < 0.0;
            real tRadial      = aRadial - ( tIsBase ? tRadius : tTopRadius );
            real tHeight      = aHeight - ( tIsBase ? -tHalfHeight : tHalfHeight );
            tProfile.mValue   = std::hypot( tRadial, tHeight );
            tProfile.mDRadial = tRadial / tProfile.mValue;
            tProfile.mDHeight = tHeight / tProfile.mValue;

            // Moving the rim is the opposite of moving the point
            tProfile.mDDims[ tIsBase ? 0 : 2 ] = -tProfile.mDRadial;
            tProfile.mDDims[ 1 ]               = tIsBase ? 0.5 * tProfile.mDHeight : -0.5 * tProfile.mDHeight;
        }

        return tProfile;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Cone::get_num_profile_faces() const
    {
        return 3;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Cone::has_tip()
    {
        return mADVHandler.get_variable( 6 ) == 0.0 or mADVHandler.get_variable( 8 ) == 0.0;
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Cone::evaluate_profile_face(
            uint aFace,
            real aRadial,
            real aHeight )
    {
        real tHalfHeight = 0.5 * mADVHandler.get_variable( 7 );

        Profile tProfile;
        if ( aFace == 0 )
        {
            // Outward normal of the side
            real tRadius       = mADVHandler.get_variable( 6 );
            real tTopRadius    = mADVHandler.get_variable( 8 );
            real tSideLength   = std::hypot( tRadius - tTopRadius, 2.0 * tHalfHeight );
            real tNormalRadial = 2.0 * tHalfHeight / tSideLength;
            real tNormalHeight = ( tRadius - tTopRadius ) / tSideLength;

            // Distance beyond the side, and position of the closest point along it (0 at the base, 1 at the top)
            real tPosition    = ( -tNormalHeight * ( aRadial - tRadius ) + tNormalRadial * ( aHeight + tHalfHeight ) ) / tSideLength;
            tProfile.mValue   = tNormalRadial * ( aRadial - tRadius ) + tNormalHeight * ( aHeight + tHalfHeight );
            tProfile.mDRadial = tNormalRadial;
            tProfile.mDHeight = tNormalHeight;

            // Both ends of the side move the closest point, in proportion to its position
            tProfile.mDDims[ 0 ] = -( 1.0 - tPosition ) * tNormalRadial;
            tProfile.mDDims[ 1 ] = ( 0.5 - tPosition ) * tNormalHeight;
            tProfile.mDDims[ 2 ] = -tPosition * tNormalRadial;
        }
        else
        {
            real tSign           = aFace == 1 ? -1.0 : 1.0;
            tProfile.mValue      = tSign * aHeight - tHalfHeight;
            tProfile.mDHeight    = tSign;
            tProfile.mDDims[ 1 ] = -0.5;
        }
        return tProfile;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
