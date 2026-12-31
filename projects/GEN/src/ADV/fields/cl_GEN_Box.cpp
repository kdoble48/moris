/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Box.cpp
 *
 */

#include "cl_GEN_Box.hpp"

#include <algorithm>
#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    /**
     * Evaluates one plus the z component of a unit axis, without cancellation near the negative z direction.
     *
     * @param aAxis Unit axis
     * @return One plus the z component, zero if the axis points along negative z
     */
    static real
    get_one_plus_z( const real* aAxis )
    {
        return aAxis[ 2 ] < 0.0 ? ( aAxis[ 0 ] * aAxis[ 0 ] + aAxis[ 1 ] * aAxis[ 1 ] ) / ( 1.0 - aAxis[ 2 ] ) : 1.0 + aAxis[ 2 ];
    }

    //--------------------------------------------------------------------------------------------------------------

    Box::Box(
            const ADV&  aXCenter,
            const ADV&  aYCenter,
            const ADV&  aZCenter,
            const ADV&  aXAxis,
            const ADV&  aYAxis,
            const ADV&  aZAxis,
            const ADV&  aRotation,
            const ADV&  aXSize,
            const ADV&  aYSize,
            const ADV&  aZSize,
            std::string aName )
            : Field_Analytic< 3 >( { aXCenter, aYCenter, aZCenter, aXAxis, aYAxis, aZAxis, aRotation, aXSize, aYSize, aZSize }, std::move( aName ) )
    {
        MORIS_ERROR( std::hypot( mADVHandler.get_variable( 3 ), mADVHandler.get_variable( 4 ), mADVHandler.get_variable( 5 ) ) > 0.0,
                "A GEN Box must be created with a nonzero axis." );

        MORIS_ERROR( mADVHandler.get_variable( 7 ) > 0.0 and mADVHandler.get_variable( 8 ) > 0.0 and mADVHandler.get_variable( 9 ) > 0.0,
                "A GEN Box must be created with positive edge lengths." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Box::Box(
            const Box&            aCopy,
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
            : Field_Analytic< 3 >( aCopy, aReplaceVariables, aNewConstants )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Field >
    Box::copy(
            const Vector< uint >& aReplaceVariables,
            const Vector< real >& aNewConstants )
    {
        return std::make_shared< Box >( *this, aReplaceVariables, aNewConstants );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Box::get_field_value( const Matrix< DDRMat >& aCoordinates )
    {
        return this->get_local_point( aCoordinates ).mValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >&
    Box::get_dfield_dadvs( const Matrix< DDRMat >& aCoordinates )
    {
        this->fill_sensitivities( this->get_local_point( aCoordinates ) );
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Box::fill_sensitivities( const Local_Point& aPoint )
    {
        const real* tU    = aPoint.mCoordinates;
        const real* tG    = aPoint.mDerivatives;
        const real* tAxis = aPoint.mDirections[ 2 ];

        // Derivative with respect to a turn about the axis
        real tTurn = tG[ 0 ] * tU[ 1 ] - tG[ 1 ] * tU[ 0 ];

        // Changing the axis tilts the box, and also turns it about its axis by (axis_y * d_axis_x - axis_x * d_axis_y) / (1 + axis_z).
        // The turn is undefined if the axis points along negative z, where only the tilt is included.
        real tOnePlusZ = get_one_plus_z( tAxis );
        real tTurnRate = tOnePlusZ > 0.0 ? tTurn / tOnePlusZ : 0.0;
        real tTurnX    = tTurnRate * tAxis[ 1 ];
        real tTurnY    = -tTurnRate * tAxis[ 0 ];

        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            // Center
            mSensitivities( iDimension ) = 0.0;
            for ( uint iDirection = 0; iDirection < 3; iDirection++ )
            {
                mSensitivities( iDimension ) -= tG[ iDirection ] * aPoint.mDirections[ iDirection ][ iDimension ];
            }

            // Axis
            real tTilt = ( tG[ 2 ] * tU[ 0 ] - tG[ 0 ] * tU[ 2 ] ) * aPoint.mDirections[ 0 ][ iDimension ]
                       + ( tG[ 2 ] * tU[ 1 ] - tG[ 1 ] * tU[ 2 ] ) * aPoint.mDirections[ 1 ][ iDimension ];
            mSensitivities( iDimension + 3 ) = tTilt / aPoint.mAxisLength;

            // Edge lengths
            mSensitivities( iDimension + 7 ) = -0.5 * std::abs( tG[ iDimension ] );
        }
        mSensitivities( 3 ) += tTurnX / aPoint.mAxisLength;
        mSensitivities( 4 ) += tTurnY / aPoint.mAxisLength;

        // Rotation about the axis
        mSensitivities( 6 ) = tTurn;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Box::get_dfield_dcoordinates(
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        Local_Point tPoint = this->get_local_point( aCoordinates );

        aSensitivities.set_size( 1, 3 );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            aSensitivities( iDimension ) = 0.0;
            for ( uint iDirection = 0; iDirection < 3; iDirection++ )
            {
                aSensitivities( iDimension ) += tPoint.mDerivatives[ iDirection ] * tPoint.mDirections[ iDirection ][ iDimension ];
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Box::Local_Point
    Box::get_local_point( const Matrix< DDRMat >& aCoordinates )
    {
        Local_Point tPoint;

        // Normalize axis
        tPoint.mAxisLength = std::hypot( mADVHandler.get_variable( 3 ), mADVHandler.get_variable( 4 ), mADVHandler.get_variable( 5 ) );
        MORIS_ERROR( tPoint.mAxisLength > 0.0, "The axis of a GEN Box must not become zero." );
        real* tAxis = tPoint.mDirections[ 2 ];
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            tAxis[ iDimension ] = mADVHandler.get_variable( iDimension + 3 ) / tPoint.mAxisLength;
        }

        // Rotate the global x and y directions by the smallest rotation from the global z axis to the given axis
        real tX[ 3 ]   = { 1.0, 0.0, 0.0 };
        real tY[ 3 ]   = { 0.0, -1.0, 0.0 };
        real tOnePlusZ = get_one_plus_z( tAxis );
        if ( tOnePlusZ > 0.0 )
        {
            tX[ 0 ] = 1.0 - tAxis[ 0 ] * tAxis[ 0 ] / tOnePlusZ;
            tX[ 1 ] = -tAxis[ 0 ] * tAxis[ 1 ] / tOnePlusZ;
            tX[ 2 ] = -tAxis[ 0 ];
            tY[ 0 ] = tX[ 1 ];
            tY[ 1 ] = 1.0 - tAxis[ 1 ] * tAxis[ 1 ] / tOnePlusZ;
            tY[ 2 ] = -tAxis[ 1 ];
        }

        // Rotate about the axis
        real tCosine = std::cos( mADVHandler.get_variable( 6 ) );
        real tSine   = std::sin( mADVHandler.get_variable( 6 ) );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            tPoint.mDirections[ 0 ][ iDimension ] = tCosine * tX[ iDimension ] + tSine * tY[ iDimension ];
            tPoint.mDirections[ 1 ][ iDimension ] = tCosine * tY[ iDimension ] - tSine * tX[ iDimension ];
        }

        // Local coordinates and distances beyond the closest face in each direction
        real tDistances[ 3 ];
        real tOutside[ 3 ];
        for ( uint iDirection = 0; iDirection < 3; iDirection++ )
        {
            tPoint.mCoordinates[ iDirection ] = 0.0;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                tPoint.mCoordinates[ iDirection ] +=
                        tPoint.mDirections[ iDirection ][ iDimension ] * ( aCoordinates( iDimension ) - mADVHandler.get_variable( iDimension ) );
            }
            tDistances[ iDirection ] = std::abs( tPoint.mCoordinates[ iDirection ] ) - 0.5 * mADVHandler.get_variable( iDirection + 7 );
            tOutside[ iDirection ]   = std::max( tDistances[ iDirection ], 0.0 );
        }

        // Evaluate field
        real tOutsideDistance = std::hypot( tOutside[ 0 ], tOutside[ 1 ], tOutside[ 2 ] );
        uint tClosest         = std::max_element( tDistances, tDistances + 3 ) - tDistances;
        tPoint.mValue         = tOutsideDistance > 0.0 ? tOutsideDistance : tDistances[ tClosest ];

        // Evaluate derivatives with respect to the local coordinates
        for ( uint iDirection = 0; iDirection < 3; iDirection++ )
        {
            real tWeight                      = tOutsideDistance > 0.0 ? tOutside[ iDirection ] / tOutsideDistance : real( iDirection == tClosest );
            tPoint.mDerivatives[ iDirection ] = tPoint.mCoordinates[ iDirection ] < 0.0 ? -tWeight : tWeight;
        }

        return tPoint;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Box::get_num_faces() const
    {
        return 6;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< uint >
    Box::get_active_faces(
            const Matrix< DDRMat >& aCoordinates,
            real                    aTolerance )
    {
        // The solid is where all faces are negative, so the greatest one is active
        const Local_Point tPoint = this->get_local_point( aCoordinates );
        real              tMax   = -MORIS_REAL_MAX;
        for ( uint iDirection = 0; iDirection < 3; iDirection++ )
        {
            tMax = std::max( tMax, std::abs( tPoint.mCoordinates[ iDirection ] ) - 0.5 * mADVHandler.get_variable( iDirection + 7 ) );
        }
        Vector< uint > tActiveFaces;
        for ( uint iFace : { 1, 0, 3, 2, 5, 4 } )
        {
            real tCoordinate = tPoint.mCoordinates[ iFace / 2 ];
            if ( ( iFace % 2 == 0 ? -tCoordinate : tCoordinate ) - 0.5 * mADVHandler.get_variable( iFace / 2 + 7 ) >= tMax - aTolerance )
            {
                tActiveFaces.push_back( iFace );
            }
        }
        return tActiveFaces;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Box::get_face_value(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        real tCoordinate = this->get_local_point( aCoordinates ).mCoordinates[ aFace / 2 ];
        return ( aFace % 2 == 0 ? -tCoordinate : tCoordinate ) - 0.5 * mADVHandler.get_variable( aFace / 2 + 7 );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Box::append_face_dfield_dadvs(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        // Only the coordinate normal to this face matters
        Local_Point tPoint = this->get_local_point( aCoordinates );
        for ( uint iDirection = 0; iDirection < 3; iDirection++ )
        {
            tPoint.mDerivatives[ iDirection ] = iDirection == aFace / 2 ? ( aFace % 2 == 0 ? -1.0 : 1.0 ) : 0.0;
        }
        this->fill_sensitivities( tPoint );
        append_weighted_row( mSensitivities, aWeight, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
