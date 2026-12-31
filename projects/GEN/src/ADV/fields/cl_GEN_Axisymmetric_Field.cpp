/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Axisymmetric_Field.cpp
 *
 */

#include "cl_GEN_Axisymmetric_Field.hpp"

#include <algorithm>
#include <cmath>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Axisymmetric_Field(
            const Vector< ADV >& aADVs,
            std::string          aName )
            : Field_Analytic< 3 >( aADVs, std::move( aName ) )
    {
        MORIS_ERROR( std::hypot( mADVHandler.get_variable( 3 ), mADVHandler.get_variable( 4 ), mADVHandler.get_variable( 5 ) ) > 0.0,
                "A GEN axisymmetric field must be created with a nonzero axis." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Axisymmetric_Field(
            const Axisymmetric_Field& aCopy,
            const Vector< uint >&     aReplaceVariables,
            const Vector< real >&     aNewConstants )
            : Field_Analytic< 3 >( aCopy, aReplaceVariables, aNewConstants )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Axisymmetric_Field::get_field_value( const Matrix< DDRMat >& aCoordinates )
    {
        Axis_Point tPoint = this->get_axis_point( aCoordinates );
        return this->evaluate_profile( tPoint.mRadial, tPoint.mHeight ).mValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >&
    Axisymmetric_Field::get_dfield_dadvs( const Matrix< DDRMat >& aCoordinates )
    {
        Axis_Point tPoint = this->get_axis_point( aCoordinates );
        this->fill_sensitivities( tPoint, this->evaluate_profile( tPoint.mRadial, tPoint.mHeight ) );
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Axisymmetric_Field::fill_sensitivities(
            const Axis_Point& aPoint,
            const Profile&    aProfile )
    {
        // Derivative with respect to the radial vector, per unit of radial vector. The direction is undefined on the axis.
        real tRadialFactor = aPoint.mRadial > 0.0 ? aProfile.mDRadial / aPoint.mRadial : 0.0;

        // Tilting the axis changes the height by the radial vector, and the radial distance by the height
        real tAxisFactor = ( aProfile.mDHeight - tRadialFactor * aPoint.mHeight ) / aPoint.mAxisLength;

        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            mSensitivities( iDimension )     = -tRadialFactor * aPoint.mRadialVector[ iDimension ] - aProfile.mDHeight * aPoint.mAxis[ iDimension ];
            mSensitivities( iDimension + 3 ) = tAxisFactor * aPoint.mRadialVector[ iDimension ];
        }

        // Dimensions of the solid
        for ( uint iVariable = 6; iVariable < mSensitivities.numel(); iVariable++ )
        {
            mSensitivities( iVariable ) = aProfile.mDDims[ iVariable - 6 ];
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Axisymmetric_Field::get_dfield_dcoordinates(
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        Axis_Point tPoint        = this->get_axis_point( aCoordinates );
        Profile    tProfile      = this->evaluate_profile( tPoint.mRadial, tPoint.mHeight );
        real       tRadialFactor = tPoint.mRadial > 0.0 ? tProfile.mDRadial / tPoint.mRadial : 0.0;

        // Radial and axial contributions
        aSensitivities.set_size( 1, 3 );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            aSensitivities( iDimension ) = tRadialFactor * tPoint.mRadialVector[ iDimension ] + tProfile.mDHeight * tPoint.mAxis[ iDimension ];
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Axis_Point
    Axisymmetric_Field::get_axis_point( const Matrix< DDRMat >& aCoordinates )
    {
        Axis_Point tPoint;

        // Normalize axis
        tPoint.mAxisLength = std::hypot( mADVHandler.get_variable( 3 ), mADVHandler.get_variable( 4 ), mADVHandler.get_variable( 5 ) );
        MORIS_ERROR( tPoint.mAxisLength > 0.0, "The axis of a GEN axisymmetric field must not become zero." );

        // Height along the axis
        tPoint.mHeight = 0.0;
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            tPoint.mAxis[ iDimension ]         = mADVHandler.get_variable( iDimension + 3 ) / tPoint.mAxisLength;
            tPoint.mRadialVector[ iDimension ] = aCoordinates( iDimension ) - mADVHandler.get_variable( iDimension );
            tPoint.mHeight += tPoint.mAxis[ iDimension ] * tPoint.mRadialVector[ iDimension ];
        }

        // Remove the component along the axis
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            tPoint.mRadialVector[ iDimension ] -= tPoint.mHeight * tPoint.mAxis[ iDimension ];
        }
        tPoint.mRadial = std::hypot( tPoint.mRadialVector[ 0 ], tPoint.mRadialVector[ 1 ], tPoint.mRadialVector[ 2 ] );

        return tPoint;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Axisymmetric_Field::get_num_profile_faces() const
    {
        return 1;
    }

    //--------------------------------------------------------------------------------------------------------------

    Axisymmetric_Field::Profile
    Axisymmetric_Field::evaluate_profile_face(
            uint aFace,
            real aRadial,
            real aHeight )
    {
        return this->evaluate_profile( aRadial, aHeight );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Axisymmetric_Field::has_tip()
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Axisymmetric_Field::get_num_faces() const
    {
        // The first face can be split into four quarters
        return this->get_num_profile_faces() == 1 ? 1 : this->get_num_profile_faces() + 3;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Axisymmetric_Field::get_profile_face( uint aFace )
    {
        return aFace < 4 ? 0 : aFace - 3;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< uint >
    Axisymmetric_Field::get_active_faces(
            const Matrix< DDRMat >& aCoordinates,
            real                    aTolerance )
    {
        // The solid is where all faces are negative, so the greatest one is active
        const Axis_Point tPoint = this->get_axis_point( aCoordinates );
        Vector< real >   tValues;
        for ( uint iFace = 0; iFace < this->get_num_profile_faces(); iFace++ )
        {
            tValues.push_back( this->evaluate_profile_face( iFace, tPoint.mRadial, tPoint.mHeight ).mValue );
        }
        const real tMin = *std::max_element( tValues.begin(), tValues.end() ) - aTolerance;

        // Quarters of the first face, on both sides of an axial plane if the point is on it
        Vector< uint > tActiveFaces;
        if ( tValues( 0 ) >= tMin and not this->has_tip() )
        {
            tActiveFaces.push_back( 0 );
        }
        else if ( tValues( 0 ) >= tMin )
        {
            real tNormal[ 3 ];
            real tFirstPlane  = this->evaluate_axial_plane( 0, tPoint, tNormal );
            real tSecondPlane = this->evaluate_axial_plane( 1, tPoint, tNormal );
            for ( uint iQuarter = 0; iQuarter < 4; iQuarter++ )
            {
                if ( ( iQuarter % 2 == 1 ? tFirstPlane > -aTolerance : tFirstPlane <= aTolerance )
                        and ( iQuarter > 1 ? tSecondPlane > -aTolerance : tSecondPlane <= aTolerance ) )
                {
                    tActiveFaces.push_back( iQuarter );
                }
            }
        }
        for ( uint iFace = 1; iFace < tValues.size(); iFace++ )
        {
            if ( tValues( iFace ) >= tMin )
            {
                tActiveFaces.push_back( iFace + 3 );
            }
        }
        return tActiveFaces;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Axisymmetric_Field::get_face_value(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        Axis_Point tPoint = this->get_axis_point( aCoordinates );
        return this->evaluate_profile_face( get_profile_face( aFace ), tPoint.mRadial, tPoint.mHeight ).mValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Axisymmetric_Field::append_face_dfield_dadvs(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        Axis_Point tPoint = this->get_axis_point( aCoordinates );
        this->fill_sensitivities( tPoint, this->evaluate_profile_face( get_profile_face( aFace ), tPoint.mRadial, tPoint.mHeight ) );
        append_weighted_row( mSensitivities, aWeight, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Axisymmetric_Field::has_crease(
            uint aFirstFace,
            uint aSecondFace ) const
    {
        // Opposite quarters only meet in the axis, which the creases between adjacent quarters already contain
        return aFirstFace != aSecondFace and ( aFirstFace > 3 or aSecondFace > 3 or aFirstFace + aSecondFace != 3 );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Axisymmetric_Field::get_crease_value(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        if ( aFirstFace > 3 or aSecondFace > 3 )
        {
            return Field::get_crease_value( aFirstFace, aSecondFace, aCoordinates );
        }

        // Quarters are numbered by the sides of both planes
        real tNormal[ 3 ];
        return this->evaluate_axial_plane( ( aFirstFace ^ aSecondFace ) == 1 ? 0 : 1, this->get_axis_point( aCoordinates ), tNormal );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Axisymmetric_Field::append_crease_dfield_dadvs(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        if ( aFirstFace > 3 or aSecondFace > 3 )
        {
            Field::append_crease_dfield_dadvs( aFirstFace, aSecondFace, aCoordinates, aWeight, aSensitivities );
            return;
        }

        // Get derivatives of the plane
        real tNormal[ 3 ];
        real tAxisSensitivity[ 3 ];
        this->evaluate_axial_plane( ( aFirstFace ^ aSecondFace ) == 1 ? 0 : 1, this->get_axis_point( aCoordinates ), tNormal, tAxisSensitivity );
        mSensitivities.fill( 0.0 );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            mSensitivities( iDimension )     = -tNormal[ iDimension ];
            mSensitivities( iDimension + 3 ) = tAxisSensitivity[ iDimension ];
        }

        // Append the same number of entries as there are IDs, which are the ones of both faces
        append_weighted_row( mSensitivities, aWeight, aSensitivities );
        append_weighted_row( mSensitivities, 0.0, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Axisymmetric_Field::evaluate_axial_plane(
            uint              aPlane,
            const Axis_Point& aPoint,
            real*             aNormal,
            real*             aAxisSensitivity )
    {
        // The normals come from the two global directions that are farthest from the axis
        uint tClosest = std::max_element( aPoint.mAxis, aPoint.mAxis + 3, []( real aFirst, real aSecond ) { return std::abs( aFirst ) < std::abs( aSecond ); } ) - aPoint.mAxis;
        uint tDirection = ( tClosest + 1 + aPlane ) % 3;

        // Remove the component along the axis
        real tAlongAxis = aPoint.mAxis[ tDirection ];
        real tLength    = std::sqrt( 1.0 - tAlongAxis * tAlongAxis );
        real tValue     = 0.0;
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            aNormal[ iDimension ] = ( real( iDimension == tDirection ) - tAlongAxis * aPoint.mAxis[ iDimension ] ) / tLength;
            tValue += aNormal[ iDimension ] * aPoint.mRadialVector[ iDimension ];
        }

        // Tilting the axis tilts the plane with it
        if ( aAxisSensitivity )
        {
            // Part of the vector from the center to the point that lies in the plane. Its component along the axis is the height.
            real tInPlane[ 3 ];
            real tAlong = 0.0;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                tInPlane[ iDimension ]         = aPoint.mRadialVector[ iDimension ] + aPoint.mHeight * aPoint.mAxis[ iDimension ] - tValue * aNormal[ iDimension ];
                aAxisSensitivity[ iDimension ] = -( aPoint.mHeight * real( iDimension == tDirection ) + tAlongAxis * tInPlane[ iDimension ] ) / tLength;
                tAlong += aAxisSensitivity[ iDimension ] * aPoint.mAxis[ iDimension ];
            }

            // The axis is normalized
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                aAxisSensitivity[ iDimension ] = ( aAxisSensitivity[ iDimension ] - tAlong * aPoint.mAxis[ iDimension ] ) / aPoint.mAxisLength;
            }
        }

        return tValue;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
