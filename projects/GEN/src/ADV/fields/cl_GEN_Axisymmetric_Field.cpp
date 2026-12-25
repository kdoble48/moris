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
        Axis_Point tPoint   = this->get_axis_point( aCoordinates );
        Profile    tProfile = this->evaluate_profile( tPoint.mRadial, tPoint.mHeight );

        // Derivative with respect to the radial vector, per unit of radial vector. The direction is undefined on the axis.
        real tRadialFactor = tPoint.mRadial > 0.0 ? tProfile.mDRadial / tPoint.mRadial : 0.0;

        // Tilting the axis changes the height by the radial vector, and the radial distance by the height
        real tAxisFactor = ( tProfile.mDHeight - tRadialFactor * tPoint.mHeight ) / tPoint.mAxisLength;

        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            mSensitivities( iDimension )     = -tRadialFactor * tPoint.mRadialVector[ iDimension ] - tProfile.mDHeight * tPoint.mAxis[ iDimension ];
            mSensitivities( iDimension + 3 ) = tAxisFactor * tPoint.mRadialVector[ iDimension ];
        }

        // Dimensions of the solid
        for ( uint iVariable = 6; iVariable < mSensitivities.numel(); iVariable++ )
        {
            mSensitivities( iVariable ) = tProfile.mDDims[ iVariable - 6 ];
        }

        return mSensitivities;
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
}    // namespace moris::gen
