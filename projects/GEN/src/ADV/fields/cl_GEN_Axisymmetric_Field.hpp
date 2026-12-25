/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Axisymmetric_Field.hpp
 *
 */

#pragma once

#include "cl_GEN_Field_Analytic.hpp"

namespace moris::gen
{
    /**
     * Base class for 3D solids of revolution about an arbitrary axis (cylinder, capsule, cone, torus).
     *
     * The first six variables of every child are the center (0-2) and the axis direction (3-5), followed by its dimensions.
     * The axis does not need to have unit length, because it is normalized during evaluation. A child only has to provide its
     * signed distance in the meridian half-plane, given in terms of the distance from the axis and the height along the axis.
     */
    class Axisymmetric_Field : public Field_Analytic< 3 >
    {
      protected:
        /**
         * Signed distance in the meridian half-plane with its derivatives.
         */
        struct Profile
        {
            real mValue      = 0.0;                  // signed distance
            real mDRadial    = 0.0;                  // derivative with respect to the distance from the axis
            real mDHeight    = 0.0;                  // derivative with respect to the height along the axis
            real mDDims[ 3 ] = { 0.0, 0.0, 0.0 };    // derivatives with respect to the dimensions (variables 6 and up)
        };

      private:
        /**
         * A point expressed relative to the axis of this field.
         */
        struct Axis_Point
        {
            real mRadialVector[ 3 ];    // vector from the axis to the point, perpendicular to the axis
            real mAxis[ 3 ];            // unit axis
            real mAxisLength;           // length of the axis before normalization
            real mRadial;               // distance from the axis
            real mHeight;               // height along the axis, measured from the center
        };

      public:
        /**
         * Constructor
         *
         * @param aADVs Center, axis, and dimensions
         * @param aName Name of this field
         */
        Axisymmetric_Field(
                const Vector< ADV >& aADVs,
                std::string          aName );

        /**
         * Copy constructor with replacement variables for new constants.
         *
         * @param aCopy Field to copy
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         */
        Axisymmetric_Field(
                const Axisymmetric_Field& aCopy,
                const Vector< uint >&     aReplaceVariables,
                const Vector< real >&     aNewConstants );

        /**
         * Given a node coordinate, returns the field value.
         *
         * @param aCoordinates Coordinate values
         * @return Field value
         */
        real get_field_value( const Matrix< DDRMat >& aCoordinates ) final;

        /**
         * Given a node coordinate, evaluates the sensitivity of the field with respect to all of the
         * field variables. On the axis, where the radial direction is undefined, the radial contribution is zero.
         *
         * @param aCoordinates Coordinate values
         * @return Vector of sensitivities
         */
        const Matrix< DDRMat >& get_dfield_dadvs( const Matrix< DDRMat >& aCoordinates ) final;

        /**
         * Given nodal coordinates, returns a vector of the field derivatives with respect to the nodal
         * coordinates.
         *
         * @param aCoordinates Vector of coordinate values
         * @param aSensitivities Sensitivities to be filled with d(field value)/d(coordinate_j)
         */
        void get_dfield_dcoordinates(
                const Matrix< DDRMat >& aCoordinates,
                Matrix< DDRMat >&       aSensitivities ) final;

      private:
        /**
         * Evaluates the signed distance and its derivatives in the meridian half-plane.
         *
         * @param aRadial Distance from the axis (never negative)
         * @param aHeight Height along the axis, measured from the center
         * @return Signed distance and derivatives
         */
        virtual Profile evaluate_profile(
                real aRadial,
                real aHeight ) = 0;

        /**
         * Expresses the given coordinates relative to the axis of this field.
         *
         * @param aCoordinates Coordinate values
         * @return Point relative to the axis
         */
        Axis_Point get_axis_point( const Matrix< DDRMat >& aCoordinates );
    };
}    // namespace moris::gen
