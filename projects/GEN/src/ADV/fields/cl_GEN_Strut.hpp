/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Strut.hpp
 *
 */

#pragma once

#include "cl_GEN_Field_Analytic.hpp"

namespace moris::gen
{
    /**
     * Round bar between two points, with hemispherical ends. The field is the exact signed distance.
     *
     * This is the same solid as a Capsule, but its variables are the two end points of the center line. An optimization can therefore
     * bound each end by itself, for example to keep it inside the part that it joins.
     */
    class Strut : public Field_Analytic< 3 >
    {
      public:
        /**
         * Constructor
         *
         * @param aVariables Start point (0-2), end point (3-5) and radius (6)
         * @param aName Name of this field
         */
        explicit Strut(
                const Vector< ADV >& aVariables,
                std::string          aName = "" );

        // Constructor to allow this field to be created with ADVs
        ANALYTIC_FIELD_ADV_CONSTRUCTOR( Strut, 3, 7, { MORIS_ERROR( mADVHandler.get_variable( 6 ) > 0.0, "A GEN Strut must be created with a positive radius." ); } )

        /**
         * Given a node coordinate, returns the field value.
         *
         * @param aCoordinates Coordinate values
         * @return Signed distance, negative inside
         */
        real get_field_value( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Given a node coordinate, evaluates the sensitivity of the field with respect to all of the field variables: the start point
         * (0-2), the end point (3-5) and the radius (6). On the center line, where the direction to the surface is undefined, the
         * sensitivity with respect to the points is zero.
         *
         * @param aCoordinates Coordinate values
         * @return Vector of sensitivities
         */
        const Matrix< DDRMat >& get_dfield_dadvs( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Given nodal coordinates, returns a vector of the field derivatives with respect to the nodal
         * coordinates.
         *
         * @param aCoordinates Vector of coordinate values
         * @param aSensitivities Sensitivities to be filled with d(field value)/d(coordinate_j)
         */
        void get_dfield_dcoordinates(
                const Matrix< DDRMat >& aCoordinates,
                Matrix< DDRMat >&       aSensitivities ) override;

      private:
        /**
         * The point of the center line that is closest to a given point.
         */
        struct Closest_Point
        {
            real mPosition;         // position on the center line, 0 at the start and 1 at the end
            real mDistance;         // distance from the center line
            real mDirection[ 3 ];   // unit vector from the center line to the given point, zero on the center line
        };

        /**
         * Finds the closest point of the center line.
         *
         * @param aCoordinates Coordinate values
         * @return Closest point
         */
        Closest_Point get_closest_point( const Matrix< DDRMat >& aCoordinates );
    };
}    // namespace moris::gen
