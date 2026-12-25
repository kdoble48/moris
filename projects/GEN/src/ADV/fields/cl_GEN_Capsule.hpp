/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Capsule.hpp
 *
 */

#pragma once

#include "cl_GEN_Axisymmetric_Field.hpp"

namespace moris::gen
{
    /**
     * Capsule (cylinder with hemispherical ends) with an arbitrary axis. The field is the exact signed distance.
     * The height is the full length including both round ends, so it is at least twice the radius.
     */
    class Capsule : public Axisymmetric_Field
    {
      public:
        /**
         * Constructor
         *
         * @param aXCenter x-coordinate of the center
         * @param aYCenter y-coordinate of the center
         * @param aZCenter z-coordinate of the center
         * @param aXAxis x-component of the axis
         * @param aYAxis y-component of the axis
         * @param aZAxis z-component of the axis
         * @param aRadius Radius of the capsule
         * @param aHeight Full height of the capsule, including both round ends
         * @param aName Name of this field
         */
        Capsule(
                const ADV&  aXCenter,
                const ADV&  aYCenter,
                const ADV&  aZCenter,
                const ADV&  aXAxis,
                const ADV&  aYAxis,
                const ADV&  aZAxis,
                const ADV&  aRadius,
                const ADV&  aHeight,
                std::string aName = "" );

        /**
         * Copy constructor with replacement variables for new constants.
         *
         * @param aCopy Field to copy
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         */
        Capsule(
                const Capsule&        aCopy,
                const Vector< uint >& aReplaceVariables,
                const Vector< real >& aNewConstants );

        /**
         * Copies this field, replacing the given variables with new constants.
         *
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         * @return Copied field
         */
        std::shared_ptr< Field > copy(
                const Vector< uint >& aReplaceVariables,
                const Vector< real >& aNewConstants ) override;

      private:
        /**
         * Evaluates the signed distance and its derivatives in the meridian half-plane.
         *
         * @param aRadial Distance from the axis (never negative)
         * @param aHeight Height along the axis, measured from the center
         * @return Signed distance and derivatives
         */
        Profile evaluate_profile(
                real aRadial,
                real aHeight ) override;
    };
}    // namespace moris::gen
