/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Torus.hpp
 *
 */

#pragma once

#include "cl_GEN_Axisymmetric_Field.hpp"

namespace moris::gen
{
    /**
     * Torus with an arbitrary axis. The field is the exact signed distance if the major radius is not smaller than the minor radius.
     */
    class Torus : public Axisymmetric_Field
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
         * @param aMajorRadius Distance from the center of the torus to the center of the tube
         * @param aMinorRadius Radius of the tube
         * @param aName Name of this field
         */
        Torus(
                const ADV&  aXCenter,
                const ADV&  aYCenter,
                const ADV&  aZCenter,
                const ADV&  aXAxis,
                const ADV&  aYAxis,
                const ADV&  aZAxis,
                const ADV&  aMajorRadius,
                const ADV&  aMinorRadius,
                std::string aName = "" );

        /**
         * Copy constructor with replacement variables for new constants.
         *
         * @param aCopy Field to copy
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         */
        Torus(
                const Torus&          aCopy,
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
