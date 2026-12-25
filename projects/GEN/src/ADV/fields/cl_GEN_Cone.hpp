/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Cone.hpp
 *
 */

#pragma once

#include "cl_GEN_Axisymmetric_Field.hpp"

namespace moris::gen
{
    /**
     * Cone or truncated cone with an arbitrary axis. The field is the exact signed distance.
     * The center is halfway up the axis. The axis points from the base to the top, and a top radius of zero gives a pointed cone.
     */
    class Cone : public Axisymmetric_Field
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
         * @param aRadius Radius at the base
         * @param aHeight Full height of the cone
         * @param aTopRadius Radius at the top
         * @param aName Name of this field
         */
        Cone(
                const ADV&  aXCenter,
                const ADV&  aYCenter,
                const ADV&  aZCenter,
                const ADV&  aXAxis,
                const ADV&  aYAxis,
                const ADV&  aZAxis,
                const ADV&  aRadius,
                const ADV&  aHeight,
                const ADV&  aTopRadius,
                std::string aName = "" );

        /**
         * Copy constructor with replacement variables for new constants.
         *
         * @param aCopy Field to copy
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         */
        Cone(
                const Cone&           aCopy,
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

        /**
         * Gets the number of faces in the meridian half-plane: the side and both ends.
         *
         * @return Number of faces
         */
        uint get_num_profile_faces() const override;

        /**
         * Evaluates the side (0), the base (1), or the top (2) in the meridian half-plane.
         *
         * @param aFace Face index in the meridian half-plane
         * @param aRadial Distance from the axis
         * @param aHeight Height along the axis, measured from the center
         * @return Signed distance from the face and derivatives
         */
        Profile evaluate_profile_face(
                uint aFace,
                real aRadial,
                real aHeight ) override;

        /**
         * Gets whether one of the radii is zero.
         *
         * @return If there is a tip
         */
        bool has_tip() override;
    };
}    // namespace moris::gen
