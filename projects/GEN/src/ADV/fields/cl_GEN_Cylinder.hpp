/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Cylinder.hpp
 *
 */

#pragma once

#include "cl_GEN_Axisymmetric_Field.hpp"

namespace moris::gen
{
    /**
     * Finite cylinder with flat ends and an arbitrary axis. The field is the exact signed distance.
     */
    class Cylinder : public Axisymmetric_Field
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
         * @param aRadius Radius of the cylinder
         * @param aHeight Full height of the cylinder
         * @param aName Name of this field
         */
        Cylinder(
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
        Cylinder(
                const Cylinder&       aCopy,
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
    };
}    // namespace moris::gen
