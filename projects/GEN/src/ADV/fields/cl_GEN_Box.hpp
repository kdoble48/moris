/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Box.hpp
 *
 */

#pragma once

#include "cl_GEN_Field_Analytic.hpp"

namespace moris::gen
{
    /**
     * Box with arbitrary orientation. The field is the exact signed distance.
     *
     * The local z direction is the given axis, which does not need to have unit length. The local x and y directions come from the
     * smallest rotation that takes the global z axis to the given axis, followed by the given rotation about the axis. This
     * covers every orientation. The smallest rotation is not unique when the axis points exactly along negative z, where the
     * rotation about the global x axis is used. An axis that is optimized should stay away from that direction, because the box
     * turns quickly around it.
     */
    class Box : public Field_Analytic< 3 >
    {
      private:
        /**
         * A point expressed in the local directions of the box.
         */
        struct Local_Point
        {
            real mDirections[ 3 ][ 3 ];    // unit vectors of the local x, y, and z directions
            real mAxisLength;              // length of the axis before normalization
            real mCoordinates[ 3 ];        // local coordinates, measured from the center
            real mDerivatives[ 3 ];        // derivatives of the field with respect to the local coordinates
            real mValue;                   // field value
        };

      public:
        /**
         * Constructor
         *
         * @param aXCenter x-coordinate of the center
         * @param aYCenter y-coordinate of the center
         * @param aZCenter z-coordinate of the center
         * @param aXAxis x-component of the axis, which is the direction of the local z edges
         * @param aYAxis y-component of the axis
         * @param aZAxis z-component of the axis
         * @param aRotation Rotation of the box about its axis, in radians
         * @param aXSize Full edge length in the local x direction
         * @param aYSize Full edge length in the local y direction
         * @param aZSize Full edge length along the axis
         * @param aName Name of this field
         */
        Box(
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
                std::string aName = "" );

        /**
         * Copy constructor with replacement variables for new constants.
         *
         * @param aCopy Field to copy
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         */
        Box(
                const Box&            aCopy,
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

        /**
         * Given a node coordinate, returns the field value.
         *
         * @param aCoordinates Coordinate values
         * @return Field value
         */
        real get_field_value( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Given a node coordinate, evaluates the sensitivity of the field with respect to all of the
         * field variables. Where several faces are equally close from the inside, the first one is used.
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

        /**
         * Gets the number of smooth faces. There are two for each local direction, first the negative and then the positive one.
         *
         * @return Number of faces
         */
        uint get_num_faces() const override;

        /**
         * Gets the faces that this field follows at a point, within a tolerance.
         *
         * @param aCoordinates Point coordinates
         * @param aTolerance Largest difference between the values of the faces
         * @return Face indices, starting with the one that the field follows if there is a tie
         */
        Vector< uint > get_active_faces(
                const Matrix< DDRMat >& aCoordinates,
                real                    aTolerance ) override;

        /**
         * Evaluates one face, which continues smoothly beyond its edges.
         *
         * @param aFace Face index
         * @param aCoordinates Point coordinates
         * @return Value of the face
         */
        real get_face_value(
                uint                    aFace,
                const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Appends the derivatives of one face with respect to its ADVs.
         *
         * @param aFace Face index
         * @param aCoordinates Point coordinates
         * @param aWeight Factor to apply to the derivatives
         * @param aSensitivities Row of derivatives to append to
         */
        void append_face_dfield_dadvs(
                uint                    aFace,
                const Matrix< DDRMat >& aCoordinates,
                real                    aWeight,
                Matrix< DDRMat >&       aSensitivities ) override;

      private:
        /**
         * Fills the sensitivities with respect to all variables from the derivatives of a point.
         *
         * @param aPoint Point with derivatives with respect to its local coordinates
         */
        void fill_sensitivities( const Local_Point& aPoint );

        /**
         * Expresses the given coordinates in the local directions of the box, and evaluates the field there.
         *
         * @param aCoordinates Coordinate values
         * @return Local point
         */
        Local_Point get_local_point( const Matrix< DDRMat >& aCoordinates );
    };
}    // namespace moris::gen
