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

        /**
         * Gets the number of smooth faces.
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

        /**
         * Gets whether two faces can meet in a sharp edge or point.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @return If a crease between these faces is defined
         */
        bool has_crease(
                uint aFirstFace,
                uint aSecondFace ) const override;

        /**
         * Evaluates the crease between two faces.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @param aCoordinates Point coordinates
         * @return Crease value
         */
        real get_crease_value(
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Appends the derivatives of a crease with respect to its ADVs.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @param aCoordinates Point coordinates
         * @param aWeight Factor to apply to the derivatives
         * @param aSensitivities Row of derivatives to append to
         */
        void append_crease_dfield_dadvs(
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCoordinates,
                real                    aWeight,
                Matrix< DDRMat >&       aSensitivities ) override;

      private:
        /**
         * Gets the number of faces in the meridian half-plane. The default is one smooth face.
         *
         * @return Number of faces
         */
        virtual uint get_num_profile_faces() const;

        /**
         * Evaluates one face in the meridian half-plane, which continues smoothly beyond its edges. The solid must be where all
         * faces are negative.
         *
         * @param aFace Face index in the meridian half-plane
         * @param aRadial Distance from the axis (never negative)
         * @param aHeight Height along the axis, measured from the center
         * @return Signed distance from the face and derivatives
         */
        virtual Profile evaluate_profile_face(
                uint aFace,
                real aRadial,
                real aHeight );

        /**
         * Gets whether the first face reaches the axis in a pointed tip. That face is then split into four quarters around the
         * axis, so that the creases between the quarters are two planes that cross at the tip.
         *
         * @return If there is a tip
         */
        virtual bool has_tip();

        /**
         * Evaluates one of two planes that contain the axis.
         *
         * @param aPlane Plane index, 0 or 1
         * @param aPoint Point relative to the axis
         * @param aAxisSensitivity If given, filled with the derivatives with respect to the axis variables
         * @param aNormal Filled with the unit normal of the plane
         * @return Signed distance from the plane
         */
        real evaluate_axial_plane(
                uint              aPlane,
                const Axis_Point& aPoint,
                real*             aNormal,
                real*             aAxisSensitivity = nullptr );

        /**
         * Gets the face in the meridian half-plane that a face of this field is a part of.
         *
         * @param aFace Face index in this field
         * @return Face index in the meridian half-plane
         */
        static uint get_profile_face( uint aFace );

        /**
         * Fills the sensitivities with respect to all variables from the derivatives in the meridian half-plane.
         *
         * @param aPoint Point relative to the axis
         * @param aProfile Signed distance in the meridian half-plane with its derivatives
         */
        void fill_sensitivities(
                const Axis_Point& aPoint,
                const Profile&    aProfile );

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
