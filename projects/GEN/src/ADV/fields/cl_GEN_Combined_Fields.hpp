/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Combined_Fields.hpp
 *
 */

#pragma once

#include "cl_GEN_Field.hpp"

namespace moris::gen
{
    /**
     * Combines fields with a minimum (union of the negative regions) or a maximum (intersection).
     *
     * With a blend radius r > 0, the minimum of the field values f_i is replaced by a smooth minimum,
     *
     *     min over all weights w_i >= 0 with sum( w_i ) = 1 of   sum( w_i * f_i ) + r / 2 * ( sum( w_i^2 ) - 1 ).
     *
     * The maximum is handled by flipping signs. This has the following properties:
     *  - All fields are treated the same, so their order does not matter for any number of fields.
     *  - If all fields are Lipschitz continuous with constant L, so is the result (L = 1 for signed distances).
     *  - The result has continuous first derivatives (if the fields do), which are the weighted sum of the
     *    derivatives of the fields. The weights are the w_i above.
     *  - Fields which are at least r away from the minimum have zero weight. If only one field is left, the result is
     *    exactly that field, so geometry away from a joint does not change.
     *  - For two fields with difference d, |d| < r, this is min( f_1, f_2 ) - ( r - |d| )^2 / ( 4 r ).
     *  - A union only gains material, an intersection only loses material. The field value changes by at most
     *    r / 2 * ( 1 - 1 / n ) where n fields are equal, i.e. r / 4 for two fields. This also applies to faces of two
     *    fields which coincide or are nearly parallel, not only to joints.
     *
     * Relation to the radius R of a circular fillet, for two flat faces given by signed distance fields, where a is the
     * angle between the face normals (a = 90 degrees for perpendicular faces). The blend is a parabola, not an arc:
     *  - It leaves each face at a distance r / sin( a ) from the sharp corner; an arc does so at R * tan( a / 2 ).
     *    For perpendicular faces r = R, so a blend and an arc with the same radius touch the faces at the same points.
     *  - Its smallest radius of curvature, at the middle, is r * cos( a / 2 ) / ( 2 * sin( a / 2 )^2 ). For
     *    perpendicular faces this is r / sqrt( 2 ), so use r = sqrt( 2 ) * R to guarantee a minimum radius R.
     * If the fields are not signed distances (e.g. superellipses or scaled fields), r is measured in field values and
     * must be multiplied by the magnitude of the field gradient to get the same size.
     */
    class Combined_Fields : public Field
    {

      private:
        /**
         * Field which contributes to the combined field at a specific point
         */
        struct Contribution
        {
            uint mFieldIndex;
            real mWeight;
        };

        /**
         * Combined field at a specific point
         */
        struct Blend
        {
            real                   mScaledValue;
            Vector< Contribution > mContributions;
        };

        Vector< std::shared_ptr< Field > > mFields;
        real                               mScale;
        real                               mBlendRadius;

      public:
        /**
         * Combined field constructor
         *
         * @param aFields Created fields
         * @param aUseMinimum Whether or not to use minimum or maximum value when combining fields
         * @param aName Name of this field
         * @param aBlendRadius Size of the smooth transition between fields, 0 for a sharp minimum or maximum
         */
        Combined_Fields(
                const Vector< std::shared_ptr< Field > >& aFields,
                bool                                      aUseMinimum  = true,
                std::string                               aName        = "",
                real                                      aBlendRadius = 0.0 );

        /**
         * Given a node coordinate, returns the minimum (or maximum) field value of all fields that have been combined,
         * or the smooth minimum (or maximum) if there is a blend radius.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates vector of coordinate values
         * @return Minimum field value, after scaling has been applied
         */
        real get_field_value(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Gets a field value of a derived node.
         *
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         * @return Field value
         */
        real get_field_value(
                const Derived_Node& aDerivedNode,
                const Node_Manager& aNodeManager ) override;

        /**
         * Splits the value at a derived node into contributions of fields which are either evaluated exactly at the node, or
         * interpolated from its locators. How the value follows a moving node is different for both.
         *
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         * @param aWeight Weight of this field
         * @param aContributions Fields with their weights to append to
         */
        void append_contributing_fields(
                const Derived_Node&                  aDerivedNode,
                const Node_Manager&                  aNodeManager,
                real                                 aWeight,
                Vector< std::pair< Field*, real > >& aContributions ) override;

        /**
         * Exact derived-node values if every combined field has them.
         *
         * @return If derived-node values are exact point evaluations
         */
        bool has_exact_derived_node_values() const override;

        /**
         * The minimum or maximum of several fields is taken at the derived node, not at the background nodes.
         *
         * @return If there is only one field, and it is interpolated
         */
        bool interpolates_derived_node_values() const override;

        /**
         * Minimum (or maximum) of the combined fields at a point.
         *
         * @param aCoordinates Point coordinates
         * @return Field value
         */
        real get_field_value_at_point( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Given a node index or coordinate, returns a vector of the field derivatives with respect to its ADVs.
         * This joins the weighted derivatives of all fields which contribute at this point, so the length can change
         * from point to point. It always matches the determining ADV IDs at the same point.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Vector of coordinate values
         * @return Vector of sensitivities
         */
        const Matrix< DDRMat >& get_dfield_dadvs(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Gets a vector of the field derivatives with respect to ADVs of a derived node.
         *
         * @param aSensitivities Sensitivities to fill for the given derived node
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         */
        void get_dfield_dadvs(
                Matrix< DDRMat >&   aSensitivities,
                const Derived_Node& aDerivedNode,
                const Node_Manager& aNodeManager ) override;

        /**
         * Given a node index or coordinates, returns a vector of the field derivatives with respect to the nodal
         * coordinates.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Vector of coordinate values
         * @param aSensitivities Sensitivities to be filled with d(field value)/d(coordinate_j)
         */
        void get_dfield_dcoordinates(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates,
                Matrix< DDRMat >&       aSensitivities ) override;

        /**
         * Gets the IDs of ADVs which this field depends on for evaluations.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Node coordinates
         * @return Determining ADV IDs at this node
         */
        Vector< sint > get_determining_adv_ids(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Gets the IDs of ADVs that this field depends on for evaluations at a derived node.
         *
         * @param aDeterminingADVIDs Determining ADV IDs to fill for the given derived node
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         */
        void get_determining_adv_ids(
                Vector< sint >&     aDeterminingADVIDs,
                const Derived_Node& aDerivedNode,
                const Node_Manager& aNodeManager ) override;

        /**
         * Gets if any of the combined fields has ADVs.
         *
         * @return if this field has ADVs
         */
        bool has_advs() override;

        using Field::set_advs;

        /**
         * Sets the ADVs of all of the combined fields.
         *
         * @param aADVs Distributed ADVs
         */
        void set_advs( sol::Dist_Vector* aADVs ) override;

        /**
         * Imports the ADVs of all of the combined fields.
         *
         * @param aOwnedADVs Full owned distributed ADV vector
         */
        void import_advs( sol::Dist_Vector* aOwnedADVs ) override;

        /**
         * Replaces the combined fields with the updated fields of the same name, e.g. after they have been discretized.
         *
         * @param aUpdatedFields Updated fields
         */
        void update_dependencies( const Vector< std::shared_ptr< Field > >& aUpdatedFields ) override;

        /**
         * Gets an MTK field, if this field needs to be remapped to a new mesh
         *
         * @return MTK field
         */
        std::shared_ptr< mtk::Field > get_mtk_field() override;

        /**
         * Gets the number of smooth faces. Without a blend radius, these are the faces of all input fields. With a blend radius,
         * the input fields blend into a single face.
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
         * Appends the IDs of the ADVs that determine one face.
         *
         * @param aFace Face index
         * @param aCoordinates Point coordinates
         * @param aDeterminingADVIDs IDs to append to
         */
        void append_face_adv_ids(
                uint                    aFace,
                const Matrix< DDRMat >& aCoordinates,
                Vector< sint >&         aDeterminingADVIDs ) override;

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

        /**
         * Appends the IDs of the ADVs that determine a crease.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @param aCoordinates Point coordinates
         * @param aDeterminingADVIDs IDs to append to
         */
        void append_crease_adv_ids(
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCoordinates,
                Vector< sint >&         aDeterminingADVIDs ) override;

        /**
         * Appends every field whose creases have to be resolved to resolve the edges of this field.
         *
         * @param aCreasedFields Fields to append to, each with the factor from a change of its value to one of this field
         */
        void append_creased_fields( Vector< std::pair< Field*, real > >& aCreasedFields ) override;

      private:
        /**
         * Finds the input field which a face belongs to.
         *
         * @param aFace Face index in this field
         * @return Index of the input field, and face index in that field
         */
        std::pair< uint, uint > locate_face( uint aFace ) const;

        /**
         * Evaluates all fields at a point, and combines them.
         *
         * @param aArguments Arguments for evaluating a field value, either node index + coordinates or derived node + node manager
         * @return Combined value and the fields which contribute to it. There is always at least one.
         */
        template< typename... Arguments >
        Blend blend( const Arguments&... aArguments );

        /**
         * Combines values of all fields at the same point.
         *
         * @param aScaledValues Field values, multiplied by the scale such that the smallest one determines the result
         * @return Combined value and the fields which contribute to it. There is always at least one.
         */
        Blend blend_values( const Vector< real >& aScaledValues ) const;

        /**
         * Appends sensitivities of a single field to a joined row vector.
         *
         * @param aJoinedSensitivities Row vector to append to
         * @param aFieldSensitivities Sensitivities of the field
         * @param aWeight Weight of the field
         */
        static void append_weighted_sensitivities(
                Matrix< DDRMat >&       aJoinedSensitivities,
                const Matrix< DDRMat >& aFieldSensitivities,
                real                    aWeight );
    };
}    // namespace moris::gen
