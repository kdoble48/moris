/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Scaled_Field.hpp
 *
 */

#pragma once

#include <utility>

#include "cl_GEN_Field.hpp"
#include "cl_MTK_Mesh_Core.hpp"

namespace moris::gen
{
    class Scaled_Field : public Field
    {

      private:
        std::shared_ptr< Field > mField;

      public:
        /**
         * Constructor
         *
         * @param aADVs ADV vector
         * @param aFieldVariableIndices Indices of field variables to be filled by the ADVs
         * @param aADVIndices The indices of the ADV vector to fill in the field variables
         * @param aConstants The constant field variables not filled by ADVs
         * @param aName Name of this field
         * @param aField Field that this field will scale
         */
        Scaled_Field(
                std::shared_ptr< Field > aField,
                ADV_ARG_TYPES )
                : Field( ADV_ARGS )
                , mField( std::move( aField ) )
        {
            VARIABLE_CHECK( 1 );
            MORIS_ERROR( mField, "A scaled field must be given an input field." );
        }

        /**
         * Constructor using created ADVs.
         *
         * @param aField Given field that this field will scale
         * @param aScalingFactor Scaling factor for the given field
         * @param aName Name of this field
         */
        Scaled_Field(
                std::shared_ptr< Field > aField,
                const ADV&               aScalingFactor,
                std::string              aName );

        /**
         * Given a node index, returns the field value.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Node coordinates
         * @return Field value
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
         * Exact derived-node values if the scaled field has them.
         *
         * @return If derived-node values are exact point evaluations
         */
        bool has_exact_derived_node_values() const override;

        /**
         * Interpolated derived-node values if the scaled field has them.
         *
         * @return If derived-node values are interpolated from background-node values
         */
        bool interpolates_derived_node_values() const override;

        /**
         * Scaled field value at a point.
         *
         * @param aCoordinates Point coordinates
         * @return Field value
         */
        real get_field_value_at_point( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Given a node index, evaluates the sensitivity of the field with respect to all of the
         * field variables.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Node coordinates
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
         * Gets if the scaling factor or the scaled field has ADVs.
         *
         * @return if this field has ADVs
         */
        bool has_advs() override;

        using Field::set_advs;

        /**
         * Sets the ADVs of this field and of the scaled field.
         *
         * @param aADVs Distributed ADVs
         */
        void set_advs( sol::Dist_Vector* aADVs ) override;

        /**
         * Imports the ADVs of this field and of the scaled field.
         *
         * @param aOwnedADVs Full owned distributed ADV vector
         */
        void import_advs( sol::Dist_Vector* aOwnedADVs ) override;

        /**
         * Sets the dependencies of this field after they have been found by update_dependencies().
         *
         * @param aDependencyFields Fields that this field depends on.
         */
        void update_dependencies( const Vector< std::shared_ptr< Field > >& aUpdatedFields ) override;

        /**
         * Gets an MTK field, if this field needs to be remapped to a new mesh
         *
         * @return MTK field
         */
        std::shared_ptr< mtk::Field > get_mtk_field() override;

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

    };
}    // namespace moris::gen
