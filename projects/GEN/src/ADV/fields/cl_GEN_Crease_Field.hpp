/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Crease_Field.hpp
 *
 */

#pragma once

#include "cl_GEN_Field.hpp"

namespace moris::gen
{
    /**
     * Field whose zero isocontour is the crease between two faces of another field. Cutting the mesh along a crease before it is
     * cut along the surface puts mesh edges on the sharp edge where the faces meet.
     */
    class Crease_Field : public Field
    {
      private:
        std::shared_ptr< Field > mOwner;    // keeps the creased field alive
        Field*                   mField;    // creased field: the owner, or a field that it depends on
        uint                     mFirstFace;
        uint                     mSecondFace;
        real                     mSlopeRatio;
        real                     mIsocontour;

      public:
        /**
         * Constructor
         *
         * @param aOwner Field of the geometry with sharp edges
         * @param aField Field with the faces, which is the owner or a field that it depends on
         * @param aFirstFace Index of the first face in that field
         * @param aSecondFace Index of the second face in that field
         * @param aSlopeRatio Slope of the second face divided by the one of the first face. Scaling the faces to the same slope puts the
         * crease between them. Otherwise it would be almost parallel to the steeper one, and leave very thin cells. Has to be 1 if
         * the edge is not on the isocontour of both faces.
         * @param aIsocontour Value of the faces on the surface
         * @param aName Name of this field
         */
        Crease_Field(
                std::shared_ptr< Field > aOwner,
                Field*                   aField,
                uint                     aFirstFace,
                uint                     aSecondFace,
                real                     aSlopeRatio,
                real                     aIsocontour,
                std::string              aName );

        /**
         * Given a node index or coordinate, returns the field value.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Coordinate values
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
         * Creases are only defined for fields that are evaluated exactly.
         *
         * @return true
         */
        bool has_exact_derived_node_values() const override;

        /**
         * Evaluates the crease at a point.
         *
         * @param aCoordinates Point coordinates
         * @return Field value
         */
        real get_field_value_at_point( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Given a node index or coordinates, returns a vector of the field derivatives with respect to its ADVs.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Coordinate values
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
         * Gets the IDs of ADVs that this field depends on for evaluations.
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
         * Given a node index or coordinates, returns a vector of the field derivatives with respect to the nodal coordinates.
         * These are central differences, like the ones that analytic intersections use.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Coordinate values
         * @param aSensitivities Sensitivities to be filled with d(field value)/d(coordinate_j)
         */
        void get_dfield_dcoordinates(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates,
                Matrix< DDRMat >&       aSensitivities ) override;

        /**
         * Gets if the creased field has ADVs.
         *
         * @return If there are ADVs
         */
        bool has_advs() override;

        /**
         * A crease never needs to be remapped to a new mesh.
         *
         * @return nullptr
         */
        std::shared_ptr< mtk::Field > get_mtk_field() override;
    };
}    // namespace moris::gen
