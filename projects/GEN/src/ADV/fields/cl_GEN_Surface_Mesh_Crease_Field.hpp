/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Surface_Mesh_Crease_Field.hpp
 *
 */

#pragma once

#include <array>

#include "cl_GEN_Field.hpp"

namespace moris::gen
{
    /**
     * Sharp edge of a surface mesh between two facets, or border between two named faces. In 2D, this is a vertex between two line
     * segments, with equal end points. The crease through the edge is perpendicular to the difference of the two directions.
     */
    struct Sharp_Edge
    {
        std::array< real, 3 > mFirstPoint;
        std::array< real, 3 > mSecondPoint;
        std::array< real, 3 > mFirstDirection;     // unit normal of the facet on one side. At a border: unit vector in the facet, away from the edge
        std::array< real, 3 > mSecondDirection;    // the same for the facet on the other side
    };

    /**
     * Field whose zero isocontour contains a chain of these edges of a surface mesh, and halves the angle between the facets on
     * both sides. Cutting the mesh along this crease before it is cut along the surface puts mesh edges on them.
     */
    class Surface_Mesh_Crease_Field : public Field
    {
      private:
        Vector< Sharp_Edge > mEdges;

      public:
        /**
         * Constructor
         *
         * @param aEdges Connected sharp edges. The first directions all have to belong to the same side of the chain.
         * @param aName Name of this field
         */
        Surface_Mesh_Crease_Field(
                Vector< Sharp_Edge > aEdges,
                std::string          aName );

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
         * A crease is evaluated exactly at any point.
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
         * A surface mesh does not move, so its creases have no ADVs.
         *
         * @return false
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
