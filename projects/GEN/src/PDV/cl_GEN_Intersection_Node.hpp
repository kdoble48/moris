/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Intersection_Node.hpp
 *
 */

#pragma once

#include "cl_GEN_Derived_Node.hpp"

namespace moris::gen
{
    // Forward declare necessary classes
    class Geometry;
    class Background_Node;
    class Basis_Node;
    class Parent_Node;

    class Intersection_Node : public Derived_Node
    {
      private:
        Vector< Basis_Node > mParentNodes;
        moris_id mPDVStartingID;
        moris_id mNodeID    = -1;
        moris_index mNodeOwner = -1;

        // On a sharp edge: the faces that the node follows, the movement (column) for each unit of a decrease of their value, and the
        // matrix that takes the movement along the intersected edge to the part that they leave free
        Vector< uint >             mFaces;
        Vector< Matrix< DDRMat > > mFaceMovements;
        Matrix< DDRMat >           mFreeMovement;

      public:
        /**
         * Constructor
         *
         * @param aNodeIndex This node's index on the processor if it is admitted
         * @param aBackgroundNodes Background nodes of the element where this node resides
         * @param aFirstParentNode First parent node information
         * @param aSecondParentNode Second parent node information
         * @param aBackgroundGeometryType Background element geometry type
         * @param aBackgroundInterpolationOrder Background element interpolation order
         * @param aInterfaceGeometry Interface geometry
         */
        Intersection_Node(
                uint                        aNodeIndex,
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&          aFirstParentNode,
                const Parent_Node&          aSecondParentNode,
                real                        aLocalCoordinate,
                mtk::Geometry_Type          aBackgroundGeometryType,
                mtk::Interpolation_Order    aBackgroundInterpolationOrder );

        /**
         * Gets if this node's position depends on ADVs. This means either the interface geometry or the parent nodes depend on ADVs.
         *
         * @return ADV dependence
         */
        bool depends_on_advs() const override;

        /**
         * Gets the locator nodes of this derived node.
         * For intersection nodes, these are its parents.
         *
         * @return Locator nodes
         */
        const Vector< Basis_Node >& get_locator_nodes() const override;

        /**
         * Gets if this intersection node can be determined that it is on a specific interface without any field evaluation.
         *
         * @param aGeometry Potential interface geometry
         * @return If this node is on the requested interface
         */
        bool is_on_interface( const Geometry& aGeometry ) const override;

        /**
         * Gets the decomposition index of the geometry whose interface created this node (Geometry::get_decomposition_index()).
         *
         * @return Decomposition index of the interface geometry
         */
        uint get_interface_decomposition_index() const;

        /**
         * Returns if the parent edge is intersected (if the local coordinate of the intersection lies between
         * -1 and 1)
         *
         * @return If the edge is intersected
         */
        bool parent_edge_is_intersected();

        /**
         * Returns if the first parent used to create this node is on the geoemtry interface already.
         *
         * @return If the first parent is on the interface
         */
        bool is_first_parent_on_interface();

        /**
         * Returns if the second parent used to create this node is on the geometry interface already.
         *
         * @return If the second parent is on the interface
         */
        bool is_second_parent_on_interface();

        /**
         * Gets the local coordinate of this intersection node inside of the parent edge.
         *
         * @return Local coordinate
         */
        real get_local_coordinate() const;

        /**
         * Gets the number of PDVs on this intersection node.
         *
         * @return Number of PDVs
         */
        uint get_num_pdvs() override;

        /**
         * Sets the starting index to be able to use the intersection coordinates of this node as PDVs
         *
         * @param aPDVStartingID The global index of the first PDV on the host
         */
        void set_starting_pdv_id( moris_id aPDVStartingID ) override;

        /**
         * Get the starting global index for the intersection coordinate PDVs
         *
         * @return The global index of the first PDV on the host
         */
        moris_id get_starting_pdv_id() override;

        /**
         * Set the node ID for this node.
         *
         * @param aNodeID Node ID
         */
        void set_id( moris_id aNodeID ) override;

        /**
         * Set the owning processor for this node.
         *
         * @param aNodeOwner Owning processor
         */
        void set_owner( moris_index aNodeOwner ) override;

        /**
         * Get the ID for this node.
         *
         * @return Node ID
         */
        moris_id get_id() override;

        /**
         * Get the owning processor for this node.
         *
         * @return Owning processor
         */
        moris_index get_owner() override;

        /**
         * Gets whether move_with_all_faces() can be used. Default: false.
         *
         * @return If this node can follow all faces of a sharp edge
         */
        virtual bool can_move_with_all_faces() const;

        /**
         * If this node is on a sharp edge of the shape, lets it move with all faces that meet there. Without this, it moves along its
         * edge with one face only, and with its parents in the other directions.
         *
         * @param aNormals Vectors normal to the sides of the mesh and of the shapes cut before that the node lies on and has to stay on
         */
        void move_with_all_faces( const Vector< Matrix< DDRMat > >& aNormals );

      protected:

        /**
         * Gets the geometry that this intersection node was created on its interface.
         *
         * @return Geometry reference
         */
        virtual Geometry& get_interface_geometry() = 0;

        /**
         * Gets the geometry that this intersection node was created on its interface (const version)
         *
         * @return Const geometry reference
         */
        virtual const Geometry& get_interface_geometry() const = 0;

        /**
         * Gets the first parent node of this intersection node.
         *
         * @return First parent node
         */
        const Basis_Node& get_first_parent_node() const;

        /**
         * Gets the second parent node of this intersection node.
         *
         * @return Second parent node
         */
        const Basis_Node& get_second_parent_node() const;

        /**
         * Gets the part of a factor for the coordinates that applies to the movement along the intersected edge.
         *
         * @param aSensitivityFactor Factor for the coordinates of this node
         * @return Factor for the movement along the edge. The same if this node does not follow several faces.
         */
        Matrix< DDRMat > get_factor_along_edge( const Matrix< DDRMat >& aSensitivityFactor ) const;

        /**
         * Appends the movement with the faces of a sharp edge, and the IDs of the ADVs of these faces.
         *
         * @param aCoordinateSensitivities Coordinate sensitivities to append to
         * @param aSensitivityFactor Factor for the coordinates of this node
         * @param aIDs IDs to append to
         */
        void append_movement_with_faces( Matrix< DDRMat >& aCoordinateSensitivities, const Matrix< DDRMat >& aSensitivityFactor ) const;
        void append_face_adv_ids( Vector< sint >& aIDs ) const;

        /**
         * Appends the columns of a matrix to another one.
         *
         * @param aColumns Columns to append
         * @param aMatrix Matrix to append to
         */
        static void append_columns( const Matrix< DDRMat >& aColumns, Matrix< DDRMat >& aMatrix );

        /**
         * Function for appending to the depending ADV IDs member variable, eliminating duplicate code
         *
         * @param aCombinedIDs Combined IDs
         * @param aIDsToAdd IDs to add
         */
        static void join_adv_ids(
                Vector< sint >&       aCombinedIDs,
                const Vector< sint >& aIDsToAdd );
    };
}
