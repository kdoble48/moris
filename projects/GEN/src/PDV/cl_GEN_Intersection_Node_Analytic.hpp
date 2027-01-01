/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Intersection_Node_Analytic.hpp
 *
 */

#pragma once

#include "cl_GEN_Intersection_Node_Level_Set.hpp"

namespace moris::gen
{
    /**
     * Intersection node on an analytic level set field (use_analytic_intersection): the local coordinate xi* is the
     * root of r( xi ) = phi( x( xi ) ) - c along the parent edge, x( xi ) = 0.5 ( 1 - xi ) x_1 + 0.5 ( 1 + xi ) x_2,
     * found on the analytic field itself (Level_Set_Geometry::compute_intersection_local_coordinate_analytic).
     *
     * Sensitivities by implicit differentiation of r( xi*; p, x_1, x_2 ) = 0 at the intersection point x*:
     *   d xi* / d p   = - ( d phi / d p )( x* ) / ( d r / d xi ),   d r / d xi = 0.5 grad phi( x* ) . ( x_2 - x_1 )
     *   d xi* / d x_1 = - 0.5 ( 1 - xi* ) grad phi( x* ) / ( d r / d xi ),   d xi* / d x_2 = - 0.5 ( 1 + xi* ) grad phi( x* ) / ( d r / d xi )
     * The spatial gradient is a central difference of the analytic field (step 1e-6 of the parent edge length). Where
     * d r / d xi = 0 the sensitivities are an error (the root is not differentiable there).
     *
     * Linear fallback (the root could not be bracketed: field not finite inside the edge, or no convergence within
     * analytic_intersection_max_iterations): the coordinate is the linear crossing of the exact end values, and the
     * sensitivities are those of that crossing, d xi / d phi_i (as Intersection_Node_Linear) times the field
     * sensitivities and the exact field gradient at the parents.
     */
    class Intersection_Node_Analytic : public Intersection_Node_Level_Set
    {
      public:
        Intersection_Node_Analytic(
                uint                              aNodeIndex,
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&                aFirstParentNode,
                const Parent_Node&                aSecondParentNode,
                mtk::Geometry_Type                aBackgroundGeometryType,
                mtk::Interpolation_Order          aBackgroundInterpolationOrder,
                Level_Set_Geometry&               aInterfaceGeometry );

        void append_dcoordinate_dadv(
                Matrix< DDRMat >&       aCoordinateSensitivities,
                const Matrix< DDRMat >& aSensitivityFactor ) const override;

        Vector< sint > get_coordinate_determining_adv_ids() const override;

        /**
         * Whether this edge's analytic root fell back to the linear crossing (see Level_Set_Geometry); its
         * sensitivities are then those of the linear crossing of the exact end values.
         */
        bool is_linear_fallback() const { return mLinearFallback; }

        /**
         * If this node is on a sharp edge of the shape, lets it move with all faces that meet there. Without this, it moves along its
         * edge with one face only, and with its parents in the other directions.
         *
         * @param aNormals Vectors normal to the sides of the mesh and of the shapes cut before that the node lies on and has to stay on
         */
        void move_with_all_faces( const Vector< Matrix< DDRMat > >& aNormals );

      private:
        bool mLinearFallback;    // the analytic root fell back to the linear crossing on this edge

        // On a sharp edge: the faces that the node follows, the movement (column) for each unit of a decrease of their value, and the
        // matrix that takes the movement along the intersected edge to the part that they leave free
        Vector< uint >             mFaces;
        Vector< Matrix< DDRMat > > mFaceMovements;
        Matrix< DDRMat >           mFreeMovement;

        /**
         * Appends the movement along the intersected edge and with its ends.
         */
        void append_movement_along_edge(
                Matrix< DDRMat >&       aCoordinateSensitivities,
                const Matrix< DDRMat >& aSensitivityFactor ) const;

        const Vector< Basis_Node >& get_field_basis_nodes() const override;

        real get_dxi_dfield_from_ancestor( uint aAncestorIndex ) const override;

        Matrix< DDRMat > get_dxi_dcoordinate_first_parent() const override;

        Matrix< DDRMat > get_dxi_dcoordinate_second_parent() const override;

        /**
         * d r / d xi at the intersection point; fills the spatial gradient of the field there (1 x dim). Errors where it is
         * zero or not finite (field flat or tangent to the edge at the root): the root has no sensitivity there.
         */
        real get_dresidual_dxi( Matrix< DDRMat >& aGradient ) const;

        /**
         * Exact spatial gradient of the field at a parent (central difference), for the linear-fallback sensitivities.
         */
        Matrix< DDRMat > get_parent_field_gradient( const Basis_Node& aParentNode ) const;
    };
}    // namespace moris::gen
