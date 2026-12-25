/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Intersection_Node_Surface_Mesh.cpp
 *
 */

#include "cl_GEN_Intersection_Node_Surface_Mesh.hpp"
#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#include "cl_GEN_Parent_Node.hpp"

#include "cl_GEN_Basis_Node.hpp"

#include "fn_norm.hpp"
#include "fn_eye.hpp"
#include "fn_trans.hpp"

namespace moris::gen
{
    Intersection_Node_Surface_Mesh::Intersection_Node_Surface_Mesh(
            uint                     aNodeIndex,
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&       aFirstParentNode,
            const Parent_Node&       aSecondParentNode,
            mtk::Geometry_Type       aBackgroundGeometryType,
            mtk::Interpolation_Order aBackgroundInterpolationOrder,
            Surface_Mesh_Geometry&   aInterfaceGeometry )
            : Intersection_Node(
                    aNodeIndex,
                    aBackgroundNodes,
                    aFirstParentNode,
                    aSecondParentNode,
                    aInterfaceGeometry.compute_intersection_local_coordinate( aBackgroundNodes, aFirstParentNode, aSecondParentNode ),
                    aBackgroundGeometryType,
                    aBackgroundInterpolationOrder )
            , mInterfaceGeometry( aInterfaceGeometry )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometry& Intersection_Node_Surface_Mesh::get_interface_geometry()
    {
        return mInterfaceGeometry;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Geometry& Intersection_Node_Surface_Mesh::get_interface_geometry() const
    {
        return mInterfaceGeometry;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Intersection_Node_Surface_Mesh::append_dcoordinate_dadv( Matrix< DDRMat >& aCoordinateSensitivities, const Matrix< DDRMat >& aSensitivityFactor ) const
    {
        // Get parent nodes
        const Basis_Node& tFirstParentNode  = this->get_first_parent_node();
        const Basis_Node& tSecondParentNode = this->get_second_parent_node();

        // Compute parent vector
        Matrix< DDRMat > tParentVector = trans( tSecondParentNode.get_global_coordinates() - tFirstParentNode.get_global_coordinates() );
        uint             tDimension    = tParentVector.n_rows();

        // Find the facet that this node sits on. The derivatives below are those of the intersection with that facet,
        // so they are one-sided if the node is on the boundary between two facets (see Intersection_Derivative_Status).
        uint                    tFacetIndex   = 0;
        Edge_Facet_Intersection tIntersection = mInterfaceGeometry.find_intersected_facet(
                tFirstParentNode.get_global_coordinates(),
                tSecondParentNode.get_global_coordinates(),
                this->get_local_coordinate(),
                tFacetIndex );
        MORIS_ERROR( tIntersection.mExists,
                "Intersection_Node_Surface_Mesh - no facet of the surface mesh found at the intersection node, so its sensitivities cannot be computed." );

        // Sensitivities from the surface mesh moving: dx/dadv = 1/2 * ( parent vector ) * dxi/dadv
        if ( mInterfaceGeometry.depends_on_advs() )
        {
            Matrix< DDRMat > tSensitivitiesToAdd =
                    0.5 * aSensitivityFactor * tParentVector * mInterfaceGeometry.get_dlocal_coordinate_dadvs( tFacetIndex, tIntersection );

            // Resize sensitivities
            uint tJoinedSensitivityLength = aCoordinateSensitivities.n_cols();
            aCoordinateSensitivities.resize( tSensitivitiesToAdd.n_rows(),
                    tJoinedSensitivityLength + tSensitivitiesToAdd.n_cols() );

            // Join sensitivities
            for ( uint iCoordinateIndex = 0; iCoordinateIndex < tSensitivitiesToAdd.n_rows(); iCoordinateIndex++ )
            {
                for ( uint iAddedSensitivity = 0; iAddedSensitivity < tSensitivitiesToAdd.n_cols(); iAddedSensitivity++ )
                {
                    aCoordinateSensitivities( iCoordinateIndex, tJoinedSensitivityLength + iAddedSensitivity ) =
                            tSensitivitiesToAdd( iCoordinateIndex, iAddedSensitivity );
                }
            }
        }

        // Add first parent coordinate sensitivities
        if ( tFirstParentNode.depends_on_advs() )
        {
            Deformation_Point tDxiDParent = tIntersection.get_dxi_dfirst_parent();
            Matrix< DDRMat >  tDxiDCoordinates( 1, tDimension );
            for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
            {
                tDxiDCoordinates( iAxis ) = tDxiDParent[ iAxis ];
            }
            Matrix< DDRMat > tLocCoord          = ( 1.0 - this->get_local_coordinate() ) * eye( tDimension, tDimension );
            Matrix< DDRMat > tSensitivityFactor = 0.5 * aSensitivityFactor * ( tLocCoord + tParentVector * tDxiDCoordinates );
            tFirstParentNode.append_dcoordinate_dadv( aCoordinateSensitivities, tSensitivityFactor );
        }

        // Add second parent coordinate sensitivities
        if ( tSecondParentNode.depends_on_advs() )
        {
            Deformation_Point tDxiDParent = tIntersection.get_dxi_dsecond_parent();
            Matrix< DDRMat >  tDxiDCoordinates( 1, tDimension );
            for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
            {
                tDxiDCoordinates( iAxis ) = tDxiDParent[ iAxis ];
            }
            Matrix< DDRMat > tLocCoord          = ( 1.0 + this->get_local_coordinate() ) * eye( tDimension, tDimension );
            Matrix< DDRMat > tSensitivityFactor = 0.5 * aSensitivityFactor * ( tLocCoord + tParentVector * tDxiDCoordinates );
            tSecondParentNode.append_dcoordinate_dadv( aCoordinateSensitivities, tSensitivityFactor );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint >
    Intersection_Node_Surface_Mesh::get_coordinate_determining_adv_ids() const
    {
        // Initialize ADV IDs
        Vector< sint > tCoordinateDeterminingADVIDs;

        // ADVs of the surface mesh, in the same order as the sensitivities
        if ( mInterfaceGeometry.depends_on_advs() )
        {
            Intersection_Node::join_adv_ids( tCoordinateDeterminingADVIDs, mInterfaceGeometry.get_determining_adv_ids() );
        }

        // Get parent nodes
        const Basis_Node& tFirstParentNode  = this->get_first_parent_node();
        const Basis_Node& tSecondParentNode = this->get_second_parent_node();

        // Add parent IDs
        if ( tFirstParentNode.depends_on_advs() )
        {
            Intersection_Node::join_adv_ids( tCoordinateDeterminingADVIDs, tFirstParentNode.get_coordinate_determining_adv_ids() );
        }
        if ( tSecondParentNode.depends_on_advs() )
        {
            Intersection_Node::join_adv_ids( tCoordinateDeterminingADVIDs, tSecondParentNode.get_coordinate_determining_adv_ids() );
        }

        // Return joined ADV IDs
        return tCoordinateDeterminingADVIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
