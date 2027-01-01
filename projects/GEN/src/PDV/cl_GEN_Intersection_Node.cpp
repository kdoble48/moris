/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Intersection_Node.cpp
 *
 */

#include "cl_GEN_Intersection_Node.hpp"
#include "cl_GEN_Geometry.hpp"
#include "cl_GEN_Basis_Node.hpp"
#include "cl_GEN_Parent_Node.hpp"
#include "cl_MTK_Enums.hpp"
#include "fn_dot.hpp"
#include "fn_eye.hpp"
#include "fn_norm.hpp"
#include "fn_trans.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Intersection_Node::Intersection_Node(
            uint                        aNodeIndex,
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&          aFirstParentNode,
            const Parent_Node&          aSecondParentNode,
            real                        aLocalCoordinate,
            mtk::Geometry_Type          aBackgroundGeometryType,
            mtk::Interpolation_Order    aBackgroundInterpolationOrder )
            : Derived_Node(
                    aNodeIndex,
                    aBackgroundNodes,
                    0.5 * ( 1.0 - aLocalCoordinate ) * aFirstParentNode.get_parametric_coordinates() + 0.5 * ( 1.0 + aLocalCoordinate ) * aSecondParentNode.get_parametric_coordinates(),
                    aBackgroundGeometryType,
                    aBackgroundInterpolationOrder )
            , mParentNodes( { Basis_Node( aFirstParentNode, 0.5 * ( 1.0 - aLocalCoordinate ) ), Basis_Node( aSecondParentNode, 0.5 * ( 1.0 + aLocalCoordinate ) ) } )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    const Basis_Node& Intersection_Node::get_first_parent_node() const
    {
        return mParentNodes( 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    const Basis_Node& Intersection_Node::get_second_parent_node() const
    {
        return mParentNodes( 1 );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Intersection_Node::depends_on_advs() const
    {
        return this->get_interface_geometry().depends_on_advs() or mParentNodes( 0 ).depends_on_advs() or mParentNodes( 1 ).depends_on_advs();
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< Basis_Node >& Intersection_Node::get_locator_nodes() const
    {
        return mParentNodes;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Intersection_Node::is_on_interface( const Geometry& aGeometry ) const
    {
        return &aGeometry == &this->get_interface_geometry();
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Intersection_Node::get_interface_decomposition_index() const
    {
        return this->get_interface_geometry().get_decomposition_index();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Intersection_Node::parent_edge_is_intersected()
    {
        Geometric_Region tFirstRegion  = this->get_interface_geometry().get_geometric_region( this->get_first_parent_node().get_index(), this->get_first_parent_node().get_global_coordinates() );
        Geometric_Region tSecondRegion = this->get_interface_geometry().get_geometric_region( this->get_second_parent_node().get_index(), this->get_second_parent_node().get_global_coordinates() );
        if ( tFirstRegion == Geometric_Region::INTERFACE or tSecondRegion == Geometric_Region::INTERFACE )
        {
            return true;
        }

        // Only the regions decide, so that at most two edges of a triangle are cut. The local coordinate is not reliable for a
        // node that is almost on the interface: with 1 and 1e-17 at the parents it is rounded to 1, although nothing is cut.
        return tFirstRegion != tSecondRegion;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Intersection_Node::is_first_parent_on_interface()
    {
        return this->get_interface_geometry().get_geometric_region( this->get_first_parent_node().get_index(), this->get_first_parent_node().get_global_coordinates() ) == Geometric_Region::INTERFACE;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Intersection_Node::is_second_parent_on_interface()
    {
        return this->get_interface_geometry().get_geometric_region( this->get_second_parent_node().get_index(), this->get_second_parent_node().get_global_coordinates() ) == Geometric_Region::INTERFACE;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Intersection_Node::get_local_coordinate() const
    {
        return 1.0 - 2.0 * this->get_first_parent_node().get_basis();
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Intersection_Node::get_num_pdvs()
    {
        return this->get_global_coordinates().numel();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Intersection_Node::set_starting_pdv_id( moris_id aPDVStartingID )
    {
        mPDVStartingID = aPDVStartingID;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_id
    Intersection_Node::get_starting_pdv_id()
    {
        return mPDVStartingID;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Intersection_Node::set_id( moris_id aNodeID )
    {
        mNodeID = aNodeID;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Intersection_Node::set_owner( moris_index aNodeOwner )
    {
        mNodeOwner = aNodeOwner;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_id
    Intersection_Node::get_id()
    {
        return mNodeID;
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_index
    Intersection_Node::get_owner()
    {
        return mNodeOwner;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Intersection_Node::can_move_with_all_faces() const
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Intersection_Node::move_with_all_faces( const Vector< Matrix< DDRMat > >& aNormals )
    {
        Geometry&               tGeometry    = this->get_interface_geometry();
        const Matrix< DDRMat >& tCoordinates = this->get_global_coordinates();
        const real              tLength      = this->get_cell_length();
        Vector< uint >          tFaces       = tGeometry.get_surface_faces_at_point( tCoordinates, tLength );
        if ( tFaces.size() < 2 )
        {
            return;
        }

        // Add one face after another. Each one only corrects the movement in the direction that does not take the node off the ones before.
        Vector< Matrix< DDRMat > > tDirections;
        auto                       tGetFreeDirection = [ &tDirections ]( Matrix< DDRMat > aNormal ) {
            for ( const Matrix< DDRMat >& iDirection : tDirections )
            {
                aNormal = aNormal - dot( aNormal, iDirection ) * iDirection;
            }
            return aNormal;
        };
        const real tSmallestPart = 1e-3;
        for ( const Matrix< DDRMat >& iNormal : aNormals )
        {
            Matrix< DDRMat > tDirection = tGetFreeDirection( iNormal );
            if ( norm( tDirection ) > tSmallestPart * norm( iNormal ) )
            {
                tDirections.push_back( tDirection / norm( tDirection ) );
            }
        }
        eye( tCoordinates.numel(), tCoordinates.numel(), mFreeMovement );
        for ( uint iFace : tFaces )
        {
            Matrix< DDRMat > tGradient  = tGeometry.get_face_gradient( iFace, tCoordinates, 1e-5 * tLength );
            Matrix< DDRMat > tDirection = tGetFreeDirection( tGradient );
            const real       tPart      = norm( tDirection );
            if ( tPart > tSmallestPart * norm( tGradient ) )
            {
                tDirections.push_back( tDirection / tPart );
                Matrix< DDRMat > tMovement   = trans( tDirection ) / ( tPart * tPart );
                Matrix< DDRMat > tCorrection = tMovement * tGradient;
                for ( Matrix< DDRMat >& iMovement : mFaceMovements )
                {
                    iMovement = iMovement - tCorrection * iMovement;
                }
                mFreeMovement = mFreeMovement - tCorrection * mFreeMovement;
                mFaces.push_back( iFace );
                mFaceMovements.push_back( tMovement );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Intersection_Node::get_factor_along_edge( const Matrix< DDRMat >& aSensitivityFactor ) const
    {
        return mFaces.size() == 0 ? aSensitivityFactor : aSensitivityFactor * mFreeMovement;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Intersection_Node::append_movement_with_faces(
            Matrix< DDRMat >&       aCoordinateSensitivities,
            const Matrix< DDRMat >& aSensitivityFactor ) const
    {
        for ( uint iFace = 0; iFace < mFaces.size(); iFace++ )
        {
            Matrix< DDRMat > tFaceSensitivities( 1, 0 );
            this->get_interface_geometry().append_face_dfield_dadvs( mFaces( iFace ), this->get_global_coordinates(), tFaceSensitivities );
            append_columns( -1.0 * aSensitivityFactor * mFaceMovements( iFace ) * tFaceSensitivities, aCoordinateSensitivities );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Intersection_Node::append_face_adv_ids( Vector< sint >& aIDs ) const
    {
        for ( uint iFace : mFaces )
        {
            this->get_interface_geometry().append_face_adv_ids( iFace, this->get_global_coordinates(), aIDs );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Intersection_Node::append_columns(
            const Matrix< DDRMat >& aColumns,
            Matrix< DDRMat >&       aMatrix )
    {
        uint tNumColumns = aMatrix.n_cols();
        aMatrix.resize( aColumns.n_rows(), tNumColumns + aColumns.n_cols() );
        for ( uint iRow = 0; iRow < aColumns.n_rows(); iRow++ )
        {
            for ( uint iColumn = 0; iColumn < aColumns.n_cols(); iColumn++ )
            {
                aMatrix( iRow, tNumColumns + iColumn ) = aColumns( iRow, iColumn );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Intersection_Node::join_adv_ids(
            Vector< sint >&       aCombinedIDs,
            const Vector< sint >& aIDsToAdd )
    {
        // Resize IDs
        uint tJoinedSensitivityLength = aCombinedIDs.size();
        aCombinedIDs.resize( tJoinedSensitivityLength + aIDsToAdd.size() );

        // Join IDs
        for ( uint tAddedSensitivity = 0; tAddedSensitivity < aIDsToAdd.size(); tAddedSensitivity++ )
        {
            aCombinedIDs( tJoinedSensitivityLength + tAddedSensitivity ) = aIDsToAdd( tAddedSensitivity );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}
