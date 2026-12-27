/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Signed_Distance_Field.cpp
 *
 */

#include "cl_GEN_Signed_Distance_Field.hpp"

#include <algorithm>

#include "cl_SDF_Generator.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "cl_SOL_Matrix_Vector_Factory.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Signed_Distance_Field::Signed_Distance_Field(
            const std::string& aObjectPath,
            Vector< real >     aObjectOffset,
            real               aSDFShift,
            Vector< std::string > aFaces,
            real                  aBand,
            std::string           aName )
            : Field_Discrete_Integration( {}, aName.empty() ? aObjectPath : aName )
            , mFaces( std::move( aFaces ) )
            , mBand( aBand )
    {
        mObjectPath = aObjectPath;

        if ( aObjectOffset.size() == 3 )
        {
            mObjectOffset = aObjectOffset;
        }

        mShift = aSDFShift;

        MORIS_ERROR( mBand >= 0.0, "The parameter sdf_band is %g, but must not be negative.", mBand );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Signed_Distance_Field::get_field_value( uint aNodeIndex )
    {
        MORIS_ASSERT( mValues.numel() > aNodeIndex,
                "Signed_Distance_Field::get_voxel_id() - "
                "Node index out of bounds, mValues numel: %zu , aNodeIndex %i",
                mValues.numel(),
                aNodeIndex );
        return mValues( aNodeIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Signed_Distance_Field::get_field_value(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        if ( mValues.numel() > 0 )
        {
            return this->get_field_value( aNodeIndex );
        }

        return this->compute_value( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Signed_Distance_Field::compute_value( const Matrix< DDRMat >& aCoordinates )
    {
        if ( not mObject )
        {
            mObject = std::make_unique< sdf::Object >( mObjectPath, mObjectOffset );

            // Find the groups
            const Vector< std::string >& tNames = mObject->get_group_names();
            mGroups.clear();
            for ( const std::string& iFace : mFaces )
            {
                const auto tFound = std::find( tNames.begin(), tNames.end(), iFace );
                if ( tFound == tNames.end() )
                {
                    std::string tList;
                    for ( const std::string& iName : tNames )
                    {
                        tList += ( tList.empty() ? "" : ", " ) + iName;
                    }
                    MORIS_ERROR( false,
                            "There is no group of facets %s in %s. It has %s.",
                            iFace.c_str(),
                            mObjectPath.c_str(),
                            tList.empty() ? "no named groups" : tList.c_str() );
                }
                mGroups.push_back( tFound - tNames.begin() );
            }
        }

        const real tDistance = mFaces.size() > 0
                                     ? mObject->compute_distance_to_groups( aCoordinates, mGroups )
                                     : mObject->compute_signed_distance( aCoordinates );
        const real tValue = tDistance + mShift;
        return mBand > 0.0 ? std::min( std::max( tValue, -mBand ), mBand ) : tValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >& Signed_Distance_Field::get_dfield_dadvs( uint aNodeIndex )
    {
        MORIS_ERROR( false, "get_dfield_dadvs function is not implemented for a signed distance field." );
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Signed_Distance_Field::evaluate_nodal_values()
    {
        mtk::Mesh* tMesh = mMeshPair.get_interpolation_mesh();

        // The generator only knows the signed distance to the whole object. These values are the same on all processors.
        if ( mFaces.size() > 0 or mBand > 0.0 )
        {
            mValues.set_size( tMesh->get_num_nodes(), 1 );
            for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
            {
                mValues( iNode ) = this->compute_value( tMesh->get_node_coordinate( iNode ) );
            }
            return;
        }

        sdf::SDF_Generator tSDFGenerator( mObjectPath, mObjectOffset, true );

        tSDFGenerator.calculate_sdf( tMesh, mValues );

        // from now on, the nodal values are used
        mObject.reset();

        for ( uint Ik = 0; Ik < mValues.numel(); Ik++ )
        {
            mValues( Ik ) = mValues( Ik ) + mShift;
        }

        //------------------------------------------------------
        // communicate owned to shared values
        uint tNumberOfNodes = mValues.n_rows();

        uint tCount = 0;
        // loop over all nodes and build owned map
        for ( uint tNodeIndex = 0; tNodeIndex < mValues.n_rows(); ++tNodeIndex )
        {
            // get node owner
            sint tNodeOwner = tMesh->get_entity_owner( tNodeIndex, mtk::EntityRank::NODE );

            // process only owned nodes
            if ( par_rank() == tNodeOwner )
            {
                tCount++;
            }
        }

        // set size nodal vectors
        Matrix< DDSMat > tOwnedNodeIDs( tCount, 1 );
        Matrix< DDSMat > tSharedNodeIDs( tNumberOfNodes, 1 );

        tCount = 0;
        // loop over all nodes and build owned map
        for ( uint tNodeIndex = 0; tNodeIndex < mValues.n_rows(); ++tNodeIndex )
        {
            // get node owner
            sint tNodeOwner = tMesh->get_entity_owner( tNodeIndex, mtk::EntityRank::NODE );

            // get node ID
            sint tNodeID = tMesh->get_glb_entity_id_from_entity_loc_index(
                    tNodeIndex,
                    mtk::EntityRank::NODE );

            tSharedNodeIDs( tNodeIndex ) = tNodeID;

            // process only owned nodes
            if ( par_rank() == tNodeOwner )
            {
                tOwnedNodeIDs( tCount++ ) = tNodeID;
            }
        }

        // create distributed vectors for node value computation
        sol::Matrix_Vector_Factory tDistributedFactory;

        sol::Dist_Map* tOwnedNodeMap  = tDistributedFactory.create_map( tOwnedNodeIDs );
        sol::Dist_Map* tSharedNodeMap = tDistributedFactory.create_map( tSharedNodeIDs );

        sol::Dist_Vector* tOwnedNodalValues  = tDistributedFactory.create_vector( tOwnedNodeMap, 1, false, true );
        sol::Dist_Vector* tSharedNodalValues = tDistributedFactory.create_vector( tSharedNodeMap, 1, false, true );

        tOwnedNodalValues->vec_put_scalar( 0.0 );
        tSharedNodalValues->vec_put_scalar( 0.0 );

        // loop over all nodes
        for ( uint tNodeIndex = 0; tNodeIndex < mValues.n_rows(); ++tNodeIndex )
        {
            // get node owner
            sint tNodeOwner = tMesh->get_entity_owner( tNodeIndex, mtk::EntityRank::NODE );

            // process only owned nodes
            if ( par_rank() == tNodeOwner )
            {
                // get node ID
                sint tNodeID = tMesh->get_glb_entity_id_from_entity_loc_index(
                        tNodeIndex,
                        mtk::EntityRank::NODE );

                // copy nodal value on distributed vector
                ( *tOwnedNodalValues )( tNodeID ) = mValues( tNodeIndex );
            }
        }

        // get values for shared and owned nodes
        tSharedNodalValues->import_local_to_global( *tOwnedNodalValues );

        // copy shared and own nodal values onto local nodal field
        for ( uint tNodeIndex = 0; tNodeIndex < mValues.n_rows(); ++tNodeIndex )
        {
            // get node ID
            sint tNodeID = tMesh->get_glb_entity_id_from_entity_loc_index(
                    tNodeIndex,
                    mtk::EntityRank::NODE );

            // extract nodal value
            real tValue = ( *tSharedNodalValues )( tNodeID );

            // apply nodal value to field
            mValues( tNodeIndex ) = tValue;
        }

        delete tOwnedNodalValues;
        delete tSharedNodalValues;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Signed_Distance_Field::reset_nodal_data( mtk::Interpolation_Mesh* aMesh )
    {
        // Create new mesh pair
        mMeshPair = mtk::Mesh_Pair( aMesh, nullptr );

        // Re-evaluate field values
        this->evaluate_nodal_values();
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
