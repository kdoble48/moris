/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Surface_Mesh_Crease_Field.cpp
 *
 */

#include "cl_GEN_Surface_Mesh_Crease_Field.hpp"
#include "cl_GEN_Derived_Node.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Crease_Field::Surface_Mesh_Crease_Field(
            Vector< Sharp_Edge > aEdges,
            std::string          aName )
            : Field( Vector< ADV >(), std::move( aName ) )
            , mEdges( std::move( aEdges ) )
    {
        MORIS_ERROR( mEdges.size() > 0, "A GEN Surface_Mesh_Crease_Field must be created with at least one sharp edge." );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Surface_Mesh_Crease_Field::get_field_value(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return this->get_field_value_at_point( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Surface_Mesh_Crease_Field::get_field_value(
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        return this->get_field_value_at_point( aDerivedNode.get_global_coordinates() );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Surface_Mesh_Crease_Field::has_exact_derived_node_values() const
    {
        return true;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Surface_Mesh_Crease_Field::get_field_value_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        // Distance to each edge, and difference of the distances to the planes of both of its facets
        Vector< real > tDistances( mEdges.size() );
        Vector< real > tDifferences( mEdges.size(), 0.0 );
        real           tClosestDistance = MORIS_REAL_MAX;
        for ( uint iEdgeIndex = 0; iEdgeIndex < mEdges.size(); iEdgeIndex++ )
        {
            const Sharp_Edge& iEdge = mEdges( iEdgeIndex );

            // Vectors from the first end of the edge to the point and to the second end
            real tToPoint[ 3 ] = { 0.0, 0.0, 0.0 };
            real tAlong[ 3 ];
            real tProjection    = 0.0;
            real tSquaredLength = 0.0;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                if ( iDimension < aCoordinates.numel() )
                {
                    tToPoint[ iDimension ] = aCoordinates( iDimension ) - iEdge.mFirstPoint[ iDimension ];
                }
                tAlong[ iDimension ] = iEdge.mSecondPoint[ iDimension ] - iEdge.mFirstPoint[ iDimension ];
                tProjection += tToPoint[ iDimension ] * tAlong[ iDimension ];
                tSquaredLength += tAlong[ iDimension ] * tAlong[ iDimension ];
            }
            real tPosition = tSquaredLength > 0.0 ? std::clamp( tProjection / tSquaredLength, 0.0, 1.0 ) : 0.0;

            real tSquaredDistance = 0.0;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                real tToEdge = tToPoint[ iDimension ] - tPosition * tAlong[ iDimension ];
                tSquaredDistance += tToEdge * tToEdge;
                tDifferences( iEdgeIndex ) += ( iEdge.mFirstNormal[ iDimension ] - iEdge.mSecondNormal[ iDimension ] ) * tToPoint[ iDimension ];
            }
            tDistances( iEdgeIndex ) = std::sqrt( tSquaredDistance );
            tClosestDistance         = std::min( tClosestDistance, tDistances( iEdgeIndex ) );
        }

        // On an edge, only the edge itself counts. Away from it, blend with other edges that are almost as close, in proportion to the
        // distance. The value would jump otherwise where the closest edge changes, and the mesh cannot be cut reliably along a jump.
        const real tRelativeBlendDistance = 0.5;
        real       tWeightSum             = 0.0;
        real       tValue                 = 0.0;
        for ( uint iEdgeIndex = 0; iEdgeIndex < mEdges.size(); iEdgeIndex++ )
        {
            real tGap = tDistances( iEdgeIndex ) - tClosestDistance;
            if ( tGap <= tRelativeBlendDistance * tClosestDistance )
            {
                real tWeight = tClosestDistance > 0.0 ? 1.0 - tGap / ( tRelativeBlendDistance * tClosestDistance ) : 1.0;
                tWeightSum += tWeight;
                tValue += tWeight * tDifferences( iEdgeIndex );
            }
        }
        return tValue / tWeightSum;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >& Surface_Mesh_Crease_Field::get_dfield_dadvs(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        mSensitivities.set_size( 1, 0 );
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Crease_Field::get_dfield_dadvs(
            Matrix< DDRMat >&   aSensitivities,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        aSensitivities = this->get_dfield_dadvs( 0, aDerivedNode.get_global_coordinates() );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Crease_Field::get_dfield_dcoordinates(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        const real tStep = 1e-7;
        aSensitivities.set_size( 1, aCoordinates.numel() );
        for ( uint iDimension = 0; iDimension < aCoordinates.numel(); iDimension++ )
        {
            Matrix< DDRMat > tCoordinates = aCoordinates;
            tCoordinates( iDimension )    = aCoordinates( iDimension ) + tStep;
            real tUpperValue              = this->get_field_value_at_point( tCoordinates );
            tCoordinates( iDimension )    = aCoordinates( iDimension ) - tStep;
            aSensitivities( iDimension )  = 0.5 * ( tUpperValue - this->get_field_value_at_point( tCoordinates ) ) / tStep;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Surface_Mesh_Crease_Field::has_advs()
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< mtk::Field > Surface_Mesh_Crease_Field::get_mtk_field()
    {
        return nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
