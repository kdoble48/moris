/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Crease_Field.cpp
 *
 */

#include "cl_GEN_Crease_Field.hpp"
#include "cl_GEN_Derived_Node.hpp"

#include <algorithm>
#include <utility>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Crease_Field::Crease_Field(
            std::shared_ptr< Field > aOwner,
            Field*                   aField,
            uint                     aFirstFace,
            uint                     aSecondFace,
            real                     aSlopeRatio,
            real                     aIsocontour,
            std::string              aName )
            : Field( Vector< ADV >(), std::move( aName ) )
            , mOwner( std::move( aOwner ) )
            , mField( aField )
            , mFirstFace( aFirstFace )
            , mSecondFace( aSecondFace )
            , mSlopeRatio( aSlopeRatio )
            , mIsocontour( aIsocontour )
    {
        MORIS_ERROR( mField and mField->has_exact_derived_node_values(),
                "A GEN Crease_Field needs a field that is evaluated exactly at any point." );
        MORIS_ERROR( mField->has_crease( mFirstFace, mSecondFace ),
                "A GEN Crease_Field was created between faces %u and %u, which do not meet in an edge.",
                mFirstFace,
                mSecondFace );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Crease_Field::get_field_value(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return this->get_field_value_at_point( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Crease_Field::get_field_value(
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        return this->get_field_value_at_point( aDerivedNode.get_global_coordinates() );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Crease_Field::has_exact_derived_node_values() const
    {
        return true;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Crease_Field::get_field_value_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        if ( mSlopeRatio == 1.0 )
        {
            return mField->get_crease_value( mFirstFace, mSecondFace, aCoordinates );
        }
        return std::max( mSlopeRatio, 1.0 ) * ( mField->get_face_value( mFirstFace, aCoordinates ) - mIsocontour )
             - std::max( 1.0 / mSlopeRatio, 1.0 ) * ( mField->get_face_value( mSecondFace, aCoordinates ) - mIsocontour );
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >& Crease_Field::get_dfield_dadvs(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        mSensitivities.set_size( 1, 0 );
        if ( mSlopeRatio == 1.0 )
        {
            mField->append_crease_dfield_dadvs( mFirstFace, mSecondFace, aCoordinates, 1.0, mSensitivities );
        }
        else
        {
            mField->append_face_dfield_dadvs( mFirstFace, aCoordinates, std::max( mSlopeRatio, 1.0 ), mSensitivities );
            mField->append_face_dfield_dadvs( mSecondFace, aCoordinates, -std::max( 1.0 / mSlopeRatio, 1.0 ), mSensitivities );
        }
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Crease_Field::get_dfield_dadvs(
            Matrix< DDRMat >&   aSensitivities,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        aSensitivities = this->get_dfield_dadvs( 0, aDerivedNode.get_global_coordinates() );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Crease_Field::get_determining_adv_ids(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        Vector< sint > tDeterminingADVIDs;
        if ( mSlopeRatio == 1.0 )
        {
            mField->append_crease_adv_ids( mFirstFace, mSecondFace, aCoordinates, tDeterminingADVIDs );
        }
        else
        {
            mField->append_face_adv_ids( mFirstFace, aCoordinates, tDeterminingADVIDs );
            mField->append_face_adv_ids( mSecondFace, aCoordinates, tDeterminingADVIDs );
        }
        return tDeterminingADVIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Crease_Field::get_determining_adv_ids(
            Vector< sint >&     aDeterminingADVIDs,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        aDeterminingADVIDs = this->get_determining_adv_ids( 0, aDerivedNode.get_global_coordinates() );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Crease_Field::get_dfield_dcoordinates(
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

    bool Crease_Field::has_advs()
    {
        return mField->has_advs();
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< mtk::Field > Crease_Field::get_mtk_field()
    {
        return nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
