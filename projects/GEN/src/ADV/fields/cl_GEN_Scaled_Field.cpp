/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Scaled_Field.cpp
 *
 */

#include "cl_GEN_Scaled_Field.hpp"

#include <cmath>
#include <utility>

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    Scaled_Field::Scaled_Field(
            std::shared_ptr< Field > aField,
            const ADV&               aScalingFactor,
            std::string              aName )
            : Field( { aScalingFactor }, std::move( aName ) )
            , mField( std::move( aField ) )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    real Scaled_Field::get_field_value(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return mADVHandler.get_variable( 0 ) * mField->get_field_value( aNodeIndex, aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Scaled_Field::get_field_value(
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        return mADVHandler.get_variable( 0 ) * mField->get_field_value( aDerivedNode, aNodeManager );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::append_contributing_fields(
            const Derived_Node&                  aDerivedNode,
            const Node_Manager&                  aNodeManager,
            real                                 aWeight,
            Vector< std::pair< Field*, real > >& aContributions )
    {
        mField->append_contributing_fields( aDerivedNode, aNodeManager, aWeight * mADVHandler.get_variable( 0 ), aContributions );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Scaled_Field::interpolates_derived_node_values() const
    {
        return mField->interpolates_derived_node_values();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Scaled_Field::has_exact_derived_node_values() const
    {
        return mField->has_exact_derived_node_values();
    }

    //--------------------------------------------------------------------------------------------------------------

    real Scaled_Field::get_field_value_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        return mADVHandler.get_variable( 0 ) * mField->get_field_value_at_point( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >& Scaled_Field::get_dfield_dadvs(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        mSensitivities = mADVHandler.get_variable( 0 ) * mField->get_dfield_dadvs( aNodeIndex, aCoordinates );
        if ( Field::has_advs() )
        {
            append_weighted_row( { { mField->get_field_value( aNodeIndex, aCoordinates ) } }, 1.0, mSensitivities );
        }
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::get_dfield_dadvs(
            Matrix< DDRMat >&   aSensitivities,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        mField->get_dfield_dadvs( aSensitivities, aDerivedNode, aNodeManager );
        aSensitivities = aSensitivities * mADVHandler.get_variable( 0 );
        if ( Field::has_advs() )
        {
            append_weighted_row( { { mField->get_field_value( aDerivedNode, aNodeManager ) } }, 1.0, aSensitivities );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Scaled_Field::get_determining_adv_ids(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        Vector< sint > tDeterminingADVIDs = mField->get_determining_adv_ids( aNodeIndex, aCoordinates );
        if ( Field::has_advs() )
        {
            tDeterminingADVIDs.append( mADVHandler.get_determining_adv_ids() );
        }
        return tDeterminingADVIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::get_determining_adv_ids(
            Vector< sint >&     aDeterminingADVIDs,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        mField->get_determining_adv_ids( aDeterminingADVIDs, aDerivedNode, aNodeManager );
        if ( Field::has_advs() )
        {
            aDeterminingADVIDs.append( mADVHandler.get_determining_adv_ids() );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::get_dfield_dcoordinates(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        mField->get_dfield_dcoordinates( aNodeIndex, aCoordinates, aSensitivities );
        aSensitivities = aSensitivities * mADVHandler.get_variable( 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Scaled_Field::has_advs()
    {
        return Field::has_advs() or mField->has_advs();
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::set_advs( sol::Dist_Vector* aADVs )
    {
        Field::set_advs( aADVs );
        mField->set_advs( aADVs );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::import_advs( sol::Dist_Vector* aOwnedADVs )
    {
        Field::import_advs( aOwnedADVs );
        mField->import_advs( aOwnedADVs );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::update_dependencies( const Vector< std::shared_ptr< Field > >& aUpdatedFields )
    {
        for ( const auto& iField : aUpdatedFields )
        {
            if ( iField->get_name() == mField->get_name() )
            {
                mField = iField;
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< mtk::Field > Scaled_Field::get_mtk_field()
    {
        // Note: the assumption here is that the reference field being scaled will be used for remeshing/refinement, so this
        // field does not need an MTK field to be returned. This will eventually be a refinement interface object anyway.
        return nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Scaled_Field::get_num_faces() const
    {
        return mField->get_num_faces();
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< uint > Scaled_Field::get_active_faces(
            const Matrix< DDRMat >& aCoordinates,
            real                    aTolerance )
    {
        return mField->get_active_faces( aCoordinates, aTolerance / std::abs( mADVHandler.get_variable( 0 ) ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Scaled_Field::get_face_value(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        return mADVHandler.get_variable( 0 ) * mField->get_face_value( aFace, aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::append_face_dfield_dadvs(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        mField->append_face_dfield_dadvs( aFace, aCoordinates, aWeight * mADVHandler.get_variable( 0 ), aSensitivities );
        if ( Field::has_advs() )
        {
            append_weighted_row( { { mField->get_face_value( aFace, aCoordinates ) } }, aWeight, aSensitivities );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::append_face_adv_ids(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            Vector< sint >&         aDeterminingADVIDs )
    {
        mField->append_face_adv_ids( aFace, aCoordinates, aDeterminingADVIDs );
        if ( Field::has_advs() )
        {
            aDeterminingADVIDs.append( mADVHandler.get_determining_adv_ids() );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Scaled_Field::has_crease(
            uint aFirstFace,
            uint aSecondFace ) const
    {
        return mField->has_crease( aFirstFace, aSecondFace );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Scaled_Field::get_crease_value(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        // Scaling does not move the crease
        return mField->get_crease_value( aFirstFace, aSecondFace, aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::append_crease_dfield_dadvs(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        mField->append_crease_dfield_dadvs( aFirstFace, aSecondFace, aCoordinates, aWeight, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::append_crease_adv_ids(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates,
            Vector< sint >&         aDeterminingADVIDs )
    {
        mField->append_crease_adv_ids( aFirstFace, aSecondFace, aCoordinates, aDeterminingADVIDs );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Scaled_Field::append_creased_fields( Vector< std::pair< Field*, real > >& aCreasedFields )
    {
        // This field has the same creases as the one it scales, so it takes its place
        Vector< std::pair< Field*, real > > tCreasedFields;
        mField->append_creased_fields( tCreasedFields );
        for ( auto [ iField, iFactor ] : tCreasedFields )
        {
            if ( iField == mField.get() )
            {
                aCreasedFields.push_back( { this, 1.0 } );
            }
            else
            {
                aCreasedFields.push_back( { iField, iFactor * std::abs( mADVHandler.get_variable( 0 ) ) } );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
