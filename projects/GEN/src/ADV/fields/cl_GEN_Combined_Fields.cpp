/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Combined_Fields.cpp
 *
 */

#include "cl_GEN_Combined_Fields.hpp"
#include "cl_MTK_Field_Discrete.hpp"

#include <algorithm>
#include <cmath>

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Combined_Fields::Combined_Fields(
            const Vector< std::shared_ptr< Field > >& aFields,
            bool                                      aUseMinimum,
            std::string                               aName,
            real                                      aBlendRadius )
            : Field( Vector< ADV >(), std::move( aName ) )
            , mFields( aFields )
            , mScale( 2 * aUseMinimum - 1 )
            , mBlendRadius( aBlendRadius )
    {
        MORIS_ERROR( mFields.size() > 0, "A GEN Combined_Fields must be created with at least one field." );
        MORIS_ERROR( std::isfinite( mBlendRadius ) and mBlendRadius >= 0.0,
                "The blend radius of a GEN Combined_Fields must be finite and non-negative, but %f was given.",
                mBlendRadius );
    }

    //--------------------------------------------------------------------------------------------------------------

    template< typename... Arguments >
    Combined_Fields::Blend Combined_Fields::blend( const Arguments&... aArguments )
    {
        Vector< real > tScaledValues;
        tScaledValues.reserve( mFields.size() );
        for ( const auto& iField : mFields )
        {
            tScaledValues.push_back( mScale * iField->get_field_value( aArguments... ) );
        }
        return this->blend_values( tScaledValues );
    }

    //--------------------------------------------------------------------------------------------------------------

    Combined_Fields::Blend Combined_Fields::blend_values( const Vector< real >& aScaledValues ) const
    {
        // Find the minimum. If there is a tie, the first field is used.
        uint tMinFieldIndex = std::min_element( aScaledValues.begin(), aScaledValues.end() ) - aScaledValues.begin();
        real tMin           = aScaledValues( tMinFieldIndex );

        // Without a blend, only the minimum field contributes
        if ( mBlendRadius == 0.0 )
        {
            return { tMin, { { tMinFieldIndex, 1.0 } } };
        }

        // Only fields closer to the minimum than the blend radius can contribute
        Vector< real > tGaps;
        for ( real iScaledValue : aScaledValues )
        {
            if ( iScaledValue - tMin < mBlendRadius )
            {
                tGaps.push_back( iScaledValue - tMin );
            }
        }

        // Sort, so that round-off does not depend on the order of the fields either
        std::sort( tGaps.begin(), tGaps.end() );

        // Find the level at which the weights ( level - gap ) / radius of all fields below that level add up to one
        real tLevel  = mBlendRadius;
        real tGapSum = 0.0;
        for ( uint iGapIndex = 0; iGapIndex < tGaps.size() and tGaps( iGapIndex ) < tLevel; iGapIndex++ )
        {
            tGapSum += tGaps( iGapIndex );
            tLevel = ( mBlendRadius + tGapSum ) / ( iGapIndex + 1 );
        }

        // Evaluate the blended minimum
        real tWeightedGaps   = 0.0;
        real tSquaredWeights = 0.0;
        for ( real iGap : tGaps )
        {
            real tWeight = std::max( ( tLevel - iGap ) / mBlendRadius, 0.0 );
            tWeightedGaps += tWeight * iGap;
            tSquaredWeights += tWeight * tWeight;
        }
        Blend tBlend = { tMin + tWeightedGaps + 0.5 * mBlendRadius * ( tSquaredWeights - 1.0 ), {} };

        // Collect contributing fields, in their original order
        for ( uint iFieldIndex = 0; iFieldIndex < mFields.size(); iFieldIndex++ )
        {
            real tWeight = ( tLevel - ( aScaledValues( iFieldIndex ) - tMin ) ) / mBlendRadius;
            if ( tWeight > 0.0 )
            {
                tBlend.mContributions.push_back( { iFieldIndex, tWeight } );
            }
        }
        return tBlend;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_weighted_sensitivities(
            Matrix< DDRMat >&       aJoinedSensitivities,
            const Matrix< DDRMat >& aFieldSensitivities,
            real                    aWeight )
    {
        uint tJoinedLength = aJoinedSensitivities.numel();
        aJoinedSensitivities.resize( 1, tJoinedLength + aFieldSensitivities.numel() );
        for ( uint iSensitivity = 0; iSensitivity < aFieldSensitivities.numel(); iSensitivity++ )
        {
            aJoinedSensitivities( tJoinedLength + iSensitivity ) = aWeight * aFieldSensitivities( iSensitivity );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    real Combined_Fields::get_field_value(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return mScale * this->blend( aNodeIndex, aCoordinates ).mScaledValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Combined_Fields::get_field_value(
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        return mScale * this->blend( aDerivedNode, aNodeManager ).mScaledValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_contributing_fields(
            const Derived_Node&                  aDerivedNode,
            const Node_Manager&                  aNodeManager,
            real                                 aWeight,
            Vector< std::pair< Field*, real > >& aContributions )
    {
        for ( const Contribution& iContribution : this->blend( aDerivedNode, aNodeManager ).mContributions )
        {
            mFields( iContribution.mFieldIndex )->append_contributing_fields( aDerivedNode, aNodeManager, aWeight * iContribution.mWeight, aContributions );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Combined_Fields::has_exact_derived_node_values() const
    {
        for ( const auto& iField : mFields )
        {
            if ( not iField->has_exact_derived_node_values() )
            {
                return false;
            }
        }
        return true;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Combined_Fields::can_bend_flat_interface()
    {
        return std::any_of( mFields.begin(), mFields.end(), []( const auto& aField ) { return aField->can_bend_flat_interface(); } );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Combined_Fields::interpolates_derived_node_values() const
    {
        return mFields.size() == 1 and mFields( 0 )->interpolates_derived_node_values();
    }

    //--------------------------------------------------------------------------------------------------------------

    real Combined_Fields::get_field_value_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        Vector< real > tScaledValues;
        tScaledValues.reserve( mFields.size() );
        for ( const auto& iField : mFields )
        {
            tScaledValues.push_back( mScale * iField->get_field_value_at_point( aCoordinates ) );
        }
        return mScale * this->blend_values( tScaledValues ).mScaledValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Matrix< DDRMat >& Combined_Fields::get_dfield_dadvs(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        // Find which fields contribute
        const Blend tBlend = this->blend( aNodeIndex, aCoordinates );

        // Only one field contributes, so its sensitivities can be returned directly
        if ( tBlend.mContributions.size() == 1 )
        {
            return mFields( tBlend.mContributions( 0 ).mFieldIndex )->get_dfield_dadvs( aNodeIndex, aCoordinates );
        }

        // Join weighted sensitivities, in the same order as the determining ADV IDs
        mSensitivities.set_size( 1, 0 );
        for ( const Contribution& iContribution : tBlend.mContributions )
        {
            append_weighted_sensitivities(
                    mSensitivities,
                    mFields( iContribution.mFieldIndex )->get_dfield_dadvs( aNodeIndex, aCoordinates ),
                    iContribution.mWeight );
        }
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::get_dfield_dadvs(
            Matrix< DDRMat >&   aSensitivities,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        // Find which fields contribute
        const Blend tBlend = this->blend( aDerivedNode, aNodeManager );

        // Only one field contributes, so it can fill the sensitivities directly
        if ( tBlend.mContributions.size() == 1 )
        {
            mFields( tBlend.mContributions( 0 ).mFieldIndex )->get_dfield_dadvs( aSensitivities, aDerivedNode, aNodeManager );
            return;
        }

        // Join weighted sensitivities, in the same order as the determining ADV IDs
        aSensitivities.set_size( 1, 0 );
        for ( const Contribution& iContribution : tBlend.mContributions )
        {
            // Fields may either assign or append to the given matrix, so each one starts with an empty matrix
            Matrix< DDRMat > tFieldSensitivities;
            mFields( iContribution.mFieldIndex )->get_dfield_dadvs( tFieldSensitivities, aDerivedNode, aNodeManager );
            append_weighted_sensitivities( aSensitivities, tFieldSensitivities, iContribution.mWeight );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Combined_Fields::get_determining_adv_ids(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        // Find which fields contribute
        const Blend tBlend = this->blend( aNodeIndex, aCoordinates );

        // Join their IDs. Repeated IDs are kept, since the sensitivities are repeated too.
        Vector< sint > tDeterminingADVIDs;
        for ( const Contribution& iContribution : tBlend.mContributions )
        {
            tDeterminingADVIDs.append( mFields( iContribution.mFieldIndex )->get_determining_adv_ids( aNodeIndex, aCoordinates ) );
        }
        return tDeterminingADVIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::get_determining_adv_ids(
            Vector< sint >&     aDeterminingADVIDs,
            const Derived_Node& aDerivedNode,
            const Node_Manager& aNodeManager )
    {
        // Find which fields contribute
        const Blend tBlend = this->blend( aDerivedNode, aNodeManager );

        // Only one field contributes, so it can fill the IDs directly
        if ( tBlend.mContributions.size() == 1 )
        {
            mFields( tBlend.mContributions( 0 ).mFieldIndex )->get_determining_adv_ids( aDeterminingADVIDs, aDerivedNode, aNodeManager );
            return;
        }

        // Join the IDs of all fields which contribute
        aDeterminingADVIDs.clear();
        for ( const Contribution& iContribution : tBlend.mContributions )
        {
            // Fields may either assign or append to the given vector, so each one starts with an empty vector
            Vector< sint > tFieldADVIDs;
            mFields( iContribution.mFieldIndex )->get_determining_adv_ids( tFieldADVIDs, aDerivedNode, aNodeManager );
            aDeterminingADVIDs.append( tFieldADVIDs );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Combined_Fields::get_dfield_dcoordinates(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities )
    {
        // Find which fields contribute
        const Blend tBlend = this->blend( aNodeIndex, aCoordinates );

        // Only one field contributes, so it can fill the sensitivities directly
        if ( tBlend.mContributions.size() == 1 )
        {
            mFields( tBlend.mContributions( 0 ).mFieldIndex )->get_dfield_dcoordinates( aNodeIndex, aCoordinates, aSensitivities );
            return;
        }

        // Add up weighted sensitivities; these are all with respect to the same coordinates
        Matrix< DDRMat > tFieldSensitivities( aSensitivities.n_rows(), aSensitivities.n_cols() );
        aSensitivities.fill( 0.0 );
        for ( const Contribution& iContribution : tBlend.mContributions )
        {
            mFields( iContribution.mFieldIndex )->get_dfield_dcoordinates( aNodeIndex, aCoordinates, tFieldSensitivities );
            for ( uint iCoordinate = 0; iCoordinate < aSensitivities.numel(); iCoordinate++ )
            {
                aSensitivities( iCoordinate ) += iContribution.mWeight * tFieldSensitivities( iCoordinate );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Combined_Fields::has_advs()
    {
        return std::any_of( mFields.begin(), mFields.end(), []( const auto& aField ) { return aField->has_advs(); } );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::set_advs( sol::Dist_Vector* aADVs )
    {
        for ( const auto& iField : mFields )
        {
            iField->set_advs( aADVs );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::import_advs( sol::Dist_Vector* aOwnedADVs )
    {
        for ( const auto& iField : mFields )
        {
            iField->import_advs( aOwnedADVs );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::update_dependencies( const Vector< std::shared_ptr< Field > >& aUpdatedFields )
    {
        for ( auto& iField : mFields )
        {
            for ( const auto& iUpdatedField : aUpdatedFields )
            {
                if ( iUpdatedField->get_name() == iField->get_name() )
                {
                    iField = iUpdatedField;
                    break;
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< mtk::Field > Combined_Fields::get_mtk_field()
    {
        // Trivial mesh pair, since it may or may not be needed
        mtk::Mesh_Pair tMeshPair( nullptr, nullptr );

        // Test if MTK field is needed
        bool tNeedMTKField = false;
        for ( const auto& iField : mFields )
        {
            // Get MTK field
            auto tMTKField = iField->get_mtk_field();

            // If field exists, we have at least one discrete field and need a full MTK field
            if ( tMTKField )
            {
                // Set that we need an MTK field
                tNeedMTKField = true;

                // Grab the relevant mesh pair
                tMeshPair = tMTKField->get_mesh_pair();

                // No use in testing the rest of the fields
                break;
            }
        }

        // Create MTK field if needed
        if ( tNeedMTKField )
        {
            return this->create_mtk_field( tMeshPair );
        }
        else
        {
            return nullptr;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Combined_Fields::get_num_faces() const
    {
        // A blend leaves no sharp edges between the input fields
        if ( mBlendRadius > 0.0 )
        {
            return 1;
        }

        uint tNumFaces = 0;
        for ( const auto& iField : mFields )
        {
            tNumFaces += iField->get_num_faces();
        }
        return tNumFaces;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::pair< uint, uint > Combined_Fields::locate_face( uint aFace ) const
    {
        uint tFieldIndex = 0;
        while ( aFace >= mFields( tFieldIndex )->get_num_faces() )
        {
            aFace -= mFields( tFieldIndex )->get_num_faces();
            tFieldIndex++;
        }
        return { tFieldIndex, aFace };
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Combined_Fields::get_active_face( const Matrix< DDRMat >& aCoordinates )
    {
        if ( mBlendRadius > 0.0 )
        {
            return 0;
        }

        // Find the minimum, using the first field if there is a tie, and count the faces before it
        uint tNumFaces  = 0;
        uint tFirstFace = 0;
        uint tMinField  = 0;
        real tMin       = MORIS_REAL_MAX;
        for ( uint iFieldIndex = 0; iFieldIndex < mFields.size(); iFieldIndex++ )
        {
            real tScaledValue = mScale * mFields( iFieldIndex )->get_field_value_at_point( aCoordinates );
            if ( tScaledValue < tMin )
            {
                tMin       = tScaledValue;
                tMinField  = iFieldIndex;
                tFirstFace = tNumFaces;
            }
            tNumFaces += mFields( iFieldIndex )->get_num_faces();
        }
        return tFirstFace + mFields( tMinField )->get_active_face( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Combined_Fields::get_face_value(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        if ( mBlendRadius > 0.0 )
        {
            return this->get_field_value_at_point( aCoordinates );
        }
        auto [ tFieldIndex, tFace ] = this->locate_face( aFace );
        return mFields( tFieldIndex )->get_face_value( tFace, aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_face_dfield_dadvs(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        if ( mBlendRadius > 0.0 )
        {
            Field::append_face_dfield_dadvs( aFace, aCoordinates, aWeight, aSensitivities );
            return;
        }
        auto [ tFieldIndex, tFace ] = this->locate_face( aFace );
        mFields( tFieldIndex )->append_face_dfield_dadvs( tFace, aCoordinates, aWeight, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_face_adv_ids(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            Vector< sint >&         aDeterminingADVIDs )
    {
        if ( mBlendRadius > 0.0 )
        {
            Field::append_face_adv_ids( aFace, aCoordinates, aDeterminingADVIDs );
            return;
        }
        auto [ tFieldIndex, tFace ] = this->locate_face( aFace );
        mFields( tFieldIndex )->append_face_adv_ids( tFace, aCoordinates, aDeterminingADVIDs );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Combined_Fields::has_crease(
            uint aFirstFace,
            uint aSecondFace ) const
    {
        auto [ tFirstFieldIndex, tFirstFace ]   = this->locate_face( aFirstFace );
        auto [ tSecondFieldIndex, tSecondFace ] = this->locate_face( aSecondFace );
        return tFirstFieldIndex != tSecondFieldIndex or mFields( tFirstFieldIndex )->has_crease( tFirstFace, tSecondFace );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Combined_Fields::get_crease_value(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates )
    {
        // An input field knows best how its own faces meet
        auto [ tFirstFieldIndex, tFirstFace ]   = this->locate_face( aFirstFace );
        auto [ tSecondFieldIndex, tSecondFace ] = this->locate_face( aSecondFace );
        if ( tFirstFieldIndex == tSecondFieldIndex )
        {
            return mFields( tFirstFieldIndex )->get_crease_value( tFirstFace, tSecondFace, aCoordinates );
        }
        return Field::get_crease_value( aFirstFace, aSecondFace, aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_crease_dfield_dadvs(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aWeight,
            Matrix< DDRMat >&       aSensitivities )
    {
        auto [ tFirstFieldIndex, tFirstFace ]   = this->locate_face( aFirstFace );
        auto [ tSecondFieldIndex, tSecondFace ] = this->locate_face( aSecondFace );
        if ( tFirstFieldIndex == tSecondFieldIndex )
        {
            mFields( tFirstFieldIndex )->append_crease_dfield_dadvs( tFirstFace, tSecondFace, aCoordinates, aWeight, aSensitivities );
            return;
        }
        Field::append_crease_dfield_dadvs( aFirstFace, aSecondFace, aCoordinates, aWeight, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_crease_adv_ids(
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCoordinates,
            Vector< sint >&         aDeterminingADVIDs )
    {
        auto [ tFirstFieldIndex, tFirstFace ]   = this->locate_face( aFirstFace );
        auto [ tSecondFieldIndex, tSecondFace ] = this->locate_face( aSecondFace );
        if ( tFirstFieldIndex == tSecondFieldIndex )
        {
            mFields( tFirstFieldIndex )->append_crease_adv_ids( tFirstFace, tSecondFace, aCoordinates, aDeterminingADVIDs );
            return;
        }
        Field::append_crease_adv_ids( aFirstFace, aSecondFace, aCoordinates, aDeterminingADVIDs );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Combined_Fields::append_creased_fields( Vector< Field* >& aCreasedFields )
    {
        // The faces of input fields are faces of this field too, unless they are part of a blend. A blend of input fields with
        // sharp edges is only smooth between the creases of those fields, so they have to be resolved first.
        for ( const auto& iField : mFields )
        {
            Vector< Field* > tInputFields;
            iField->append_creased_fields( tInputFields );
            for ( Field* iInputField : tInputFields )
            {
                if ( mBlendRadius > 0.0 or iInputField != iField.get() )
                {
                    aCreasedFields.push_back( iInputField );
                }
            }
        }
        if ( this->get_num_faces() > 1 )
        {
            aCreasedFields.push_back( this );
        }
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
