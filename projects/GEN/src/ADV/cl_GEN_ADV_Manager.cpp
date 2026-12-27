/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_ADV_Manager.cpp
 *
 */

#include "cl_GEN_ADV_Manager.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    ADV_Manager::ADV_Manager( uint aNumberOfADVs )
            : mParameterIDsFinalized( true )
    {
        mADVs.reserve( aNumberOfADVs );
        mLowerBounds.reserve( aNumberOfADVs );
        mUpperBounds.reserve( aNumberOfADVs );
    }

    //--------------------------------------------------------------------------------------------------------------

    void ADV_Manager::register_parameter_ids( const Vector< sint >& aParameterIDs )
    {
        // Check for finalization
        MORIS_ASSERT( not mParameterIDsFinalized, "The ADV manager cannot add additional parameter IDs after they have already been finalized." );

        // Loop over new parameter IDs
        for ( auto iParameterID : aParameterIDs )
        {
            // Add ID if it doesn't exist already
            auto tFindID = std::find( mParameterIDs.begin(), mParameterIDs.end(), iParameterID );
            if ( tFindID == mParameterIDs.end() )
            {
                mParameterIDs.push_back( iParameterID );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void ADV_Manager::finalize_parameter_ids()
    {
        // Check for finalization
        MORIS_ASSERT( not mParameterIDsFinalized, "The ADV manager can only finalize parameter IDs once." );

        // Reserve space
        mADVs.reserve( mParameterIDs.size() );
        mLowerBounds.reserve( mParameterIDs.size() );
        mUpperBounds.reserve( mParameterIDs.size() );

        // Reset parameter IDs for when ADVs are created
        mParameterIDs.clear();

        // Set flag
        mParameterIDsFinalized = true;
    }

    //--------------------------------------------------------------------------------------------------------------

    ADV ADV_Manager::create_adv( const Design_Variable& aDesignVariable )
    {
        // Check for finalization
        MORIS_ASSERT( mParameterIDsFinalized, "ADVs can only be created if the parameter IDs are finalized." );

        if ( aDesignVariable.is_constant() )
        {
            // Constant ADV
            return ADV( aDesignVariable.get_value() );
        }
        else
        {
            // Find ID in the list
            auto tFindID = std::find( mParameterIDs.begin(), mParameterIDs.end(), aDesignVariable.get_id() );
            uint tFindIndex = tFindID - mParameterIDs.begin();

            // Design variables with the same name are the same variable
            const std::string& tName = aDesignVariable.get_name();
            if ( tFindIndex >= mParameterIDs.size() and not tName.empty() )
            {
                MORIS_ERROR( tName.find( ',' ) == std::string::npos,
                        "The name of a design variable cannot contain a comma: '%s'.",
                        tName.c_str() );

                tFindIndex = std::find( mNames.begin(), mNames.end(), tName ) - mNames.begin();
                if ( tFindIndex < mNames.size() )
                {
                    MORIS_ERROR( mADVs( tFindIndex ) == aDesignVariable.get_value()
                                    and mLowerBounds( tFindIndex ) == aDesignVariable.get_lower_bound()
                                    and mUpperBounds( tFindIndex ) == aDesignVariable.get_upper_bound(),
                            "The design variable '%s' is used twice, first with the lower bound, initial value and upper bound "
                            "( %g, %g, %g ), and then with ( %g, %g, %g ). They need to be the same.",
                            tName.c_str(),
                            mLowerBounds( tFindIndex ),
                            mADVs( tFindIndex ),
                            mUpperBounds( tFindIndex ),
                            aDesignVariable.get_lower_bound(),
                            aDesignVariable.get_value(),
                            aDesignVariable.get_upper_bound() );
                }
            }

            // Determine what to do
            if ( tFindIndex >= mParameterIDs.size()  )
            {
                // New ADV
                mADVs.push_back( aDesignVariable.get_value() );
                mLowerBounds.push_back( aDesignVariable.get_lower_bound() );
                mUpperBounds.push_back( aDesignVariable.get_upper_bound() );

                // Set ID in its final place corresponding to the ADV vector
                mParameterIDs.push_back( aDesignVariable.get_id() );
                mNames.push_back( tName );

                // Return ADV
                return ADV( mADVs, mADVs.size() - 1 );
            }
            else
            {
                // ADV that has the same value as a previously added ADV
                return ADV( mADVs, tFindIndex );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< std::string >& ADV_Manager::get_names() const
    {
        return mNames;
    }

    //--------------------------------------------------------------------------------------------------------------
}
