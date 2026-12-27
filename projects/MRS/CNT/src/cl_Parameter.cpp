/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Parameter.cpp
 *
 */

#include "cl_Parameter.hpp"

namespace moris
{
    //--------------------------------------------------------------------------------------------------------------

    Parameter::Parameter( const Vector< std::string >& aEnumStrings )
            : mEntryType( Entry_Type::SELECTION )
    {
        // Set default value without validation
        uint tValue = 0;
        mValue      = make_variant( tValue );

        // Create selection validator
        mValidator = new Enum_Validator( aEnumStrings );
    }

    //--------------------------------------------------------------------------------------------------------------

    Parameter::Parameter( const Parameter& aParameter )
            : mValue( aParameter.mValue )
            , mEntryType( aParameter.mEntryType )
            , mNumberOfEntries( aParameter.mNumberOfEntries )
            , mExternalValidator( aParameter.mExternalValidator )
    {
        if ( aParameter.mValidator )
        {
            mValidator = aParameter.mValidator->copy();
        }
        else
        {
            mValidator = nullptr;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Parameter& Parameter::operator=( Parameter aParameter )
    {
        std::swap( mValue, aParameter.mValue );
        std::swap( mEntryType, aParameter.mEntryType );
        std::swap( mNumberOfEntries, aParameter.mNumberOfEntries );
        std::swap( mValidator, aParameter.mValidator );
        std::swap( mNeedsLinking, aParameter.mNeedsLinking );
        std::swap( mExternalValidator, aParameter.mExternalValidator );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Parameter::set_value_from_text(
            const std::string& aParameterName,
            const std::string& aText,
            bool               aLockValue )
    {
        Variant tValue = mValue;
        if ( convert_string_to_variant( aText, tValue ) )
        {
            if ( const Design_Variable* tVariable = std::get_if< Design_Variable >( &tValue ) )
            {
                MORIS_ERROR( tVariable->get_lower_bound() <= tVariable->get_value() and tVariable->get_value() <= tVariable->get_upper_bound(),
                        "Parameter %s cannot be \"%s\". The order is lower bound, initial value, upper bound, and the initial value has to be within the bounds.",
                        aParameterName.c_str(),
                        aText.c_str() );
            }
            this->set_value( aParameterName, tValue, aLockValue );
            return;
        }

        // An enum is stored as a number, but its name also is a valid value
        const bool tIsEnum = mValidator and mValue.index() == variant_index< uint >() and mValidator->get_selection_names().size() > 0;
        if ( tIsEnum )
        {
            Variant tName = std::string();
            convert_string_to_variant( aText, tName );
            this->set_value( aParameterName, tName, aLockValue );
            return;
        }

        MORIS_ERROR( false,
                "Parameter %s cannot be read from \"%s\". Valid values are: %s.",
                aParameterName.c_str(),
                aText.c_str(),
                mValidator ? mValidator->get_validation_message().c_str() : "none, because it is locked" );
    }

    //--------------------------------------------------------------------------------------------------------------

    Parameter::~Parameter()
    {
        delete mValidator;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Variant& Parameter::get_value() const
    {
        return mValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string Parameter::get_string() const
    {
        return convert_variant_to_string( mValue );
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Parameter::index() const
    {
        return mValue.index();
    }

    //--------------------------------------------------------------------------------------------------------------

    Entry_Type Parameter::get_entry_type() const
    {
        return mEntryType;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Parameter::get_number_of_entries() const
    {
        return mNumberOfEntries;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Parameter::is_locked() const
    {
        return mValidator == nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Parameter::needs_linking() const
    {
        return mNeedsLinking;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< std::string >& Parameter::get_selection_names() const
    {
        return mValidator->get_selection_names();
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Variant > Parameter::get_range() const
    {
        return mValidator->get_range();
    }

    //--------------------------------------------------------------------------------------------------------------

    const External_Validator& Parameter::get_external_validator() const
    {
        return mExternalValidator;
    }

    //--------------------------------------------------------------------------------------------------------------

    template<>
    Parameter::Parameter(
            const char*         aString,
            Entry_Type          aExternalValidationType,
            std::string         aExternalParameterName,
            Module_Type aExternalParameterListType,
            uint                aExternalParameterListIndex )
            : Parameter( std::string( aString ),
                      aExternalValidationType,
                      std::move( aExternalParameterName ),
                      aExternalParameterListType,
                      aExternalParameterListIndex )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    template<>
    void Parameter::set_value(
            const std::string&  aParameterName,
            const char* const & aParameterValue,
            bool                aLockValue )
    {
        this->set_value( aParameterName,
                std::string( aParameterValue ),
                aLockValue );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Parameter::operator==( const Parameter& aOther )
    {
        return this->mValue == aOther.mValue;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris
