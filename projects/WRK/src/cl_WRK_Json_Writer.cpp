/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Json_Writer.cpp
 *
 */

#include "cl_WRK_Json_Writer.hpp"

#include <charconv>
#include <cmath>

namespace moris::wrk
{
    //--------------------------------------------------------------------------------------------------------------

    Json_Writer::Json_Writer( std::ostream& aStream, bool aPretty )
            : mStream( aStream )
            , mPretty( aPretty )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::begin_object()
    {
        this->open( '{' );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::end_object()
    {
        this->close( '}' );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::begin_list()
    {
        this->open( '[' );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::end_list()
    {
        this->close( ']' );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::key( const std::string& aKey )
    {
        this->prepare_entry();
        this->write_string( aKey );
        mStream << ( mPretty ? ": " : ":" );
        mAfterKey = true;
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::value( const std::string& aValue )
    {
        this->prepare_entry();
        this->write_string( aValue );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::value( const char* aValue )
    {
        return this->value( std::string( aValue ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::value( bool aValue )
    {
        this->prepare_entry();
        mStream << ( aValue ? "true" : "false" );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::value( uint aValue )
    {
        this->prepare_entry();
        mStream << std::to_string( aValue );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::value( sint aValue )
    {
        this->prepare_entry();
        mStream << std::to_string( aValue );
        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Json_Writer& Json_Writer::value( real aValue )
    {
        this->prepare_entry();

        if ( std::isfinite( aValue ) )
        {
            // shortest notation that reads back as the same number
            char                 tBuffer[ 32 ];
            std::to_chars_result tResult = std::to_chars( tBuffer, tBuffer + sizeof( tBuffer ), aValue );
            std::string          tNumber( tBuffer, tResult.ptr );

            // keep whole numbers recognizable as reals
            if ( tNumber.find_first_of( ".e" ) == std::string::npos )
            {
                tNumber += ".0";
            }
            mStream << tNumber;
        }
        else
        {
            mStream << "null";
        }

        return *this;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Json_Writer::prepare_entry()
    {
        // the value of a key follows directly
        if ( mAfterKey )
        {
            mAfterKey = false;
            return;
        }

        if ( !mHasEntries.empty() )
        {
            if ( mHasEntries.back() )
            {
                mStream << ',';
            }
            mHasEntries.back() = true;
            this->write_line_break();
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Json_Writer::open( char aBracket )
    {
        this->prepare_entry();
        mStream << aBracket;
        mHasEntries.push_back( false );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Json_Writer::close( char aBracket )
    {
        bool tHasEntries = mHasEntries.back();
        mHasEntries.pop_back();
        if ( tHasEntries )
        {
            this->write_line_break();
        }
        mStream << aBracket;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Json_Writer::write_line_break()
    {
        if ( mPretty )
        {
            mStream << '\n'
                    << std::string( mHasEntries.size(), ' ' );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Json_Writer::write_string( const std::string& aString )
    {
        static const char tHexDigits[] = "0123456789abcdef";

        mStream << '"';
        for ( char iCharacter : aString )
        {
            switch ( iCharacter )
            {
                case '"':
                    mStream << "\\\"";
                    break;
                case '\\':
                    mStream << "\\\\";
                    break;
                case '\n':
                    mStream << "\\n";
                    break;
                case '\t':
                    mStream << "\\t";
                    break;
                default:
                    if ( static_cast< unsigned char >( iCharacter ) < 0x20 )
                    {
                        mStream << "\\u00" << tHexDigits[ iCharacter >> 4 ] << tHexDigits[ iCharacter & 0xf ];
                    }
                    else
                    {
                        mStream << iCharacter;
                    }
            }
        }
        mStream << '"';
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
