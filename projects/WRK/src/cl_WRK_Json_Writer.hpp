/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Json_Writer.hpp
 *
 */

#pragma once

#include <ostream>
#include <string>
#include <vector>

#include "moris_typedefs.hpp"
#include "cl_Vector.hpp"

namespace moris::wrk
{
    /**
     * Writes JSON to a stream while keeping the type of every value.
     *
     * The Json object in IOS is a Boost property tree. It writes every number and boolean as a string and
     * an empty list as "", so it cannot be used for files whose readers rely on JSON types.
     */
    class Json_Writer
    {
      private:
        std::ostream& mStream;
        bool          mPretty;

        // Whether a value has already been written, for each open object or list
        std::vector< bool > mHasEntries;
        bool                mAfterKey = false;

      public:
        /**
         * Constructor
         *
         * @param aStream Stream to write to
         * @param aPretty Whether to use line breaks and indentation; if not, everything is written on one line
         */
        explicit Json_Writer( std::ostream& aStream, bool aPretty = false );

        Json_Writer& begin_object();
        Json_Writer& end_object();
        Json_Writer& begin_list();
        Json_Writer& end_list();

        /**
         * Writes the key of the next value in an object.
         *
         * @param aKey Key
         * @return This writer
         */
        Json_Writer& key( const std::string& aKey );

        // Writes a value. Real values that are not finite are written as null, as JSON has no notation for them.
        Json_Writer& value( const std::string& aValue );
        Json_Writer& value( const char* aValue );
        Json_Writer& value( bool aValue );
        Json_Writer& value( uint aValue );
        Json_Writer& value( sint aValue );
        Json_Writer& value( real aValue );

        /**
         * Writes a list of values.
         *
         * @tparam T Value type
         * @param aValues Values
         * @return This writer
         */
        template< typename T >
        Json_Writer& value( const Vector< T >& aValues )
        {
            this->begin_list();
            for ( const T& iValue : aValues )
            {
                this->value( iValue );
            }
            return this->end_list();
        }

        /**
         * Writes a key and its value.
         *
         * @tparam T Value type
         * @param aKey Key
         * @param aValue Value
         * @return This writer
         */
        template< typename T >
        Json_Writer& entry( const std::string& aKey, const T& aValue )
        {
            return this->key( aKey ).value( aValue );
        }

      private:
        /**
         * Writes the separator, line break, and indentation needed ahead of a key or a list value.
         */
        void prepare_entry();

        void open( char aBracket );
        void close( char aBracket );
        void write_line_break();
        void write_string( const std::string& aString );
    };
}    // namespace moris::wrk
