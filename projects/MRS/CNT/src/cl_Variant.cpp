/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Variant.cpp
 *
 */

#include "cl_Variant.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <sstream>
#include <type_traits>

#define BOOL 0
#define UINT 1
#define SINT 2
#define REAL 3
#define STRING 4
#define PAIR 5
#define VECTOR_UINT 6
#define VECTOR_SINT 7
#define VECTOR_REAL 8
#define VECTOR_STRING 9
#define DESIGN_VARIABLE 10

namespace moris
{
    //--------------------------------------------------------------------------------------------------------------

    Vector< Variant > split_variant( const Variant& aVariant )
    {
        Vector< Variant > tVectorOfVariants;
        switch ( aVariant.index() )
        {
            case VECTOR_UINT:
            {
                auto tVector = std::get< Vector< uint > >( aVariant );
                tVectorOfVariants.reserve( tVector.size() );
                for ( auto iElement : tVector )
                {
                    tVectorOfVariants.push_back( Variant( iElement ) );
                }
                break;
            }
            case VECTOR_SINT:
            {
                auto tVector = std::get< Vector< sint > >( aVariant );
                tVectorOfVariants.reserve( tVector.size() );
                for ( auto iElement : tVector )
                {
                    tVectorOfVariants.push_back( Variant( iElement ) );
                }
                break;
            }
            case VECTOR_REAL:
            {
                auto tVector = std::get< Vector< real > >( aVariant );
                tVectorOfVariants.reserve( tVector.size() );
                for ( auto iElement : tVector )
                {
                    tVectorOfVariants.push_back( Variant( iElement ) );
                }
                break;
            }
            case VECTOR_STRING:
            {
                auto tVector = std::get< Vector< std::string > >( aVariant );
                tVectorOfVariants.reserve( tVector.size() );
                for ( auto iElement : tVector )
                {
                    tVectorOfVariants.push_back( Variant( iElement ) );
                }
                break;
            }
            default:
            {
                tVectorOfVariants = { aVariant };
                break;
            }
        }

        // Return vector of variants
        return tVectorOfVariants;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint get_size( const Variant& aVariant )
    {
        switch ( aVariant.index() )
        {
            case VECTOR_UINT:
            {
                return std::get< Vector< uint > >( aVariant ).size();
            }
            case VECTOR_SINT:
            {
                return std::get< Vector< uint > >( aVariant ).size();
            }
            case VECTOR_REAL:
            {
                return std::get< Vector< real > >( aVariant ).size();
            }
            case VECTOR_STRING:
            {
                return std::get< Vector< std::string > >( aVariant ).size();
            }
            default:
            {
                return 1;
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    template< typename T >
    bool compare_values( const T& aLeft, const T& aRight )
    {
        return aLeft == aRight;
    }

    // Vector has no operator==, so that == would convert both sides to a Variant and call itself again
    template< typename T >
    bool compare_values( const Vector< T >& aLeft, const Vector< T >& aRight )
    {
        return aLeft.data() == aRight.data();
    }

    template< typename T >
    bool compare( const Variant& aLeft, const Variant& aRight )
    {
        return compare_values( std::get< T >( aLeft ), std::get< T >( aRight ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool operator==( const Variant& aLeft, const Variant& aRight )
    {
        // If variants have different indices, they are not equal
        if ( aLeft.index() not_eq aRight.index() )
        {
            return false;
        }

        // Determine equality based on type
        switch ( aLeft.index() )
        {
            case BOOL:
            {
                return compare< bool >( aLeft, aRight );
            }
            case UINT:
            {
                return compare< uint >( aLeft, aRight );
            }
            case SINT:
            {
                return compare< sint >( aLeft, aRight );
            }
            case REAL:
            {
                return compare< real >( aLeft, aRight );
            }
            case STRING:
            {
                return compare< std::string >( aLeft, aRight );
            }
            case PAIR:
            {
                return compare< std::pair< std::string, std::string > >( aLeft, aRight );
            }
            case VECTOR_UINT:
            {
                return compare< Vector< uint > >( aLeft, aRight );
            }
            case VECTOR_SINT:
            {
                return compare< Vector< sint > >( aLeft, aRight );
            }
            case VECTOR_REAL:
            {
                return compare< Vector< real > >( aLeft, aRight );
            }
            case VECTOR_STRING:
            {
                return compare< Vector< std::string > >( aLeft, aRight );
            }
            case DESIGN_VARIABLE:
            {
                return false;
            }
            default:
            {
                MORIS_ERROR( false, "Invalid variant index: %lu.", aLeft.index() );
                return false;
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Writes a number with as few digits as it takes to read the same number again.
     */
    static std::string real_to_string( real aValue )
    {
        for ( int iDigits = std::numeric_limits< real >::digits10; iDigits < std::numeric_limits< real >::max_digits10; iDigits++ )
        {
            std::ostringstream tStream;
            tStream << std::setprecision( iDigits ) << aValue;
            if ( std::strtod( tStream.str().c_str(), nullptr ) == aValue )
            {
                return tStream.str();
            }
        }
        std::ostringstream tStream;
        tStream << std::setprecision( std::numeric_limits< real >::max_digits10 ) << aValue;
        return tStream.str();
    }

    //--------------------------------------------------------------------------------------------------------------

    template< typename T >
    void vector_variant_to_string( std::stringstream& aStringStream, Variant aVariant )
    {
        aStringStream << "{";
        Vector< T > tVector = std::get< Vector< T > >( aVariant );
        std::string tDelimiter;
        for ( const auto& iVectorElement : tVector )
        {
            aStringStream << tDelimiter;
            if constexpr ( std::is_same_v< T, real > )
            {
                aStringStream << real_to_string( iVectorElement );
            }
            else
            {
                aStringStream << iVectorElement;
            }
            tDelimiter = ", ";
        }
        aStringStream << "}";
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string convert_variant_to_string( Variant aVariant )
    {
        std::stringstream tStringStream;

        switch ( aVariant.index() )
        {
            case BOOL:
            {
                tStringStream << std::get< bool >( aVariant );
                break;
            }
            case UINT:
            {
                tStringStream << std::get< uint >( aVariant );
                break;
            }
            case SINT:
            {
                tStringStream << std::get< sint >( aVariant );
                break;
            }
            case REAL:
            {
                tStringStream << real_to_string( std::get< real >( aVariant ) );
                break;
            }
            case STRING:
            {
                tStringStream << "\"" << std::get< std::string >( aVariant ) << "\"";
                break;
            }
            case PAIR:
            {
                std::pair< std::string, std::string > tPair = std::get< std::pair< std::string, std::string > >( aVariant );
                if ( !tPair.first.empty() or !tPair.second.empty() )
                {
                    // Both parts can hold commas
                    tStringStream << tPair.first << " | " << tPair.second;
                }
                break;
            }
            case VECTOR_UINT:
            {
                vector_variant_to_string< uint >( tStringStream, aVariant );
                break;
            }
            case VECTOR_SINT:
            {
                vector_variant_to_string< sint >( tStringStream, aVariant );
                break;
            }
            case VECTOR_REAL:
            {
                vector_variant_to_string< real >( tStringStream, aVariant );
                break;
            }
            case VECTOR_STRING:
            {
                vector_variant_to_string< std::string >( tStringStream, aVariant );
                break;
            }
            case DESIGN_VARIABLE:
            {
                Design_Variable tDesignVariable = std::get< Design_Variable >( aVariant );
                if ( tDesignVariable.is_constant() )
                {
                    tStringStream << real_to_string( tDesignVariable.get_value() );
                }
                else
                {
                    tStringStream << "{" << real_to_string( tDesignVariable.get_lower_bound() )
                                  << ", " << real_to_string( tDesignVariable.get_value() )
                                  << ", " << real_to_string( tDesignVariable.get_upper_bound() );
                    if ( !tDesignVariable.get_name().empty() )
                    {
                        tStringStream << ", " << tDesignVariable.get_name();
                    }
                    tStringStream << "}";
                }
                break;
            }
            default:
            {
                MORIS_ERROR( false, "Invalid variant index: %lu.", aVariant.index() );
            }
        }

        return tStringStream.str();
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Removes white space around a text, and one pair of the given characters around what is left.
     */
    static std::string strip( const std::string& aText, char aOpening, char aClosing )
    {
        const std::string tWhiteSpace = " \t\r\n";
        const size_t      tFirst      = aText.find_first_not_of( tWhiteSpace );
        if ( tFirst == std::string::npos )
        {
            return "";
        }
        const std::string tText = aText.substr( tFirst, aText.find_last_not_of( tWhiteSpace ) - tFirst + 1 );
        if ( tText.size() > 1 and tText.front() == aOpening and tText.back() == aClosing )
        {
            return strip( tText.substr( 1, tText.size() - 2 ), '\0', '\0' );
        }
        return tText;
    }

    //--------------------------------------------------------------------------------------------------------------

    static bool convert_string( const std::string& aText, bool& aValue )
    {
        std::string tText = strip( aText, '"', '"' );
        std::transform( tText.begin(), tText.end(), tText.begin(), []( unsigned char aCharacter ) { return std::tolower( aCharacter ); } );
        aValue = tText == "1" or tText == "true";
        return aValue or tText == "0" or tText == "false";
    }

    static bool convert_string( const std::string& aText, real& aValue )
    {
        const std::string tText = strip( aText, '"', '"' );
        char*             tEnd  = nullptr;
        aValue                  = std::strtod( tText.c_str(), &tEnd );
        return !tText.empty() and *tEnd == '\0';
    }

    static bool convert_string( const std::string& aText, sint& aValue )
    {
        const std::string tText = strip( aText, '"', '"' );
        char*             tEnd  = nullptr;
        errno                   = 0;
        const long tNumber      = std::strtol( tText.c_str(), &tEnd, 10 );
        aValue                  = static_cast< sint >( tNumber );
        return !tText.empty() and *tEnd == '\0' and errno == 0 and static_cast< long >( aValue ) == tNumber;
    }

    static bool convert_string( const std::string& aText, uint& aValue )
    {
        const std::string tText = strip( aText, '"', '"' );
        char*             tEnd  = nullptr;
        errno                   = 0;
        const unsigned long tNumber = std::strtoul( tText.c_str(), &tEnd, 10 );
        aValue                      = static_cast< uint >( tNumber );
        return !tText.empty() and tText.front() != '-' and *tEnd == '\0' and errno == 0 and static_cast< unsigned long >( aValue ) == tNumber;
    }

    static bool convert_string( const std::string& aText, std::string& aValue )
    {
        aValue = strip( aText, '"', '"' );
        return true;
    }

    template< typename T >
    static bool convert_string( const std::string& aText, Vector< T >& aValue )
    {
        aValue.clear();
        const std::string tText = strip( aText, '{', '}' );
        if ( tText.empty() )
        {
            return true;
        }
        std::istringstream tStream( tText + "," );
        std::string        tElement;
        while ( std::getline( tStream, tElement, ',' ) )
        {
            T tValue;
            if ( !convert_string( tElement, tValue ) )
            {
                return false;
            }
            aValue.push_back( tValue );
        }
        return true;
    }

    static bool convert_string( const std::string& aText, std::pair< std::string, std::string >& aValue )
    {
        // Quotes are either around both parts together or around each part
        std::string tText = strip( aText, '{', '}' );
        if ( std::count( tText.begin(), tText.end(), '"' ) == 2 )
        {
            tText = strip( tText, '"', '"' );
        }
        aValue = {};

        // A comma separates the parts only if there is no other
        size_t tSeparator = tText.find( '|' );
        if ( tSeparator == std::string::npos and std::count( tText.begin(), tText.end(), ',' ) == 1 )
        {
            tSeparator = tText.find( ',' );
        }
        if ( tSeparator == std::string::npos )
        {
            return tText.empty();
        }
        aValue = { strip( tText.substr( 0, tSeparator ), '"', '"' ), strip( tText.substr( tSeparator + 1 ), '"', '"' ) };
        return true;
    }

    static bool convert_string( const std::string& aText, Design_Variable& aValue )
    {
        // One number is a constant
        real tConstant;
        if ( convert_string( strip( aText, '{', '}' ), tConstant ) )
        {
            aValue = Design_Variable( tConstant );
            return true;
        }

        // Lower bound, initial value, upper bound and, optionally, a name
        Vector< std::string > tEntries;
        convert_string( aText, tEntries );
        real tLower, tInitial, tUpper;
        if ( ( tEntries.size() != 3 and tEntries.size() != 4 )
                or !convert_string( tEntries( 0 ), tLower )
                or !convert_string( tEntries( 1 ), tInitial )
                or !convert_string( tEntries( 2 ), tUpper ) )
        {
            return false;
        }
        aValue = Design_Variable( tLower, tInitial, tUpper, tEntries.size() == 4 ? tEntries( 3 ) : "" );
        return true;
    }

    //--------------------------------------------------------------------------------------------------------------

    template< typename T >
    static bool convert_string_to_variant( const std::string& aText, Variant& aVariant )
    {
        T tValue = std::get< T >( aVariant );
        if ( !convert_string( aText, tValue ) )
        {
            return false;
        }
        aVariant = tValue;
        return true;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool convert_string_to_variant( const std::string& aText, Variant& aVariant )
    {
        switch ( aVariant.index() )
        {
            case BOOL:
                return convert_string_to_variant< bool >( aText, aVariant );
            case UINT:
                return convert_string_to_variant< uint >( aText, aVariant );
            case SINT:
                return convert_string_to_variant< sint >( aText, aVariant );
            case REAL:
                return convert_string_to_variant< real >( aText, aVariant );
            case STRING:
            {
                // spaces around the entries of a list are removed, as for a value set in the code
                std::string tText;
                bool        tIsConverted = convert_string( aText, tText );
                if ( tIsConverted )
                {
                    aVariant = make_variant( tText );
                }
                return tIsConverted;
            }
            case PAIR:
            {
                std::pair< std::string, std::string > tPair;
                bool                                  tIsConverted = convert_string( aText, tPair );
                if ( tIsConverted )
                {
                    aVariant = make_variant( tPair );
                }
                return tIsConverted;
            }
            case VECTOR_UINT:
                return convert_string_to_variant< Vector< uint > >( aText, aVariant );
            case VECTOR_SINT:
                return convert_string_to_variant< Vector< sint > >( aText, aVariant );
            case VECTOR_REAL:
                return convert_string_to_variant< Vector< real > >( aText, aVariant );
            case VECTOR_STRING:
                return convert_string_to_variant< Vector< std::string > >( aText, aVariant );
            case DESIGN_VARIABLE:
                return convert_string_to_variant< Design_Variable >( aText, aVariant );
            default:
                MORIS_ERROR( false, "Invalid variant index: %lu.", aVariant.index() );
                return false;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    template<>
    Variant make_variant( std::string aParameterValue )
    {
        // remove whitespaces from string
        split_trim_string( aParameterValue, ",;" );
        return aParameterValue;
    }

    //--------------------------------------------------------------------------------------------------------------

    template<>
    Variant make_variant( std::pair< std::string, std::string > aParameterValue )
    {
        // extract elements of pair
        std::string tFirst  = aParameterValue.first;
        std::string tSecond = aParameterValue.second;

        // trim off leading and trailing whitespaces
        split_trim_string( tFirst, ",;" );
        split_trim_string( tSecond, ",;" );

        // Return new pair
        return std::make_pair( tFirst, tSecond );
    }

    //--------------------------------------------------------------------------------------------------------------

    template<>
    Variant make_variant( const char* aParameterValue )
    {
        // Convert to a string
        std::string tString( aParameterValue );
        return make_variant( tString );
    }

    //--------------------------------------------------------------------------------------------------------------

    template<>
    Variant make_variant( Vector< const char* > aParameterValue )
    {
        // Convert to a vector of strings
        Vector< std::string > tStringVector;
        tStringVector.reserve( aParameterValue.size() );
        for ( auto iChar : aParameterValue )
        {
            tStringVector.push_back( iChar );
        }
        return make_variant( tStringVector );
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris
