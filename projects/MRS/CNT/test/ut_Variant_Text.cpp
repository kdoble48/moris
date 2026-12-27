/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_Variant_Text.cpp
 *
 * Values of parameters written as text and read again.
 */

#include <catch.hpp>

#include <string>

#include "cl_Design_Variable.hpp"
#include "cl_Parameter.hpp"
#include "cl_Variant.hpp"

namespace moris
{
    namespace
    {
        // Reads a value and writes it again
        template< typename T >
        std::string
        read_and_write( const std::string& aText )
        {
            Variant tValue = T();
            REQUIRE( convert_string_to_variant( aText, tValue ) );
            return convert_variant_to_string( tValue );
        }

        template< typename T >
        bool
        is_readable( const std::string& aText )
        {
            Variant tValue = T();
            return convert_string_to_variant( aText, tValue );
        }
    }    // namespace

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Parameter values as text", "[moris],[Parameter_List],[variant_text]" )
    {
        // Numbers keep all digits, with no more than they need
        for ( real tNumber : { 0.1, 1.0 / 3.0, 6.9e10, 1.0e-12, -2.5, MORIS_REAL_MAX } )
        {
            Variant tVariant = tNumber;
            Variant tRead    = 0.0;
            REQUIRE( convert_string_to_variant( convert_variant_to_string( tVariant ), tRead ) );
            CHECK( std::get< real >( tRead ) == tNumber );
        }
        CHECK( read_and_write< real >( " 0.1 " ) == "0.1" );

        CHECK( read_and_write< bool >( "True" ) == "1" );
        CHECK( read_and_write< uint >( "3" ) == "3" );
        CHECK( read_and_write< sint >( "-3" ) == "-3" );
        CHECK( read_and_write< std::string >( "\"a;b,c\"" ) == "\"a;b,c\"" );
        CHECK( read_and_write< std::string >( "a;b,c" ) == "\"a;b,c\"" );
        CHECK( read_and_write< std::string >( "PropE, YoungsModulus; PropNu,PoissonRatio" ) == "\"PropE,YoungsModulus;PropNu,PoissonRatio\"" );
        CHECK( read_and_write< Vector< uint > >( "{1, 2, 3}" ) == "{1, 2, 3}" );
        CHECK( read_and_write< Vector< real > >( "0.1,2" ) == "{0.1, 2}" );
        CHECK( read_and_write< Vector< std::string > >( "IQI1, IQI2" ) == "{IQI1, IQI2}" );
        CHECK( read_and_write< Vector< real > >( "{}" ) == "{}" );

        // The texts of a pair can have commas
        typedef std::pair< std::string, std::string > Pair;
        CHECK( read_and_write< Pair >( "./,results.exo" ) == "./ | results.exo" );
        CHECK( read_and_write< Pair >( "UX,UY;TEMP | Displacement,Temperature" ) == "UX,UY;TEMP | Displacement,Temperature" );
        CHECK( read_and_write< Pair >( "UX, UY; TEMP | Displacement" ) == "UX,UY;TEMP | Displacement" );
        CHECK( read_and_write< Pair >( "\"UX,UY | Displacement\"" ) == "UX,UY | Displacement" );
        CHECK( read_and_write< Pair >( "\"UX,UY\" | \"Displacement\"" ) == "UX,UY | Displacement" );
        CHECK( read_and_write< Pair >( "\"./\", \"results.exo\"" ) == "./ | results.exo" );
        CHECK( read_and_write< Pair >( "" ) == "" );

        // Constant and variable dimensions
        CHECK( read_and_write< Design_Variable >( "0.25" ) == "0.25" );
        CHECK( read_and_write< Design_Variable >( "0.1, 0.25, 0.5" ) == "{0.1, 0.25, 0.5}" );
        CHECK( read_and_write< Design_Variable >( "{0.1, 0.25, 0.5, hole_radius}" ) == "{0.1, 0.25, 0.5, hole_radius}" );

        // Half a value is none
        CHECK_FALSE( is_readable< real >( "1.0 mm" ) );
        CHECK_FALSE( is_readable< real >( "" ) );
        CHECK_FALSE( is_readable< uint >( "-1" ) );
        CHECK_FALSE( is_readable< sint >( "1.5" ) );
        CHECK_FALSE( is_readable< bool >( "yes" ) );
        CHECK_FALSE( is_readable< Vector< real > >( "{1, two}" ) );
        CHECK_FALSE( is_readable< Pair >( "UX,UY,UZ" ) );
        CHECK_FALSE( is_readable< Design_Variable >( "0.1, 0.5" ) );
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Parameters set from text", "[moris],[Parameter_List],[variant_text]" )
    {
        // Value with a valid range
        Parameter tCells( 1.0, 0.0, 10.0 );
        tCells.set_value_from_text( "cells", "2.5" );
        CHECK( tCells.get_value< real >() == 2.5 );

        // Not a number, and outside the valid range
        Parameter tOther( 1.0, 0.0, 10.0 );
        CHECK_THROWS( tOther.set_value_from_text( "cells", "two" ) );
        CHECK_THROWS( tOther.set_value_from_text( "cells", "11" ) );
    }
}    // namespace moris
