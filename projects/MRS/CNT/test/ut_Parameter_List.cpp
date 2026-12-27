/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Param_List.cpp
 *
 */

#include <catch.hpp>

// MORIS project header files.
#include "cl_Parameter_List.hpp"    // CON/src

// ----------------------------------------------------------------------------

TEST_CASE(
        "moris::Param_List" )
{
    SECTION( "moris::Param_List.insert( aKey, aVal )" )
    {
        // test the ability to create maps of different types
        #include "containers/cl_param_list/cl_param_list_insert.inc"

        REQUIRE( list.get< moris::sint >( "max_its" )   == 1000 );
        REQUIRE( list.get< moris::real >( "step_size" ) == 0.01 );
        REQUIRE( list.get< bool        >( "is_true" )   == true );

        // test the ability to change values of different types
        #include "../../../snippets/containers/cl_param_list/cl_param_list_access.inc"

        REQUIRE( list.get< moris::sint >( "max_its" )   == 100   );
        REQUIRE( list.get< moris::real >( "step_size" ) == 0.05  );
        REQUIRE( list.get< bool        >( "is_true" )   == false );
    }

    SECTION( "A parameter that is inserted again is listed once" )
    {
        moris::Parameter_List tList( "List" );
        tList.insert( "name", "" );
        tList.insert( "kind", "a", { "a", "b" } );
        tList.insert( "name", "" );

        std::vector< std::string > tNames;
        for ( const auto& iParameter : tList )
        {
            tNames.push_back( iParameter.get_name() );
        }
        CHECK( tNames == std::vector< std::string >{ "name", "kind" } );
    }

    SECTION( "Lists of values are compared by their entries" )
    {
        CHECK( moris::Variant( moris::Vector< moris::uint >{ 1, 2 } ) == moris::Variant( moris::Vector< moris::uint >{ 1, 2 } ) );
        CHECK_FALSE( moris::Variant( moris::Vector< moris::uint >{ 1, 2 } ) == moris::Variant( moris::Vector< moris::uint >{ 1, 3 } ) );
        CHECK_FALSE( moris::Variant( moris::Vector< moris::real >{ 1.0 } ) == moris::Variant( moris::Vector< moris::real >{ 1.0, 1.0 } ) );
    }
}
