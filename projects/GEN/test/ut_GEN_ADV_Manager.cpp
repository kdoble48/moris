/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_ADV_Manager.cpp
 *
 */

#include <catch.hpp>

#include "cl_GEN_ADV_Manager.hpp"

namespace moris::gen
{
    TEST_CASE( "ADV Manager: named design variables", "[gen], [adv_manager]" )
    {
        const Design_Variable tRadius( 1.0, 2.0, 3.0, "radius" );
        const Design_Variable tUnnamed( 0.0, 0.5, 1.0 );
        const Design_Variable tRadiusAgain( 1.0, 2.0, 3.0, "radius" );
        const Design_Variable tUnnamedEqual( 0.0, 0.5, 1.0 );
        const Design_Variable tWall( 1.0, 2.0, 3.0, "wall" );

        ADV_Manager tManager;
        tManager.register_parameter_ids( { tRadius.get_id(), tUnnamed.get_id(), tRadiusAgain.get_id(), tUnnamedEqual.get_id(), tWall.get_id() } );
        tManager.finalize_parameter_ids();

        // The same name gives the same ADV. Without a name, only copies of a design variable share an ADV.
        CHECK( tManager.create_adv( tRadius ).get_id() == 0 );
        CHECK( tManager.create_adv( tUnnamed ).get_id() == 1 );
        CHECK( tManager.create_adv( tRadiusAgain ).get_id() == 0 );
        CHECK( tManager.create_adv( Design_Variable( tUnnamed ) ).get_id() == 1 );
        CHECK( tManager.create_adv( tUnnamedEqual ).get_id() == 2 );
        CHECK( tManager.create_adv( tWall ).get_id() == 3 );
        CHECK( tManager.create_adv( Design_Variable( 4.0 ) ).get_id() == -1 );

        CHECK( tManager.mADVs.size() == 4 );
        REQUIRE( tManager.get_names().size() == 4 );
        CHECK( tManager.get_names()( 0 ) == "radius" );
        CHECK( tManager.get_names()( 1 ).empty() );
        CHECK( tManager.get_names()( 2 ).empty() );
        CHECK( tManager.get_names()( 3 ) == "wall" );

        // Different limits, or a name that cannot be written in a list
        CHECK_THROWS( tManager.create_adv( Design_Variable( 1.0, 2.0, 4.0, "radius" ) ) );
        CHECK_THROWS( tManager.create_adv( Design_Variable( 1.0, 2.5, 3.0, "radius" ) ) );
        CHECK_THROWS( tManager.create_adv( Design_Variable( 1.0, 2.0, 3.0, "a,b" ) ) );
    }
}    // namespace moris::gen
