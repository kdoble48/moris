/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_MTK_Facet_Area_Vector.cpp
 *
 */

#include <catch.hpp>

#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "cl_MTK_Ray_Triangle_Intersection.hpp"
#include "fn_MTK_Facet_Area_Vector.hpp"

using namespace moris;
using namespace moris::mtk;

TEST_CASE( "MTK Facet Area Vector", "[MTK],[MTK_Facet_Area_Vector]" )
{
    SECTION( "line of length 5" )
    {
        // from ( 1, 1 ) to ( 4, 5 ), one column for each vertex
        Matrix< DDRMat > const tVector = facet_area_vector( { { 1.0, 4.0 }, { 1.0, 5.0 } } );
        Matrix< DDRMat > const tNormal = unit_vector_or_zero( tVector );

        CHECK( norm( tVector ) == Approx( 5.0 ) );
        CHECK( tNormal( 0 ) == Approx( 0.8 ) );
        CHECK( tNormal( 1 ) == Approx( -0.6 ) );
    }

    SECTION( "triangle of area 3 in the plane z = 1" )
    {
        Matrix< DDRMat > const tVector = facet_area_vector( { { 0.0, 2.0, 0.0 }, { 0.0, 0.0, 3.0 }, { 1.0, 1.0, 1.0 } } );
        Matrix< DDRMat > const tNormal = unit_vector_or_zero( tVector );

        CHECK( norm( tVector ) == Approx( 3.0 ) );
        CHECK( tNormal( 0 ) == Approx( 0.0 ) );
        CHECK( tNormal( 1 ) == Approx( 0.0 ) );
        CHECK( tNormal( 2 ) == Approx( 1.0 ) );
    }

    SECTION( "a line without length has a zero normal, and a ray from it hits nothing" )
    {
        Matrix< DDRMat > const tNormal = unit_vector_or_zero( facet_area_vector( { { 0.5, 0.5 }, { 0.0, 0.0 } } ) );
        REQUIRE( tNormal.numel() == 2 );
        CHECK( norm( tNormal ) == 0.0 );

        Ray_Line_Intersection tRay( 2 );
        tRay.set_ray_origin( { { 0.5 }, { 0.0 } } );
        tRay.set_ray_direction( tNormal );
        tRay.set_target_origin( { { 0.0 }, { 1.0 } } );
        tRay.set_target_span( { { 1.0 }, { 0.0 } } );
        tRay.perform_raytracing();
        CHECK_FALSE( tRay.has_intersection() );
    }

    SECTION( "a triangle that collapsed to a line has a zero normal, and a ray from it hits nothing" )
    {
        Matrix< DDRMat > const tNormal = unit_vector_or_zero( facet_area_vector( { { 0.0, 1.0, 2.0 }, { 0.0, 0.0, 0.0 }, { 0.0, 0.0, 0.0 } } ) );
        REQUIRE( tNormal.numel() == 3 );
        CHECK( norm( tNormal ) == 0.0 );

        Ray_Triangle_Intersection tRay;
        tRay.set_ray_origin( { { 0.2 }, { 0.2 }, { 0.0 } } );
        tRay.set_ray_direction( tNormal );
        tRay.set_target_origin( { { 0.0 }, { 0.0 }, { 1.0 } } );
        tRay.set_target_span( { { 1.0, 0.0 }, { 0.0, 1.0 }, { 0.0, 0.0 } } );
        tRay.perform_raytracing();
        CHECK_FALSE( tRay.has_intersection() );
    }
}
