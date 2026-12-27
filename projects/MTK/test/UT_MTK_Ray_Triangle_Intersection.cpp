/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_MTK_Ray_Triangle_Intersection.cpp
 *
 */

#include <cmath>

#include "catch.hpp"

#include "cl_MTK_Ray_Triangle_Intersection.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"

namespace moris::mtk
{
    TEST_CASE( "MTK Ray Triangle Intersection", "[MTK],[MTK_Ray_Triangle_Intersection]" )
    {
        // vertices of a triangle that is not aligned with the axes, as columns
        Matrix< DDRMat > const tVertices = { { 1.0, 4.0, 2.0 }, { 0.0, 1.0, 5.0 }, { 2.0, 3.0, 2.5 } };

        Matrix< DDRMat > tOrigin( 3, 1 );
        Matrix< DDRMat > tSpan( 3, 2 );
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            tOrigin( iDim )  = tVertices( iDim, 0 );
            tSpan( iDim, 0 ) = tVertices( iDim, 1 ) - tVertices( iDim, 0 );
            tSpan( iDim, 1 ) = tVertices( iDim, 2 ) - tVertices( iDim, 0 );
        }

        // point of the plane of the triangle for given coordinates of the TRI3 interpolation function
        auto tPoint = [ & ]( real aZeta0, real aZeta1 ) {
            Matrix< DDRMat > tX( 3, 1 );
            for ( uint iDim = 0; iDim < 3; iDim++ )
            {
                tX( iDim ) = aZeta0 * tVertices( iDim, 0 ) + aZeta1 * tVertices( iDim, 1 ) + ( 1.0 - aZeta0 - aZeta1 ) * tVertices( iDim, 2 );
            }
            return tX;
        };

        // unit direction of the rays
        Matrix< DDRMat > const tDirection = { { 2.0 / 7.0 }, { -3.0 / 7.0 }, { 6.0 / 7.0 } };

        // casts a ray that passes the given point after the given signed length
        auto tCast = [ & ]( Ray_Triangle_Intersection &aRay, Matrix< DDRMat > const &aTarget, real aLength ) {
            Matrix< DDRMat > tStart( 3, 1 );
            for ( uint iDim = 0; iDim < 3; iDim++ )
            {
                tStart( iDim ) = aTarget( iDim ) - aLength * tDirection( iDim );
            }
            aRay.set_target_origin( tOrigin );
            aRay.set_target_span( tSpan );
            aRay.set_ray_origin( tStart );
            aRay.set_ray_direction( tDirection );
            aRay.perform_raytracing();
        };

        SECTION( "hits inside, in both directions" )
        {
            for ( real const tLength : { 1.7, -0.4 } )
            {
                Ray_Triangle_Intersection tRay;
                tCast( tRay, tPoint( 0.2, 0.5 ), tLength );

                REQUIRE( tRay.has_intersection() );
                REQUIRE( std::abs( tRay.get_signed_ray_length() - tLength ) < 1.0e-12 );

                Matrix< DDRMat > const tParametric = tRay.get_intersection_parametric();
                REQUIRE( tParametric.n_rows() == 2 );
                REQUIRE( std::abs( tParametric( 0 ) - 0.2 ) < 1.0e-12 );
                REQUIRE( std::abs( tParametric( 1 ) - 0.5 ) < 1.0e-12 );

                Matrix< DDRMat > const tPhysical = tRay.get_intersection_physical();
                Matrix< DDRMat > const tExpected = tPoint( 0.2, 0.5 );
                for ( uint iDim = 0; iDim < 3; iDim++ )
                {
                    REQUIRE( std::abs( tPhysical( iDim ) - tExpected( iDim ) ) < 1.0e-12 );
                }
            }
        }

        SECTION( "vertices and edges belong to the triangle" )
        {
            Matrix< DDRMat > const tZetas = { { 1.0, 0.0, 0.0, 0.5, 0.0, 0.5 }, { 0.0, 1.0, 0.0, 0.5, 0.5, 0.0 } };
            for ( uint iPoint = 0; iPoint < tZetas.n_cols(); iPoint++ )
            {
                Ray_Triangle_Intersection tRay;
                tCast( tRay, tPoint( tZetas( 0, iPoint ), tZetas( 1, iPoint ) ), 0.3 );
                REQUIRE( tRay.has_intersection() );
            }
        }

        SECTION( "misses, and the tolerance" )
        {
            Ray_Triangle_Intersection tRay;
            tCast( tRay, tPoint( -0.0005, 0.5 ), 0.3 );
            REQUIRE_FALSE( tRay.has_intersection() );
            tCast( tRay, tPoint( 0.7, 0.4 ), 0.3 );
            REQUIRE_FALSE( tRay.has_intersection() );

            Ray_Triangle_Intersection tTolerantRay( 1.0e-3 );
            tCast( tTolerantRay, tPoint( -0.0005, 0.5 ), 0.3 );
            REQUIRE( tTolerantRay.has_intersection() );

            // a miss after a hit
            tCast( tTolerantRay, tPoint( -0.1, 0.5 ), 0.3 );
            REQUIRE_FALSE( tTolerantRay.has_intersection() );
        }

        SECTION( "parallel rays and triangles without area" )
        {
            Ray_Triangle_Intersection tRay;
            tRay.set_target_origin( tOrigin );
            tRay.set_target_span( tSpan );
            tRay.set_ray_origin( tPoint( 0.2, 0.2 ) );
            tRay.set_ray_direction( tSpan.get_column( 0 ) );
            tRay.perform_raytracing();
            REQUIRE_FALSE( tRay.has_intersection() );

            Matrix< DDRMat > const tFlat = { { 1.0, 2.0 }, { 0.0, 0.0 }, { 0.0, 0.0 } };
            tRay.set_target_span( tFlat );
            tRay.set_ray_direction( tDirection );
            tRay.perform_raytracing();
            REQUIRE_FALSE( tRay.has_intersection() );
        }
    }
}    // namespace moris::mtk
