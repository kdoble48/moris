/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 */

#include <catch.hpp>

#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "moris_typedefs.hpp"

using namespace moris;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

namespace exa_struc_contact_spheres_3d
{
    // must match the input file
    const real tYoungs  = 206000.0;
    const real tPoisson = 0.3;
    const real tRadius  = 200.0;

    /**
     * compares the points at which the contact is closed (contact_report_file) with the theory of Hertz
     */
    void
    check_contact_report()
    {
        std::ifstream tFile( "Struc_Contact_Spheres_3D_Contact.csv" );
        REQUIRE( tFile.good() );

        std::string tLine;
        std::getline( tFile, tLine );
        REQUIRE( tLine == "time,phase,X,Y,Z,x,y,z,nx,ny,nz,pressure,gap,weight" );

        // distance from the axis, pressure and weight of the points of each body
        std::map< std::string, std::vector< std::array< real, 3 > > > tPoints;

        while ( std::getline( tFile, tLine ) )
        {
            std::stringstream tStream( tLine );
            std::string       tTime;
            std::string       tPhase;
            std::getline( tStream, tTime, ',' );
            std::getline( tStream, tPhase, ',' );

            // X, Y, Z, x, y, z, nx, ny, nz, pressure, gap, weight
            std::array< real, 12 > tPoint{};
            for ( real &tValue : tPoint )
            {
                std::string tEntry;
                REQUIRE( std::getline( tStream, tEntry, ',' ) );
                tValue = std::stod( tEntry );
            }

            REQUIRE( tPoint[ 9 ] > 0.0 );
            REQUIRE( tPoint[ 11 ] > 0.0 );

            tPoints[ tPhase ].push_back( { std::hypot( tPoint[ 0 ], tPoint[ 1 ] ), tPoint[ 9 ], tPoint[ 11 ] } );
        }

        REQUIRE( tPoints.size() == 2 );

        // modulus and radius that describe the pair in the theory of Hertz
        const real tPairModulus = 0.5 * tYoungs / ( 1.0 - tPoisson * tPoisson );
        const real tPairRadius  = 0.5 * tRadius;

        Vector< real > tForces;

        for ( const auto &[ tPhase, tBodyPoints ] : tPoints )
        {
            // the model is one quarter of the pair
            real tForce = 0.0;
            real tArea  = 0.0;
            for ( const auto &[ tDistance, tPressure, tWeight ] : tBodyPoints )
            {
                tForce += 4.0 * tPressure * tWeight;
                tArea += 4.0 * tWeight;
            }
            tForces.push_back( tForce );

            const real tHertzContactRadius = std::cbrt( 0.75 * tForce * tPairRadius / tPairModulus );
            const real tHertzPeakPressure  = 1.5 * tForce / ( M_PI * tHertzContactRadius * tHertzContactRadius );
            const real tContactRadius      = std::sqrt( tArea / M_PI );

            // mean pressure in the inner half of the contact radius
            real tInnerForce      = 0.0;
            real tInnerHertzForce = 0.0;
            for ( const auto &[ tDistance, tPressure, tWeight ] : tBodyPoints )
            {
                const real tRatio = tDistance / tHertzContactRadius;
                if ( tRatio < 0.5 )
                {
                    tInnerForce += tPressure * tWeight;
                    tInnerHertzForce += tHertzPeakPressure * std::sqrt( 1.0 - tRatio * tRatio ) * tWeight;
                }
            }

            MORIS_LOG_INFO( "%s: force %.1f N, contact radius %.3f mm (Hertz %.3f mm), pressure in the middle %.3f of Hertz",
                    tPhase.c_str(),
                    tForce,
                    tContactRadius,
                    tHertzContactRadius,
                    tInnerForce / tInnerHertzForce );

            REQUIRE( std::abs( tContactRadius / tHertzContactRadius - 1.0 ) < 0.05 );
            REQUIRE( std::abs( tInnerForce / tInnerHertzForce - 1.0 ) < 0.06 );
        }

        // both bodies feel the same force
        REQUIRE( std::abs( tForces( 0 ) - tForces( 1 ) ) < 1.0e-3 * tForces( 0 ) );
    }
}    // namespace exa_struc_contact_spheres_3d

//---------------------------------------------------------------

TEST_CASE( "Struc_Contact_Spheres_3D",
        "[moris],[example],[structure],[contact],[EXA_Struc_Contact_Spheres_3D]" )
{
#ifdef MORIS_HAVE_ARBORX
    MORIS_ERROR( par_size() == 1, "Contact not implemented for parallel computation yet" );

    int argc = 2;

    char  tString1[] = "";
    char  tString2[] = "./Struc_Contact_Spheres_3D.so";
    char *argv[ 2 ]  = { tString1, tString2 };

    fn_WRK_Workflow_Main_Interface( argc, argv );

    exa_struc_contact_spheres_3d::check_contact_report();
#else
    MORIS_LOG_INFO( "Struc_Contact_Spheres_3D: Example skipped as ArborX is not installed" );
#endif
}
