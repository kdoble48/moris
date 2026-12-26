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

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <sstream>

#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"
#include "cl_Matrix.hpp"

using namespace moris;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

namespace exa_struc_contact_large_rotation
{
    // must match the input file
    const real tPush          = 0.015;
    const real tAngles[ 3 ]   = { 0.0, M_PI / 3.0, 0.75 * M_PI };
    const real tHalfGapAtApex = 0.005;

    void
    check_results()
    {
        const std::string tFileName = "Struc_Contact_Large_Rotation.exo";

        // largest change of the deformation between the turned pair and the pair at 0 degrees
        real tLargestError = 0.0;

        // largest deformation on top of the push of the supports, to make sure that the bodies do touch
        real tLargestDeformation = 0.0;

        // displacements at 0 degrees
        Vector< real > tUX0;
        Vector< real > tUY0;

        for ( uint iStep = 0; iStep < 3; iStep++ )
        {
            mtk::Exodus_IO_Helper tExodus( tFileName.c_str(), iStep, false, false );

            const uint tNumNodes = tExodus.get_number_of_nodes();
            REQUIRE( tNumNodes > 0 );

            const uint tUXIndex = tExodus.get_field_index_by_name( "UX" );
            const uint tUYIndex = tExodus.get_field_index_by_name( "UY" );

            uint tNumChecked = 0;

            const real tCos = std::cos( tAngles[ iStep ] );
            const real tSin = std::sin( tAngles[ iStep ] );

            for ( uint iNode = 0; iNode < tNumNodes; iNode++ )
            {
                const Matrix< DDRMat > tX  = tExodus.get_nodal_coordinate( iNode );
                const real             tUX = tExodus.get_nodal_field_value( iNode, tUXIndex, iStep );
                const real             tUY = tExodus.get_nodal_field_value( iNode, tUYIndex, iStep );

                if ( iStep == 0 )
                {
                    tUX0.push_back( tUX );
                    tUY0.push_back( tUY );
                }

                // nodes that belong to none of the written sets have no displacement
                if ( !std::isfinite( tUX0( iNode ) ) || !std::isfinite( tUY0( iNode ) ) )
                {
                    continue;
                }

                tNumChecked++;

                REQUIRE( std::isfinite( tUX ) );
                REQUIRE( std::isfinite( tUY ) );

                if ( iStep == 0 )
                {
                    const real tBodyPush = tX( 1 ) > 0.0 ? -tPush : tPush;
                    tLargestDeformation  = std::max( tLargestDeformation, std::hypot( tUX, tUY - tBodyPush ) );
                }

                // turn the deformed position at 0 degrees
                const real tX0 = tX( 0 ) + tUX0( iNode );
                const real tY0 = tX( 1 ) + tUY0( iNode );

                tLargestError = std::max( tLargestError,
                        std::hypot( tX( 0 ) + tUX - ( tCos * tX0 - tSin * tY0 ), tX( 1 ) + tUY - ( tSin * tX0 + tCos * tY0 ) ) );
            }

            REQUIRE( 2 * tNumChecked > tNumNodes );
        }

        MORIS_LOG_INFO( "Largest deformation %12.5e, largest change of it by turning the pair %12.5e", tLargestDeformation, tLargestError );

        // without contact there would be no deformation; the apexes overlap by tPush - tHalfGapAtApex on each side
        REQUIRE( tLargestDeformation > 0.5 * ( tPush - tHalfGapAtApex ) );
        REQUIRE( tLargestError < 1.0e-6 * tLargestDeformation );
    }

    //---------------------------------------------------------------

    /**
     * checks the file with the points at which the contact is closed (contact_report_file)
     */
    void
    check_contact_report()
    {
        std::ifstream tFile( "Struc_Contact_Large_Rotation_Contact.csv" );
        REQUIRE( tFile.good() );

        std::string tLine;
        std::getline( tFile, tLine );
        REQUIRE( tLine == "time,phase,X,Y,x,y,nx,ny,pressure,gap,weight" );

        // X, Y, x, y, nx, ny, pressure, gap, weight of the points of every body, for every step
        std::map< std::string, std::map< std::string, Vector< std::array< real, 9 > > > > tPoints;

        while ( std::getline( tFile, tLine ) )
        {
            std::stringstream tStream( tLine );
            std::string       tTime;
            std::string       tPhase;
            std::getline( tStream, tTime, ',' );
            std::getline( tStream, tPhase, ',' );

            std::array< real, 9 > tPoint{};
            for ( real &tValue : tPoint )
            {
                std::string tEntry;
                REQUIRE( std::getline( tStream, tEntry, ',' ) );
                tValue = std::stod( tEntry );
            }
            tPoints[ tTime ][ tPhase ].push_back( tPoint );
        }

        REQUIRE( tPoints.size() == 3 );

        // force of the first step, on each body
        std::map< std::string, real > tFirstForce;

        for ( const auto &[ tTime, tBodies ] : tPoints )
        {
            REQUIRE( tBodies.size() == 2 );

            std::map< std::string, real > tForce;

            for ( const auto &[ tPhase, tBodyPoints ] : tBodies )
            {
                for ( const auto &tPoint : tBodyPoints )
                {
                    // contact is around the apexes, on the undeformed surfaces
                    REQUIRE( std::abs( tPoint[ 0 ] ) < 0.3 );
                    REQUIRE( std::abs( tPoint[ 1 ] ) < 0.05 );
                    REQUIRE( tPoint[ 6 ] > 0.0 );
                    REQUIRE( tPoint[ 8 ] > 0.0 );

                    tForce[ tPhase ] += tPoint[ 6 ] * tPoint[ 8 ];
                }

                // turning the pair changes neither the points nor the force
                REQUIRE( tBodyPoints.size() == tPoints.begin()->second.at( tPhase ).size() );
                tFirstForce.emplace( tPhase, tForce[ tPhase ] );
                REQUIRE( std::abs( tForce[ tPhase ] - tFirstForce[ tPhase ] ) < 1.0e-6 * tFirstForce[ tPhase ] );
            }

            // both bodies feel the same force
            const real tTop    = tForce.begin()->second;
            const real tBottom = tForce.rbegin()->second;
            REQUIRE( std::abs( tTop - tBottom ) < 0.01 * tTop );
        }
    }
}    // namespace exa_struc_contact_large_rotation

//---------------------------------------------------------------

TEST_CASE( "Struc_Contact_Large_Rotation",
        "[moris],[example],[structure],[contact],[EXA_Struc_Contact_Large_Rotation]" )
{
#ifdef MORIS_HAVE_ARBORX
    MORIS_ERROR( par_size() == 1, "Contact not implemented for parallel computation yet" );

    int argc = 2;

    char  tString1[] = "";
    char  tString2[] = "./Struc_Contact_Large_Rotation.so";
    char *argv[ 2 ]  = { tString1, tString2 };

    fn_WRK_Workflow_Main_Interface( argc, argv );

    exa_struc_contact_large_rotation::check_results();
    exa_struc_contact_large_rotation::check_contact_report();
#else
    MORIS_LOG_INFO( "Struc_Contact_Large_Rotation: Example skipped as ArborX is not installed" );
#endif
}
