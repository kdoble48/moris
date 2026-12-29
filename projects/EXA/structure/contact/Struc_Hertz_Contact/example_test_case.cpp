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
#include <cmath>
#include <map>
#include <string>
#include <utility>

#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"
#include "cl_Matrix.hpp"

using namespace moris;

//---------------------------------------------------------------

// read by the input file, defined by the test runner
extern uint gInterpolationOrder;
extern uint gCaseIndex;

//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] );

//---------------------------------------------------------------

namespace exa_struc_hertz_contact
{
    // must match the input file
    const real tYoungs            = 1000.0;
    const real tRadius            = 0.5;
    const real tFlatFace          = 0.5025;
    const real tNumCellsPerSide[] = { 40, 80, 160 };

    // sum of the pressures at one position and their number
    typedef std::map< real, std::pair< real, uint > > Pressure_Line;

    //---------------------------------------------------------------

    /**
     * pressure (negative vertical stress) along a horizontal line, averaged over the cells that share a node
     */
    Vector< std::pair< real, real > >
    get_pressure( mtk::Exodus_IO_Helper &aFile, const std::string &aField, real aHeight )
    {
        const uint tField = aFile.get_field_index_by_name( aField );

        Pressure_Line tLine;
        for ( uint iNode = 0; iNode < (uint)aFile.get_number_of_nodes(); iNode++ )
        {
            const Matrix< DDRMat > tPoint  = aFile.get_nodal_coordinate( iNode );
            const real             tStress = aFile.get_nodal_field_value( iNode, tField, 0 );

            // the field of one body is not a number on the nodes of the other
            if ( std::abs( tPoint( 1 ) - aHeight ) < 1.0e-7 && std::isfinite( tStress ) )
            {
                auto &[ tSum, tCount ] = tLine[ std::round( tPoint( 0 ) * 1.0e7 ) * 1.0e-7 ];
                tSum -= tStress;
                tCount++;
            }
        }

        Vector< std::pair< real, real > > tPressure;
        for ( const auto &[ tX, tValue ] : tLine )
        {
            tPressure.push_back( { tX, tValue.first / tValue.second } );
        }
        return tPressure;
    }

    //---------------------------------------------------------------

    /**
     * integral of a function of position and pressure along the line, with the trapezoidal rule
     */
    template< typename Function >
    real
    integrate( const Vector< std::pair< real, real > > &aLine, Function aFunction )
    {
        real tIntegral = 0.0;
        for ( uint iPoint = 1; iPoint < aLine.size(); iPoint++ )
        {
            const auto &[ tX0, tPressure0 ] = aLine( iPoint - 1 );
            const auto &[ tX1, tPressure1 ] = aLine( iPoint );
            tIntegral += 0.5 * ( tX1 - tX0 ) * ( aFunction( tX0, tPressure0 ) + aFunction( tX1, tPressure1 ) );
        }
        return tIntegral;
    }

    //---------------------------------------------------------------

    /**
     * compares the pressure on the flat body with the line contact of Hertz for the same force
     * (Johnson, Contact Mechanics, section 4.2)
     */
    void
    check_pressure()
    {
        const std::string     tFileName = "Struc_Hertz_Contact_Case_" + std::to_string( gCaseIndex ) + ".e-s.0000";
        mtk::Exodus_IO_Helper tFile( tFileName.c_str(), 0, false, false );

        const auto tFace   = get_pressure( tFile, "STRESSNodalBottomYY", tFlatFace );
        const auto tTop    = get_pressure( tFile, "STRESSNodalTopYY", 0.75 );
        const auto tBottom = get_pressure( tFile, "STRESSNodalBottomYY", 0.25 );

        // the contact and both bodies carry the same force
        const auto tPressureOnly = []( real, real aPressure ) { return aPressure; };
        const real tForce        = integrate( tFace, tPressureOnly );
        const real tForceTop     = integrate( tTop, tPressureOnly );
        const real tForceBottom  = integrate( tBottom, tPressureOnly );
        REQUIRE( tForce > 0.0 );
        CHECK( tForceTop == Approx( tForce ).epsilon( 1.0e-3 ) );
        CHECK( tForceBottom == Approx( tForce ).epsilon( 1.0e-3 ) );

        // two bodies of the same material, Poisson's ratio is zero
        const real tLoad         = integrate( tFace, []( real, real aPressure ) { return std::max( aPressure, 0.0 ); } );
        const real tPairModulus  = 0.5 * tYoungs;
        const real tHalfWidth    = 2.0 * std::sqrt( tLoad * tRadius / ( M_PI * tPairModulus ) );
        const real tPeakPressure = std::sqrt( tLoad * tPairModulus / ( M_PI * tRadius ) );

        Vector< std::pair< real, real > > tInside;
        for ( const auto &[ tX, tPressure ] : tFace )
        {
            if ( std::abs( tX - 0.5 ) < tHalfWidth )
            {
                tInside.push_back( { tX, tPressure } );
            }
        }

        const auto tHertz = [ & ]( real aX ) {
            return tPeakPressure * std::sqrt( 1.0 - std::pow( ( aX - 0.5 ) / tHalfWidth, 2 ) );
        };
        const real tDifference = integrate( tInside, [ & ]( real aX, real aPressure ) { return std::pow( aPressure - tHertz( aX ), 2 ); } );
        const real tReference  = integrate( tInside, [ & ]( real aX, real ) { return std::pow( tHertz( aX ), 2 ); } );
        const real tError      = std::sqrt( tDifference / tReference );
        const real tNumCells   = tHalfWidth * tNumCellsPerSide[ gCaseIndex % 3 ];

        MORIS_LOG_INFO( "Case %u: force %.4f (top body %.4f, bottom body %.4f), contact half width %.4f (%.2f cells), pressure differs from Hertz by %.4f",
                gCaseIndex,
                tForce,
                tForceTop,
                tForceBottom,
                tHalfWidth,
                tNumCells,
                tError );

        // the mesh places the edge of the contact to about a quarter of a cell
        CHECK( tError < 0.25 / tNumCells );
    }

    //---------------------------------------------------------------

    void
    run_case( uint aCaseIndex )
    {
#ifdef MORIS_HAVE_ARBORX
        MORIS_ERROR( par_size() == 1, "Contact not implemented for parallel computation yet" );

        gInterpolationOrder = 1;
        gCaseIndex          = aCaseIndex;

        int argc = 2;

        char  tString1[] = "";
        char  tString2[] = "./Struc_Hertz_Contact.so";
        char *argv[ 2 ]  = { tString1, tString2 };

        fn_WRK_Workflow_Main_Interface( argc, argv );

        check_pressure();
#else
        MORIS_LOG_INFO( "Struc_Hertz_Contact_%u: Example skipped as ArborX is not installed", aCaseIndex );
#endif
    }
}    // namespace exa_struc_hertz_contact

//---------------------------------------------------------------

// ArborX supports one workflow per process, so every case is its own test
#define HERTZ_CONTACT_TEST_CASE( INDEX )                                                     \
    TEST_CASE( "Struc_Hertz_Contact_" #INDEX,                                                \
            "[moris],[example],[structure],[contact],[EXA_Struc_Hertz_Contact_" #INDEX "]" ) \
    {                                                                                        \
        exa_struc_hertz_contact::run_case( INDEX );                                          \
    }

HERTZ_CONTACT_TEST_CASE( 0 )
HERTZ_CONTACT_TEST_CASE( 1 )
HERTZ_CONTACT_TEST_CASE( 2 )
HERTZ_CONTACT_TEST_CASE( 3 )
HERTZ_CONTACT_TEST_CASE( 4 )
HERTZ_CONTACT_TEST_CASE( 5 )
HERTZ_CONTACT_TEST_CASE( 6 )
HERTZ_CONTACT_TEST_CASE( 7 )
HERTZ_CONTACT_TEST_CASE( 8 )
