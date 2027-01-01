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
#include <limits>
#include <string>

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

namespace exa_struc_contact_patch_test
{
    // must match the input file
    const real tYoungs      = 1000.0;
    const real tPenetration = 0.005;
    const real tInitialGap  = 0.001;
    const real tInterface   = 0.503;
    const real tCellSize    = 0.1;
    const uint tSlidingCase = 16;

    struct Stress_Range
    {
        real mMin   = std::numeric_limits< real >::max();
        real mMax   = std::numeric_limits< real >::lowest();
        real mSum   = 0.0;
        uint mCount = 0;

        void
        add( real aStress )
        {
            mMin = std::min( mMin, aStress );
            mMax = std::max( mMax, aStress );
            mSum += aStress;
            mCount++;
        }

        real
        mean() const
        {
            return mSum / mCount;
        }
    };

    //---------------------------------------------------------------

    /**
     * vertical stress at the nodes of one block, without the cells cut by the interface
     */
    Stress_Range
    get_stress( mtk::Exodus_IO_Helper &aFile, const std::string &aField, bool aIsTop )
    {
        const uint tField = aFile.get_field_index_by_name( aField );

        Stress_Range tRange;
        for ( uint iNode = 0; iNode < (uint)aFile.get_number_of_nodes(); iNode++ )
        {
            const real tHeight = aFile.get_nodal_coordinate( iNode )( 1 ) - tInterface;
            const real tStress = aFile.get_nodal_field_value( iNode, tField, 0 );

            // the field of one block is not a number on the nodes of the other
            if ( ( aIsTop ? tHeight : -tHeight ) > tCellSize && std::isfinite( tStress ) )
            {
                tRange.add( tStress );
            }
        }
        return tRange;
    }

    //---------------------------------------------------------------

    /**
     * Both blocks together are one bar of the height 1 - gap, shortened by the penetration. Poisson's ratio is zero,
     * so the stress is E * penetration / ( 1 - gap ) everywhere, for every contact method and penalty.
     */
    void
    check_stress()
    {
        const std::string     tFileName = "Struc_Contact_Patch_Test_Case_" + std::to_string( gCaseIndex ) + ".e-s.0000";
        mtk::Exodus_IO_Helper tFile( tFileName.c_str(), 0, false, false );

        const Stress_Range tTop    = get_stress( tFile, "STRESSNodalTopY", true );
        const Stress_Range tBottom = get_stress( tFile, "STRESSNodalBottomY", false );
        REQUIRE( tTop.mCount > 0 );
        REQUIRE( tBottom.mCount > 0 );

        const real tExact = -tYoungs * tPenetration / ( 1.0 - tInitialGap );

        MORIS_LOG_INFO( "Case %u, vertical stress: exact %.6f, top %.6f (%.6f to %.6f), bottom %.6f (%.6f to %.6f)",
                gCaseIndex,
                tExact,
                tTop.mean(),
                tTop.mMin,
                tTop.mMax,
                tBottom.mean(),
                tBottom.mMin,
                tBottom.mMax );

        CHECK( tTop.mean() == Approx( tBottom.mean() ).epsilon( 1.0e-5 ) );

        if ( gCaseIndex == tSlidingCase )
        {
            // the slid block overhangs, which changes the stress near the sides
            CHECK( tTop.mean() == Approx( tExact ).epsilon( 5.0e-3 ) );
        }
        else
        {
            for ( real tStress : { tTop.mMin, tTop.mMax, tBottom.mMin, tBottom.mMax } )
            {
                CHECK( tStress == Approx( tExact ).epsilon( 1.0e-5 ) );
            }
        }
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
        char  tString2[] = "./Struc_Contact_Patch_Test.so";
        char *argv[ 2 ]  = { tString1, tString2 };

        fn_WRK_Workflow_Main_Interface( argc, argv );

        check_stress();
#else
        MORIS_LOG_INFO( "Struc_Contact_Patch_Test_%u: Example skipped as ArborX is not installed", aCaseIndex );
#endif
    }
}    // namespace exa_struc_contact_patch_test

//---------------------------------------------------------------

// ArborX supports one workflow per process, so every case is its own test
#define CONTACT_PATCH_TEST_CASE( INDEX )                                                          \
    TEST_CASE( "Struc_Contact_Patch_Test_" #INDEX,                                                \
            "[moris],[example],[structure],[contact],[EXA_Struc_Contact_Patch_Test_" #INDEX "]" ) \
    {                                                                                             \
        exa_struc_contact_patch_test::run_case( INDEX );                                          \
    }

CONTACT_PATCH_TEST_CASE( 0 )
CONTACT_PATCH_TEST_CASE( 1 )
CONTACT_PATCH_TEST_CASE( 2 )
CONTACT_PATCH_TEST_CASE( 3 )
CONTACT_PATCH_TEST_CASE( 4 )
CONTACT_PATCH_TEST_CASE( 5 )
CONTACT_PATCH_TEST_CASE( 6 )
CONTACT_PATCH_TEST_CASE( 7 )
CONTACT_PATCH_TEST_CASE( 8 )
CONTACT_PATCH_TEST_CASE( 9 )
CONTACT_PATCH_TEST_CASE( 10 )
CONTACT_PATCH_TEST_CASE( 11 )
CONTACT_PATCH_TEST_CASE( 12 )
CONTACT_PATCH_TEST_CASE( 13 )
CONTACT_PATCH_TEST_CASE( 14 )
CONTACT_PATCH_TEST_CASE( 15 )
CONTACT_PATCH_TEST_CASE( 16 )
