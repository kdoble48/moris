/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * example_test_case.cpp
 *
 * LevelSet_CAD_Design: a design with crisp CAD edges (one exact level set per CAD face) and a free boundary smoothed by the
 * filter of its B-spline coefficients. Cases 0 and 2 are each their own TEST_CASE and ctest process (tags
 * [EXA_LevelSet_CAD_Design_<0,2>]); case 2 also carries [EXA_LevelSet_CAD_Design], the tag of the gallery's showcase run.
 *
 * Case 0 (filter): sensitivity sweep
 *   - analytic dObjective/dADV and dConstraint/dADV agree with central finite differences for every ADV
 *     (relative to the largest analytic entry); the constraint at the initial design matches a reference value.
 * Case 2 (filter): 60 MMA iterations, min strain energy s.t. volume <= 50 %
 *   - the final design meets the volume limit and is stiffer than the initial design;
 *   - in the initial and the final design, a mesh vertex lies on both corners of the load block.
 * Case 1 (case 2 without the filter) is for comparison only and has no test: its ragged boundary can crash the cut in XTK.
 */

#include <catch.hpp>
#include <iomanip>

#include "cl_Logger.hpp"    // MRS/IOS/src
#include "HDF5_Tools.hpp"
#include "fn_norm.hpp"
#include "cl_MTK_Exodus_IO_Helper.hpp"    // MTK/src
#include <fstream>
#include <cstdio>
#include <cmath>
#include <algorithm>

#include "EXA_Globals.hpp"    // shared deck-visible globals (dlopen ABI; see doc/internal/EXA_RUNNER_RFC.md)

using namespace moris;

//---------------------------------------------------------------

// defined at global scope in WRK - must be declared outside the example namespace
int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

//---------------------------------------------------------------

namespace exa_levelset_cad_design
{
    // reference volume constraint, V / V_max - 1, of the initial design of case 0
    static const real tReferenceConstraint = 0.5268136309;

    // CAD dimensions of the deck
    static const real tBlockX     = 1.8287;
    static const real tBlockHalf  = 0.2613;
    static const real tPipeRadius = 0.1313;
    static const real tMaxVolume  = 0.5 * ( 2.0 - M_PI * tPipeRadius * tPipeRadius );

    //---------------------------------------------------------------

    // output file stem of a case (the deck's output_name())
    static std::string
    output_name( uint aCaseIndex )
    {
        return "levelset_cad_design_" + std::to_string( aCaseIndex );
    }

    //---------------------------------------------------------------

    static void
    check_results( uint aCaseIndex )
    {
        Matrix< DDRMat > tObjective;
        Matrix< DDRMat > tConstraint;
        Matrix< DDRMat > tObjectiveAnalytic;
        Matrix< DDRMat > tConstraintAnalytic;
        Matrix< DDRMat > tObjectiveFD;
        Matrix< DDRMat > tConstraintFD;

        hid_t  tFileID = open_hdf5_file( output_name( aCaseIndex ) + ".hdf5" );
        herr_t tStatus = 0;
        load_matrix_from_hdf5_file( tFileID, "objectives eval_1-1", tObjective, tStatus );
        load_matrix_from_hdf5_file( tFileID, "constraints eval_1-1", tConstraint, tStatus );
        load_matrix_from_hdf5_file( tFileID, "objective_gradients eval_1-1 analytical", tObjectiveAnalytic, tStatus );
        load_matrix_from_hdf5_file( tFileID, "constraint_gradients eval_1-1 analytical", tConstraintAnalytic, tStatus );
        load_matrix_from_hdf5_file( tFileID, "objective_gradients eval_1-1 epsilon_1-1 fd_central", tObjectiveFD, tStatus );
        load_matrix_from_hdf5_file( tFileID, "constraint_gradients eval_1-1 epsilon_1-1 fd_central", tConstraintFD, tStatus );
        close_hdf5_file( tFileID );

        if ( gPrintReferenceValues )
        {
            std::cout << "LevelSet_CAD_Design case " << aCaseIndex << ": objective " << std::scientific << std::setprecision( 15 )
                      << tObjective( 0 ) << ", constraint " << tConstraint( 0 ) << '\n';
        }

        // criteria at the initial design
        CHECK( tObjective( 0 ) == Approx( 1.0 ) );    // normalized by itself
        CHECK( tConstraint( 0 ) == Approx( tReferenceConstraint ).epsilon( 1e-6 ) );

        // gradients: every ADV, compared to the largest analytic entry of the criterion
        REQUIRE( tObjectiveAnalytic.numel() == tObjectiveFD.numel() );
        REQUIRE( tConstraintAnalytic.numel() == tConstraintFD.numel() );
        REQUIRE( tObjectiveAnalytic.numel() > 0 );

        real tObjectiveScale  = std::max( norm( tObjectiveAnalytic ) / std::sqrt( (real)tObjectiveAnalytic.numel() ), MORIS_REAL_EPS );
        real tConstraintScale = std::max( norm( tConstraintAnalytic ) / std::sqrt( (real)tConstraintAnalytic.numel() ), MORIS_REAL_EPS );
        for ( uint iADV = 0; iADV < tObjectiveAnalytic.numel(); iADV++ )
        {
            tObjectiveScale  = std::max( tObjectiveScale, std::abs( tObjectiveAnalytic( iADV ) ) );
            tConstraintScale = std::max( tConstraintScale, std::abs( tConstraintAnalytic( iADV ) ) );
        }

        real tMaxObjectiveError  = 0.0;
        real tMaxConstraintError = 0.0;
        uint tNumNonzero         = 0;
        for ( uint iADV = 0; iADV < tObjectiveAnalytic.numel(); iADV++ )
        {
            real tObjectiveError  = std::abs( tObjectiveAnalytic( iADV ) - tObjectiveFD( iADV ) ) / tObjectiveScale;
            real tConstraintError = std::abs( tConstraintAnalytic( iADV ) - tConstraintFD( iADV ) ) / tConstraintScale;
            tMaxObjectiveError    = std::max( tMaxObjectiveError, tObjectiveError );
            tMaxConstraintError   = std::max( tMaxConstraintError, tConstraintError );
            tNumNonzero += std::abs( tConstraintAnalytic( iADV ) ) > 1e-12 ? 1 : 0;
            CHECK( tObjectiveError < 1e-5 );
            CHECK( tConstraintError < 1e-5 );
        }
        MORIS_LOG_INFO(
                "LevelSet_CAD_Design case %u: %u ADVs, %u with a nonzero volume gradient; max |analytic - FD| / max|analytic|: "
                "objective %.2e, constraint %.2e",
                aCaseIndex,
                (uint)tObjectiveAnalytic.numel(),
                tNumNonzero,
                tMaxObjectiveError,
                tMaxConstraintError );
    }

    //---------------------------------------------------------------

    // VIS writes one file per evaluation: levelset_cad_design_<case>.exo.e-s.0000, .0001, ...
    static std::string
    exodus_step_file(
            uint aCaseIndex,
            uint aStep )
    {
        char tSuffix[ 16 ];
        std::snprintf( tSuffix, sizeof( tSuffix ), "%04u", aStep );
        return output_name( aCaseIndex ) + ".exo.e-s." + std::string( tSuffix );
    }

    // strain energy and volume of one evaluation
    static std::pair< real, real >
    read_criteria( moris::mtk::Exodus_IO_Helper& aExoIO )
    {
        std::pair< real, real > tCriteria( 0.0, 0.0 );
        for ( uint iGlobal = 0; iGlobal < 2; iGlobal++ )
        {
            std::string tName                                                = aExoIO.get_global_variable_name( iGlobal );
            ( tName == "StrainEnergy" ? tCriteria.first : tCriteria.second ) = aExoIO.get_global_variable( iGlobal, 0 );
        }
        return tCriteria;
    }

    // the crisp edges of a design: distance of the closest mesh vertex to each corner of the load block
    static void
    check_cad_edges( moris::mtk::Exodus_IO_Helper& aExoIO )
    {
        real tCornerDistance[ 2 ] = { MORIS_REAL_MAX, MORIS_REAL_MAX };
        for ( int iVertex = 0; iVertex < aExoIO.get_number_of_nodes(); iVertex++ )
        {
            Matrix< DDRMat > tCoordinates = aExoIO.get_nodal_coordinate( iVertex );
            real             tX           = tCoordinates( 0 );
            real             tY           = tCoordinates( 1 );
            for ( uint iCorner = 0; iCorner < 2; iCorner++ )
            {
                real tCornerY              = 0.5 + ( iCorner == 0 ? -tBlockHalf : tBlockHalf );
                tCornerDistance[ iCorner ] = std::min( tCornerDistance[ iCorner ], std::hypot( tX - tBlockX, tY - tCornerY ) );
            }
        }

        CHECK( tCornerDistance[ 0 ] < 1e-10 );
        CHECK( tCornerDistance[ 1 ] < 1e-10 );
    }

    static void
    check_optimization_results( uint aCaseIndex )
    {
        // the last evaluation's file holds the final design (MMA accepts its last trial)
        uint tLastStep = 1;
        while ( std::ifstream( exodus_step_file( aCaseIndex, tLastStep + 1 ) ).good() )
        {
            tLastStep++;
        }
        REQUIRE( tLastStep > 50 );

        moris::mtk::Exodus_IO_Helper tInitialExoIO( exodus_step_file( aCaseIndex, 1 ).c_str(), 0, true, false );
        moris::mtk::Exodus_IO_Helper tFinalExoIO( exodus_step_file( aCaseIndex, tLastStep ).c_str(), 0, true, false );

        std::pair< real, real > tInitial = read_criteria( tInitialExoIO );
        std::pair< real, real > tFinal   = read_criteria( tFinalExoIO );

        MORIS_LOG_INFO( "LevelSet_CAD_Design case %u: %u evaluations; strain energy %.6e to %.6e, volume %.6e (limit %.6e)",
                aCaseIndex,
                tLastStep,
                tInitial.first,
                tFinal.first,
                tFinal.second,
                tMaxVolume );

        // the path of an optimization depends on compiler and solver, so its end is checked with bounds, not reference values
        CHECK( tFinal.second <= tMaxVolume * ( 1.0 + 5e-3 ) );
        CHECK( tFinal.first < 0.8 * tInitial.first );

        check_cad_edges( tInitialExoIO );
        check_cad_edges( tFinalExoIO );
    }

    //---------------------------------------------------------------

    static void
    run_case( uint aCaseIndex )
    {
        gCaseIndex = aCaseIndex;

        if ( par_rank() == 0 )
        {
            std::string tRemove = "rm -f " + output_name( aCaseIndex ) + ".hdf5 " + output_name( aCaseIndex ) + ".exo* ADV_Alg_0_Iter_*.hdf5";
            MORIS_ERROR( std::system( tRemove.c_str() ) == 0,
                    "LevelSet_CAD_Design: removing the output of an earlier run failed" );
        }

        int   argc       = 2;
        char  tString1[] = "";
        char  tString2[] = "LevelSet_CAD_Design.so";
        char* argv[ 2 ]  = { tString1, tString2 };

        if ( par_size() == 1 )
        {
            int tRet = fn_WRK_Workflow_Main_Interface( argc, argv );
            REQUIRE( tRet == 0 );
            if ( aCaseIndex == 0 )
            {
                check_results( aCaseIndex );
            }
            else
            {
                check_optimization_results( aCaseIndex );
            }
        }
    }

    //---------------------------------------------------------------

    TEST_CASE( "LevelSet_CAD_Design_0", "[moris],[example],[optimization],[sweep],[EXA_LevelSet_CAD_Design_0]" )
    {
        run_case( 0 );
    }

    TEST_CASE( "LevelSet_CAD_Design_2", "[moris],[example],[optimization],[EXA_LevelSet_CAD_Design_2],[EXA_LevelSet_CAD_Design]" )
    {
        run_case( 2 );
    }

}    // namespace exa_levelset_cad_design
