/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Integration_Cell_Merger.cpp
 *
 * Merging the tetrahedra of cut cells where the interface does not need them (merge_ig_cells).
 *
 */

#include "catch.hpp"

#include <cmath>

#include "cl_XTK_Connectivity_Checker.hpp"
#include "cl_XTK_Connectivity_Test_Harness.hpp"
#include "fn_PRM_XTK_Parameters.hpp"

namespace moris::xtk
{
    using namespace connectivity_test;

    namespace
    {
        // integration cells and volume of each bulk phase in the cut cells
        struct Merged_Mesh
        {
            uint                mNumCells = 0;
            Vector< real >      mPhaseVolumes;
            Connectivity_Counts mCounts;
        };

        // cuts a mesh by the first shapes in gShapes, with enrichment and ghost, and merges the integration cells if requested
        Merged_Mesh
        cut_and_merge( Grid_Mesh& aBox, uint aNumGeometries, bool aMerge )
        {
            gen::Geometry_Engine_Parameters tGenParameters;
            for ( uint iGeometry = 0; iGeometry < aNumGeometries; iGeometry++ )
            {
                tGenParameters.mGeometries.push_back( create_geometry( iGeometry, Regime::STORED ) );
            }
            gen::Geometry_Engine tGeometryEngine( aBox.mMesh, tGenParameters );

            Parameter_List tParameters = prm::create_xtk_parameter_list();
            tParameters.set( "ghost_stab", true );
            tParameters.set( "merge_ig_cells", aMerge );
            Model tModel( tParameters );
            tModel.set_geometry_engine( &tGeometryEngine );
            tModel.set_mtk_background_mesh( aBox.mMesh );
            tModel.set_output_performer( std::make_shared< mtk::Mesh_Manager >() );
            REQUIRE( tModel.perform() );

            const uint  tNumPhases = tGeometryEngine.get_num_bulk_phase();
            Merged_Mesh tResult;
            tResult.mPhaseVolumes.resize( tNumPhases, 0.0 );
            real                  tSmallestVolume = MORIS_REAL_MAX;
            Cut_Integration_Mesh* tCutMesh        = tModel.get_cut_integration_mesh();
            for ( uint iGroup = 0; iGroup < tCutMesh->get_num_ig_cell_groups(); iGroup++ )
            {
                const Vector< mtk::Cell* >& tCells = tCutMesh->get_ig_cell_group( iGroup )->mIgCellGroup;
                if ( tCells.size() < 2 or tCells( 0 )->get_owner() != par_rank() )
                {
                    continue;    // not cut, or on another processor
                }
                tResult.mNumCells += tCells.size();
                for ( mtk::Cell* iCell : tCells )
                {
                    const real tVolume = iCell->compute_cell_measure();
                    tSmallestVolume    = std::min( tSmallestVolume, tVolume );
                    tResult.mPhaseVolumes( tCutMesh->get_cell_bulk_phase( iCell->get_index() ) ) += tVolume;
                }
            }
            CHECK( tSmallestVolume > 0.0 );
            tResult.mNumCells = sum_all( tResult.mNumCells );
            for ( real& iVolume : tResult.mPhaseVolumes )
            {
                iVolume = sum_all( iVolume );
            }

            // the tetrahedra still match across the background cells, also between processors, and the subphases, the enrichment,
            // and the ghost facets follow from them
            Connectivity_Checker tChecker( aBox.mMesh, &tModel, tNumPhases, 0 );
            tResult.mCounts = tChecker.check_and_report( { 0 }, true, true );
            CHECK( tResult.mCounts.failures() == 0 );
            CHECK( tResult.mCounts.mNonconformingFaces == 0 );
            CHECK( tResult.mCounts.mCutCells > 0 );
            CHECK( tResult.mCounts.mGhostPairs > 0 );
            return tResult;
        }

        void
        check_same_volume( const Merged_Mesh& aBefore, const Merged_Mesh& aAfter )
        {
            for ( uint iPhase = 0; iPhase < aBefore.mPhaseVolumes.size(); iPhase++ )
            {
                CHECK( aAfter.mPhaseVolumes( iPhase ) == Approx( aBefore.mPhaseVolumes( iPhase ) ).epsilon( 1.0e-8 ) );
            }
            CHECK( aAfter.mCounts.mSubphases == aBefore.mCounts.mSubphases );
            CHECK( aAfter.mCounts.mEnrichedBases == aBefore.mCounts.mEnrichedBases );
            CHECK( aAfter.mCounts.mGhostPairs == aBefore.mCounts.mGhostPairs );
        }
    }    // namespace

    // ----------------------------------------------------------------------------------

    TEST_CASE( "Merged integration cells keep the interface", "[XTK][Integration_Cell_Merger]" )
    {
        Grid_Mesh tBox( { 4, 4, 4 }, { 1.0, 1.0, 1.0 } );

        SECTION( "plane" )
        {
            gShapes[ 0 ] = plane( 0.8, 0.5, 0.3, -0.77 );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 1, false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 1, true );
            check_same_volume( tBefore, tAfter );

            // vertices next to another processor stay
            CHECK( tAfter.mNumCells < ( par_size() == 1 ? 0.3 : 0.8 ) * tBefore.mNumCells );
        }

        SECTION( "inclined walls thinner than a cell" )
        {
            // walls between two planes, along both diagonals of the cell sides
            const real tThickness = GENERATE( 0.7, 1.2 ) * 0.25;
            const real tSlope     = GENERATE( -1.0, 1.0 );
            CAPTURE( tThickness, tSlope );
            gShapes[ 0 ] = plane_through( { 1.0, tSlope, 0.1 }, { 0.52, 0.5, 0.5 }, 0.5 * tThickness );
            gShapes[ 1 ] = plane_through( { 1.0, tSlope, 0.1 }, { 0.52, 0.5, 0.5 }, -0.5 * tThickness );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 2, false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 2, true );
            check_same_volume( tBefore, tAfter );
            CHECK( tAfter.mNumCells < tBefore.mNumCells );
        }

        SECTION( "sphere" )
        {
            gShapes[ 0 ] = sphere( { 0.51, 0.48, 0.5 }, 0.4 );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 1, false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 1, true );
            check_same_volume( tBefore, tAfter );
            CHECK( tAfter.mNumCells < ( par_size() == 1 ? 0.7 : 0.9 ) * tBefore.mNumCells );
        }
    }
}    // namespace moris::xtk
