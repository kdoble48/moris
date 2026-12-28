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

#include "cl_GEN_Plane.hpp"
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
            uint                mNumInterfaceVertices = 0;
            uint                mMostFacets           = 0;    // most facets of one integration cell on the interface to the same phase
            Connectivity_Counts mCounts;
        };

        // cuts a mesh by geometries, with enrichment and ghost, and merges the integration cells if requested
        Merged_Mesh
        cut_and_merge( Grid_Mesh& aBox, const Vector< std::shared_ptr< gen::Geometry > >& aGeometries, bool aMerge )
        {
            gen::Geometry_Engine_Parameters tGenParameters;
            tGenParameters.mGeometries = aGeometries;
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

            // facets between two phases
            std::set< moris_index >                                 tInterfaceVertices;
            std::map< std::pair< moris_index, moris_index >, uint > tNumFacets;    // input: integration cell and other phase
            const Facet_Based_Connectivity&                         tFacets = *tCutMesh->get_face_connectivity();
            for ( uint iFacet = 0; iFacet < tFacets.mFacetToCell.size(); iFacet++ )
            {
                const Vector< mtk::Cell* >& tCells = tFacets.mFacetToCell( iFacet );
                if ( tCells.size() < 2 )
                {
                    continue;
                }
                const moris_index tPhases[ 2 ] = { tCutMesh->get_cell_bulk_phase( tCells( 0 )->get_index() ), tCutMesh->get_cell_bulk_phase( tCells( 1 )->get_index() ) };
                if ( tPhases[ 0 ] != tPhases[ 1 ] )
                {
                    for ( uint iSide = 0; iSide < 2; iSide++ )
                    {
                        const uint tNum     = ++tNumFacets[ { tCells( iSide )->get_index(), tPhases[ 1 - iSide ] } ];
                        tResult.mMostFacets = std::max( tResult.mMostFacets, tNum );
                    }
                    for ( mtk::Vertex* iVertex : tFacets.mFacetVertices( iFacet ) )
                    {
                        tInterfaceVertices.insert( iVertex->get_index() );
                    }
                }
            }
            tResult.mNumInterfaceVertices = sum_all( (uint)tInterfaceVertices.size() );
            CHECK( max_all( tResult.mMostFacets ) == 1 );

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

        // sensitivity of a plane with a normal ( 1, 0.3, -0.2 ) to the x coordinate of a point on it
        void
        shift_sensitivity( const Matrix< DDRMat >& aCoordinates, const Vector< real >& aParameters, Matrix< DDRMat >& aSensitivities )
        {
            aSensitivities.set_size( 1, 1, -1.0 );
        }

        // the first shapes in gShapes
        Merged_Mesh
        cut_and_merge( Grid_Mesh& aBox, uint aNumShapes, bool aMerge )
        {
            Vector< std::shared_ptr< gen::Geometry > > tGeometries;
            for ( uint iShape = 0; iShape < aNumShapes; iShape++ )
            {
                tGeometries.push_back( create_geometry( iShape, Regime::STORED ) );
            }
            return cut_and_merge( aBox, tGeometries, aMerge );
        }

        void
        check_same_volume( const Merged_Mesh& aBefore, const Merged_Mesh& aAfter )
        {
            for ( uint iPhase = 0; iPhase < aBefore.mPhaseVolumes.size(); iPhase++ )
            {
                CHECK( aAfter.mPhaseVolumes( iPhase ) == Approx( aBefore.mPhaseVolumes( iPhase ) ).epsilon( 1.0e-12 ) );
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

        SECTION( "almost flat sphere" )
        {
            // the facets in a cell are in one plane up to 1e-8 of the size of the cell, which is more than round-off
            const real tRadius = 1.0e6;
            gShapes[ 0 ]       = sphere( { 0.52 - 0.6 * tRadius, 0.5 - 0.64 * tRadius, 0.5 - 0.48 * tRadius }, tRadius );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 1, false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 1, true );
            check_same_volume( tBefore, tAfter );
        }

        SECTION( "flat interface with design variables" )
        {
            // the same inclined plane, moved by a design variable as a primitive, or by a function that could also bend it
            Vector< real > tADVs    = { 0.52 };
            const bool     tCanBend = GENERATE( false, true );
            CAPTURE( tCanBend );
            gShapes[ 0 ] = plane( 1.0, 0.3, -0.2, -0.57 );

            const auto tCreate = [ & ]() -> Vector< std::shared_ptr< gen::Geometry > > {
                std::shared_ptr< gen::Field > tField;
                if ( tCanBend )
                {
                    tField = std::make_shared< gen::User_Defined_Field >( gShapeFields[ 0 ], &shift_sensitivity, Vector< gen::ADV >{ gen::ADV( tADVs, 0 ) } );
                }
                else
                {
                    tField = std::make_shared< gen::Plane >( gen::ADV( tADVs, 0 ), 0.5, 0.5, 1.0, 0.3, -0.2 );
                }
                return { std::make_shared< gen::Level_Set_Geometry >( tField, gen::Level_Set_Parameters() ) };
            };

            const Merged_Mesh tBefore = cut_and_merge( tBox, tCreate(), false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, tCreate(), true );
            check_same_volume( tBefore, tAfter );
            CHECK( tAfter.mNumCells < tBefore.mNumCells );

            // every vertex of an interface that can bend carries its own share of the shape sensitivities
            if ( tCanBend )
            {
                CHECK( tAfter.mNumInterfaceVertices == tBefore.mNumInterfaceVertices );
            }
            else
            {
                CHECK( tAfter.mNumInterfaceVertices < tBefore.mNumInterfaceVertices );
            }
        }
    }
}    // namespace moris::xtk
