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

#include <array>
#include <map>
#include <set>

#include "cl_GEN_ADV_Manager.hpp"
#include "cl_XTK_Connectivity_Checker.hpp"
#include "cl_XTK_Connectivity_Test_Harness.hpp"
#include "fn_GEN_create_field.hpp"
#include "fn_PRM_GEN_Parameters.hpp"
#include "fn_PRM_XTK_Parameters.hpp"

namespace moris::xtk
{
    using namespace connectivity_test;

    namespace
    {
        // facet, given by the coordinates of its sorted vertices
        using Facet = std::array< std::array< real, 3 >, 3 >;

        // integration cells, volume of each bulk phase, and facets in the cut cells
        struct Merged_Mesh
        {
            uint                mNumCells = 0;
            Vector< real >      mPhaseVolumes;
            uint                mNumQueryPoints = 0;    // query points of the first geometry, and the ones on the wrong side
            uint                mNumMismatches  = 0;
            uint                mNumDivided     = 0;    // integration cells with several facets on the interface to the same phase

            std::set< Facet >                                         mFacets;
            std::map< Facet, std::pair< moris_index, moris_index > > mInterface;    // facets between two bulk phases, and the phases
            std::set< Facet >                                         mBoundary;     // facets on the boundary of the mesh

            Connectivity_Counts mCounts;
        };

        // cuts a mesh by geometries, with enrichment and ghost, and merges the integration cells if requested
        Merged_Mesh
        cut_and_merge(
                Grid_Mesh&                                        aBox,
                const Vector< std::shared_ptr< gen::Geometry > >& aGeometries,
                bool                                              aMerge,
                const Matrix< DDUMat >&                           aBulkPhases = { {} } )
        {
            gen::Geometry_Engine_Parameters tGenParameters;
            tGenParameters.mGeometries = aGeometries;
            tGenParameters.mBulkPhases = aBulkPhases;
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
            if ( tCutMesh->mFeatureQueryLocated.size() > 0 )
            {
                tResult.mNumQueryPoints = tCutMesh->mFeatureQueryLocated( 0 );
                tResult.mNumMismatches  = tCutMesh->mFeatureQueryMismatches( 0 );
            }
            tResult.mNumCells = sum_all( tResult.mNumCells );
            for ( real& iVolume : tResult.mPhaseVolumes )
            {
                iVolume = sum_all( iVolume );
            }

            std::map< std::pair< moris_index, moris_index >, uint > tNumFacets;    // input: integration cell and other phase
            const Facet_Based_Connectivity&                         tFacets = *tCutMesh->get_face_connectivity();
            for ( uint iFacet = 0; iFacet < tFacets.mFacetToCell.size(); iFacet++ )
            {
                const Vector< mtk::Cell* >&   tCells    = tFacets.mFacetToCell( iFacet );
                const Vector< mtk::Vertex* >& tVertices = tFacets.mFacetVertices( iFacet );
                Facet                         tFacet;
                for ( uint iVertex = 0; iVertex < 3; iVertex++ )
                {
                    const Matrix< DDRMat > tCoordinates = tVertices( iVertex )->get_coords();
                    tFacet[ iVertex ]                   = { tCoordinates( 0 ), tCoordinates( 1 ), tCoordinates( 2 ) };
                }
                std::sort( tFacet.begin(), tFacet.end() );
                tResult.mFacets.insert( tFacet );

                // the box is a unit cube
                for ( uint iDim = 0; iDim < 3; iDim++ )
                {
                    for ( real iSide : { 0.0, 1.0 } )
                    {
                        if ( std::all_of( tFacet.begin(), tFacet.end(), [ & ]( const auto& aVertex ) { return aVertex[ iDim ] == iSide; } ) )
                        {
                            tResult.mBoundary.insert( tFacet );
                        }
                    }
                }
                if ( tCells.size() < 2 )
                {
                    continue;
                }

                const moris_index tPhases[ 2 ] = { tCutMesh->get_cell_bulk_phase( tCells( 0 )->get_index() ), tCutMesh->get_cell_bulk_phase( tCells( 1 )->get_index() ) };
                if ( tPhases[ 0 ] != tPhases[ 1 ] )
                {
                    tResult.mInterface[ tFacet ] = std::minmax( tPhases[ 0 ], tPhases[ 1 ] );
                    for ( uint iSide = 0; iSide < 2; iSide++ )
                    {
                        tResult.mNumDivided += ++tNumFacets[ { tCells( iSide )->get_index(), tPhases[ 1 - iSide ] } ] == 2;
                    }
                }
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

        // the first shapes in gShapes
        Merged_Mesh
        cut_and_merge( Grid_Mesh& aBox, uint aNumShapes, bool aMerge, const Matrix< DDUMat >& aBulkPhases = { {} } )
        {
            Vector< std::shared_ptr< gen::Geometry > > tGeometries;
            for ( uint iShape = 0; iShape < aNumShapes; iShape++ )
            {
                tGeometries.push_back( create_geometry( iShape, Regime::STORED ) );
            }
            return cut_and_merge( aBox, tGeometries, aMerge, aBulkPhases );
        }

        void
        check_same_interface( const Merged_Mesh& aBefore, const Merged_Mesh& aAfter )
        {
            // the same facets with exactly the same vertices
            CHECK( aBefore.mInterface.size() > 0 );
            CHECK( aAfter.mInterface == aBefore.mInterface );
            CHECK( aBefore.mBoundary.size() > 0 );
            CHECK( aAfter.mBoundary == aBefore.mBoundary );
            CHECK( aAfter.mNumDivided <= aBefore.mNumDivided );
            CHECK( aAfter.mNumCells < aBefore.mNumCells );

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
            check_same_interface( tBefore, tAfter );

            // vertices next to another processor stay
            CHECK( tAfter.mNumCells < ( par_size() == 1 ? 0.8 : 0.9 ) * tBefore.mNumCells );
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
            check_same_interface( tBefore, tAfter );
        }

        SECTION( "sphere" )
        {
            gShapes[ 0 ] = sphere( { 0.51, 0.48, 0.5 }, 0.4 );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 1, false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 1, true );
            check_same_interface( tBefore, tAfter );
            CHECK( tAfter.mNumCells < ( par_size() == 1 ? 0.8 : 0.9 ) * tBefore.mNumCells );
        }

        SECTION( "overlapping spheres" )
        {
            // four phases, or one phase in both spheres
            const bool tIsOnePhase = GENERATE( false, true );
            CAPTURE( tIsOnePhase );
            const Matrix< DDUMat > tBulkPhases = tIsOnePhase ? Matrix< DDUMat >( { { 0 }, { 0 }, { 0 }, { 1 } } ) : Matrix< DDUMat >( { {} } );
            gShapes[ 0 ]                       = sphere( { 0.41, 0.48, 0.5 }, 0.32 );
            gShapes[ 1 ]                       = sphere( { 0.63, 0.52, 0.51 }, 0.31 );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 2, false, tBulkPhases );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 2, true, tBulkPhases );
            check_same_interface( tBefore, tAfter );
        }

        SECTION( "interface on a side of the background cells" )
        {
            gShapes[ 0 ] = plane( 1.0, 0.0, 0.0, -0.5 );
            gShapes[ 1 ] = sphere( { 0.8, 0.52, 0.47 }, 0.25 );

            const Merged_Mesh tBefore = cut_and_merge( tBox, 2, false );
            const Merged_Mesh tAfter  = cut_and_merge( tBox, 2, true );
            check_same_interface( tBefore, tAfter );

            const auto tGetFacetsOnPlane = []( const Merged_Mesh& aMesh ) {
                std::set< Facet > tFacetsOnPlane;
                std::copy_if( aMesh.mFacets.begin(), aMesh.mFacets.end(), std::inserter( tFacetsOnPlane, tFacetsOnPlane.end() ), []( const Facet& aFacet ) {
                    return std::all_of( aFacet.begin(), aFacet.end(), []( const auto& aVertex ) { return aVertex[ 0 ] == 0.5; } );
                } );
                return tFacetsOnPlane;
            };
            CHECK( tGetFacetsOnPlane( tBefore ).size() > 0 );
            CHECK( tGetFacetsOnPlane( tAfter ) == tGetFacetsOnPlane( tBefore ) );
        }

        SECTION( "query points in a small box" )
        {
            // all corners of some merged tetrahedra in the box are on its surface, so they don't show the side anymore
            Parameter_List tFieldParameters = prm::create_field_parameter_list( gen::Field_Type::BOX );
            for ( const char* iCenter : { "center_x", "center_y", "center_z" } )
            {
                tFieldParameters.set( iCenter, 0.625 );
            }
            for ( const char* iSize : { "size_x", "size_y", "size_z" } )
            {
                tFieldParameters.set( iSize, 0.3 );
            }
            tFieldParameters.set( "rotation", 0.7 );

            // points in the box, up to 0.063 from its center in each direction
            std::string tPoints;
            for ( uint iPoint = 0; iPoint < 343; iPoint++ )
            {
                char tPoint[ 64 ];
                std::snprintf( tPoint, sizeof( tPoint ), "%g,%g,%g:-1;", 0.562 + 0.021 * ( iPoint % 7 ), 0.562 + 0.021 * ( iPoint / 7 % 7 ), 0.562 + 0.021 * ( iPoint / 49 ) );
                tPoints += tPoint;
            }
            Parameter_List tParameters = prm::create_level_set_geometry_parameter_list( gen::Field_Type::BOX );
            tParameters.set( "feature_query_points", tPoints );

            const auto tCreate = [ & ]() -> Vector< std::shared_ptr< gen::Geometry > > {
                gen::ADV_Manager tADVManager( 0 );
                return { std::make_shared< gen::Level_Set_Geometry >( gen::create_field( tFieldParameters, tADVManager ), gen::Level_Set_Parameters( tParameters ) ) };
            };
            for ( bool iMerge : { false, true } )
            {
                CAPTURE( iMerge );
                const Merged_Mesh tResult = cut_and_merge( tBox, tCreate(), iMerge );
                CHECK( tResult.mNumQueryPoints == 343 );
                CHECK( tResult.mNumMismatches == 0 );
            }
        }
    }
}    // namespace moris::xtk
