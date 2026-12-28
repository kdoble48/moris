/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Coarse_Subdivision.cpp
 *
 * The coarse subdivision of cut hexahedra (subdivision_template "coarse"): 12 tetrahedra per cell instead of 24.
 *
 */

#include "catch.hpp"

#include <array>
#include <cmath>
#include <set>

#include "cl_XTK_Regular_Subdivision_Interface.hpp"
#include "cl_XTK_Connectivity_Checker.hpp"
#include "cl_XTK_Connectivity_Test_Harness.hpp"
#include "fn_PRM_XTK_Parameters.hpp"
#include "fn_det.hpp"

namespace moris::xtk
{
    using namespace connectivity_test;

    namespace
    {
        // integration cells and volume of each bulk phase after the decomposition of a mesh cut by gShapes[ 0 ]
        struct Decomposition
        {
            uint           mNumCells = 0;
            Vector< real > mPhaseVolumes{ 0.0, 0.0 };
            uint           mNumMissed = 0;
        };

        Decomposition
        decompose( mtk::Interpolation_Mesh* aMesh, Subdivision_Method aMethod )
        {
            gen::Geometry_Engine_Parameters tGenParameters;
            tGenParameters.mGeometries = { create_geometry( 0, Regime::ANALYTIC ) };
            gen::Geometry_Engine tGeometryEngine( aMesh, tGenParameters );

            Model tModel( 3, aMesh, &tGeometryEngine );
            tModel.mVerbose = false;
            tModel.decompose( { aMethod, Subdivision_Method::C_HIERARCHY_TET4 } );

            Decomposition         tResult;
            Cut_Integration_Mesh* tCutMesh = tModel.get_cut_integration_mesh();
            tResult.mNumMissed             = tCutMesh->mNumCellsMissedAtFaceCenters;
            for ( uint iSubphase = 0; iSubphase < tCutMesh->get_num_subphases(); iSubphase++ )
            {
                for ( mtk::Cell* iCell : tCutMesh->get_subphase_ig_cells( iSubphase )->mIgCellGroup )
                {
                    const real tVolume = iCell->compute_cell_measure();
                    CHECK( tVolume > 0.0 );
                    tResult.mPhaseVolumes( tCutMesh->get_subphase_bulk_phase( iSubphase ) ) += tVolume;
                    tResult.mNumCells++;
                }
            }
            return tResult;
        }
    }    // namespace

    // ----------------------------------------------------------------------------------

    TEST_CASE( "Coarse subdivision fills the cell and matches across faces", "[XTK][Coarse_Subdivision]" )
    {
        std::shared_ptr< Regular_Subdivision_Template > tTemplate = create_regular_subdivision_template( Subdivision_Method::NC_COARSE_SUBDIVISION_HEX8 );

        // corners of the cell, followed by its center
        const Matrix< DDRMat > tPoints = {
            { -1, -1, -1 }, { 1, -1, -1 }, { 1, 1, -1 }, { -1, 1, -1 }, { -1, -1, 1 }, { 1, -1, 1 }, { 1, 1, 1 }, { -1, 1, 1 }, { 0, 0, 0 }
        };
        CHECK( tTemplate->get_num_new_nodes() == 1 );
        CHECK( tTemplate->get_total_ig_verts() == 9 );

        Vector< Vector< moris_index > > tCells = tTemplate->get_ig_cell_to_vertex_connectivity();
        REQUIRE( tCells.size() == 12 );
        REQUIRE( tTemplate->get_num_ig_cells() == 12 );

        real                                                          tVolume = 0.0;
        std::array< std::array< std::set< std::set< uint > >, 2 >, 3 > tTriangles;    // by direction and side, with vertices moved to the lower side
        for ( const Vector< moris_index >& iCell : tCells )
        {
            Matrix< DDRMat > tEdges( 3, 3 );
            for ( uint iEdge = 0; iEdge < 3; iEdge++ )
            {
                for ( uint iDim = 0; iDim < 3; iDim++ )
                {
                    tEdges( iEdge, iDim ) = tPoints( iCell( iEdge + 1 ), iDim ) - tPoints( iCell( 0 ), iDim );
                }
            }
            CHECK( det( tEdges ) > 0.0 );
            tVolume += det( tEdges ) / 6.0;

            // the center is the last vertex, the others are on one face
            CHECK( iCell( 3 ) == 8 );
            for ( uint iDim = 0; iDim < 3; iDim++ )
            {
                const real tSide = tPoints( iCell( 0 ), iDim );
                if ( tPoints( iCell( 1 ), iDim ) == tSide and tPoints( iCell( 2 ), iDim ) == tSide )
                {
                    std::set< uint > tTriangle;
                    for ( uint iVertex = 0; iVertex < 3; iVertex++ )
                    {
                        uint tPosition = 0;
                        for ( uint iOther = 0; iOther < 3; iOther++ )
                        {
                            tPosition = 2 * tPosition + ( iOther != iDim and tPoints( iCell( iVertex ), iOther ) > 0.0 );
                        }
                        tTriangle.insert( tPosition );
                    }
                    tTriangles[ iDim ][ tSide > 0.0 ].insert( tTriangle );
                }
            }
        }
        CHECK( tVolume == Approx( 8.0 ) );

        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            CHECK( tTriangles[ iDim ][ 0 ].size() == 2 );
            CHECK( tTriangles[ iDim ][ 0 ] == tTriangles[ iDim ][ 1 ] );
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "Coarse subdivision needs fewer cells for the same volume", "[XTK][Coarse_Subdivision]" )
    {
        if ( par_size() > 1 )
        {
            return;
        }
        Grid_Mesh tBox( { 4, 4, 4 }, { 1.0, 1.0, 1.0 } );

        SECTION( "plane: exact volume" )
        {
            gShapes[ 0 ] = plane( 0.8, 0.5, 0.3, -0.77 );

            Decomposition tFine   = decompose( tBox.mMesh, Subdivision_Method::NC_REGULAR_SUBDIVISION_HEX8 );
            Decomposition tCoarse = decompose( tBox.mMesh, Subdivision_Method::NC_COARSE_SUBDIVISION_HEX8 );

            CHECK( tCoarse.mPhaseVolumes( 0 ) == Approx( tFine.mPhaseVolumes( 0 ) ).epsilon( 1.0e-10 ) );
            CHECK( tCoarse.mPhaseVolumes( 0 ) + tCoarse.mPhaseVolumes( 1 ) == Approx( 1.0 ).epsilon( 1.0e-10 ) );
            CHECK( tCoarse.mNumCells < 0.7 * tFine.mNumCells );
            CHECK( tCoarse.mNumMissed == 0 );
        }

        SECTION( "sphere: volume error falls with the square of the cell size" )
        {
            Grid_Mesh tFineBox( { 8, 8, 8 }, { 1.0, 1.0, 1.0 } );
            gShapes[ 0 ] = sphere( { 0.51, 0.48, 0.5 }, 0.4 );

            Decomposition tLargeCells = decompose( tBox.mMesh, Subdivision_Method::NC_COARSE_SUBDIVISION_HEX8 );
            Decomposition tSmallCells = decompose( tFineBox.mMesh, Subdivision_Method::NC_COARSE_SUBDIVISION_HEX8 );

            const real tExact = 4.0 / 3.0 * M_PI * std::pow( 0.4, 3 );
            CHECK( tSmallCells.mPhaseVolumes( 0 ) == Approx( tExact ).epsilon( 0.05 ) );
            CHECK( tExact - tLargeCells.mPhaseVolumes( 0 ) > 3.0 * ( tExact - tSmallCells.mPhaseVolumes( 0 ) ) );
            CHECK( tSmallCells.mPhaseVolumes( 0 ) + tSmallCells.mPhaseVolumes( 1 ) == Approx( 1.0 ).epsilon( 1.0e-10 ) );
        }

        SECTION( "a small sphere at the center of a face is reported" )
        {
            // on the face between two cells, away from their corners and centers
            gShapes[ 0 ] = sphere( { 0.5, 0.375, 0.375 }, 0.1 );

            CHECK( decompose( tBox.mMesh, Subdivision_Method::NC_COARSE_SUBDIVISION_HEX8 ).mNumMissed == 2 );
            CHECK( decompose( tBox.mMesh, Subdivision_Method::NC_REGULAR_SUBDIVISION_HEX8 ).mPhaseVolumes( 0 ) > 0.0 );
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "Coarse subdivision through the parameter list: connectivity, enrichment and ghost", "[XTK][Coarse_Subdivision]" )
    {
        Grid_Mesh tBox( { 4, 4, 4 }, { 1.0, 1.0, 1.0 } );

        gShapes[ 0 ] = sphere( { 0.5, 0.5, 0.5 }, 0.3 );
        gen::Geometry_Engine_Parameters tGenParameters;
        tGenParameters.mGeometries = { create_geometry( 0, Regime::STORED ) };
        gen::Geometry_Engine tGeometryEngine( tBox.mMesh, tGenParameters );

        Parameter_List tParameters = prm::create_xtk_parameter_list();
        tParameters.set( "ghost_stab", true );
        tParameters.set( "subdivision_template", "coarse" );
        Model tModel( tParameters );
        tModel.set_geometry_engine( &tGeometryEngine );
        tModel.set_mtk_background_mesh( tBox.mMesh );
        tModel.set_output_performer( std::make_shared< mtk::Mesh_Manager >() );
        REQUIRE( tModel.perform() );

        Connectivity_Checker tChecker( tBox.mMesh, &tModel, tGeometryEngine.get_num_bulk_phase(), 0 );
        Connectivity_Counts  tCounts = tChecker.check_and_report( { 0 }, true, true );

        CHECK( tCounts.failures() == 0 );
        CHECK( tCounts.mCutCells > 0 );
        CHECK( tCounts.mLinks == tCounts.mReferenceLinks );
        CHECK( tCounts.mEnrichedBases == tCounts.mReferenceComponents );
        CHECK( tCounts.mGhostPairs > 0 );
    }
}    // namespace moris::xtk
