/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Multilevel_Cut.cpp
 *
 * Interfaces that cross from coarse to fine background cells in 2D (XTK parameter "multilevel_cut_cells")
 *
 */

#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <set>

#include "catch.hpp"

#include "cl_XTK_Model.hpp"
#include "cl_XTK_Cut_Integration_Mesh.hpp"
#include "cl_XTK_Enriched_Integration_Mesh.hpp"
#include "cl_XTK_Enriched_Interpolation_Mesh.hpp"
#include "cl_MTK_Mesh_Manager.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "cl_HMR.hpp"
#include "cl_HMR_Database.hpp"
#include "cl_HMR_Background_Mesh_Base.hpp"
#include "cl_HMR_Background_Element_Base.hpp"
#include "cl_GEN_Geometry_Engine.hpp"
#include "cl_GEN_Level_Set_Geometry.hpp"
#include "cl_GEN_Circle.hpp"
#include "cl_GEN_Line.hpp"
#include "fn_PRM_HMR_Parameters.hpp"
#include "fn_PRM_XTK_Parameters.hpp"

namespace moris::xtk
{
    namespace multilevel_cut_test
    {
        using Region = std::function< bool( real, real, uint ) >;

        // unit square with 4 x 4 cells, refined where aRefine( x, y, pass ) holds for the center of a cell
        struct Square_Mesh
        {
            std::shared_ptr< hmr::HMR >          mHMR;
            std::shared_ptr< mtk::Mesh_Manager > mMeshManager = std::make_shared< mtk::Mesh_Manager >();
            mtk::Interpolation_Mesh*             mMesh        = nullptr;

            Square_Mesh( const Region& aRefine, uint aNumPasses, const std::string& aBsplineOrder = "1" )
            {
                Module_Parameter_Lists tParameters( Module_Type::HMR );
                tParameters.set( "number_of_elements_per_dimension", 4, 4 );
                tParameters.set( "domain_dimensions", 1.0, 1.0 );
                tParameters.set( "domain_offset", 0.0, 0.0 );
                tParameters.set( "lagrange_output_meshes", "0" );
                tParameters.set( "lagrange_orders", aBsplineOrder );
                tParameters.set( "lagrange_pattern", "0" );
                tParameters.set( "bspline_orders", aBsplineOrder );
                tParameters.set( "bspline_pattern", "0" );
                tParameters.set( "lagrange_to_bspline", "0" );
                tParameters.set( "refinement_buffer", 1 );
                tParameters.set( "staircase_buffer", 1 );

                mHMR = std::make_shared< hmr::HMR >( tParameters );
                mHMR->set_performer( mMeshManager );
                mHMR->perform_initial_refinement();
                for ( uint iPass = 0; iPass < aNumPasses; iPass++ )
                {
                    hmr::Background_Mesh_Base* tBackgroundMesh = mHMR->get_database()->get_background_mesh();
                    uint                       tPattern        = mHMR->get_database()->get_parameters()->get_working_pattern();
                    luint                      tNumElements    = tBackgroundMesh->get_number_of_active_elements_on_proc();
                    Matrix< DDRMat >           tCenter( 2, 1 );
                    for ( luint iElement = 0; iElement < tNumElements; iElement++ )
                    {
                        hmr::Background_Element_Base* tElement = tBackgroundMesh->get_element( iElement );
                        tBackgroundMesh->calc_center_of_element( tElement, tCenter );
                        if ( aRefine( tCenter( 0 ), tCenter( 1 ), iPass ) )
                        {
                            tElement->put_on_refinement_queue();
                            tElement->set_refined_flag( tPattern );
                        }
                    }
                    mHMR->perform_refinement_based_on_working_pattern( 0 );
                }
                mHMR->perform();
                mMesh = mMeshManager->get_interpolation_mesh( 0 );
            }
        };

        using Segment = std::array< real, 4 >;    // axis (0: along x), position of the line, start and end on it

        // horizontal and vertical edges of a polygon
        void
        add_axis_aligned_edges( const Matrix< DDRMat >& aCorners, uint aNumCorners, std::vector< Segment >& aSegments )
        {
            for ( uint iCorner = 0; iCorner < aNumCorners; iCorner++ )
            {
                uint tNext = ( iCorner + 1 ) % aNumCorners;
                for ( uint iAxis = 0; iAxis < 2; iAxis++ )
                {
                    if ( std::abs( aCorners( iCorner, 1 - iAxis ) - aCorners( tNext, 1 - iAxis ) ) < 1e-12 )
                    {
                        aSegments.push_back( { (real)iAxis,
                                aCorners( iCorner, 1 - iAxis ),
                                std::min( aCorners( iCorner, iAxis ), aCorners( tNext, iAxis ) ),
                                std::max( aCorners( iCorner, iAxis ), aCorners( tNext, iAxis ) ) } );
                    }
                }
            }
        }

        real
        overlap( const std::vector< Segment >& aFirst, const std::vector< Segment >& aSecond )
        {
            real tLength = 0.0;
            for ( const Segment& iFirst : aFirst )
            {
                for ( const Segment& iSecond : aSecond )
                {
                    if ( iFirst[ 0 ] == iSecond[ 0 ] and std::abs( iFirst[ 1 ] - iSecond[ 1 ] ) < 1e-12 )
                    {
                        tLength += std::max( 0.0, std::min( iFirst[ 3 ], iSecond[ 3 ] ) - std::max( iFirst[ 2 ], iSecond[ 2 ] ) );
                    }
                }
            }
            return tLength;
        }

        real
        polygon_area( const Matrix< DDRMat >& aCorners, uint aNumCorners )
        {
            real tArea = 0.0;
            for ( uint iCorner = 0; iCorner < aNumCorners; iCorner++ )
            {
                uint tNext = ( iCorner + 1 ) % aNumCorners;
                tArea += 0.5 * ( aCorners( iCorner, 0 ) * aCorners( tNext, 1 ) - aCorners( tNext, 0 ) * aCorners( iCorner, 1 ) );
            }
            return tArea;
        }

        struct Result
        {
            bool                          mDecomposed = false;
            std::map< moris_index, real > mAreas;                      // of each bulk phase
            uint                          mNumCutLevels        = 0;    // number of different levels among the cut cells
            uint                          mNumInvertedCells    = 0;
            uint                          mNumOpenEnds         = 0;    // ends of an interface inside the domain
            uint                          mNumLevelChangeLinks = 0;    // pairs of cut cells on different levels with linked subphases
            uint                          mNumMissingLinks     = 0;    // same phase, shared boundary, but not linked
            uint                          mNumFalseLinks       = 0;    // linked, but no shared boundary
            uint                          mNumGhostFacets      = 0;
        };

        // cut the mesh, and compare the subphases and their links to the geometry of the integration cells
        Result
        cut( Square_Mesh& aMesh, const Vector< std::shared_ptr< gen::Geometry > >& aGeometries, bool aMultilevel = true )
        {
            gen::Geometry_Engine_Parameters tGeometryParameters;
            tGeometryParameters.mGeometries = aGeometries;
            gen::Geometry_Engine tGeometryEngine( aMesh.mMesh, tGeometryParameters );

            Parameter_List tParameters = prm::create_xtk_parameter_list();
            tParameters.set( "enrich_mesh_indices", "0" );
            tParameters.set( "multilevel_cut_cells", aMultilevel );
            Model tModel( tParameters );
            tModel.set_geometry_engine( &tGeometryEngine );
            tModel.set_mtk_background_mesh( aMesh.mMesh );

            Result tResult;
            tResult.mDecomposed = tModel.perform_decomposition();
            if ( not tResult.mDecomposed )
            {
                return tResult;
            }
            Cut_Integration_Mesh* tCutMesh = tModel.get_cut_integration_mesh();

            // geometry of each subphase
            uint                                  tNumSubphases = tCutMesh->get_num_subphases();
            std::vector< std::vector< Segment > > tSegments( tNumSubphases );
            std::set< uint >                      tCutLevels;
            for ( uint iSubphase = 0; iSubphase < tNumSubphases; iSubphase++ )
            {
                mtk::Cell*  tParentCell = tCutMesh->get_subphase_parent_cell( iSubphase );
                moris_index tPhase      = tCutMesh->get_subphase_bulk_phase( iSubphase );
                if ( tCutMesh->parent_cell_has_children( tParentCell->get_index() ) )
                {
                    tCutLevels.insert( tParentCell->get_level() );
                    std::vector< Segment > tParentSides;
                    add_axis_aligned_edges( tParentCell->get_vertex_coords(), 4, tParentSides );
                    for ( mtk::Cell* iIgCell : tCutMesh->get_subphase_ig_cells( iSubphase )->mIgCellGroup )
                    {
                        Matrix< DDRMat > tCorners = iIgCell->get_vertex_coords();
                        real             tArea    = polygon_area( tCorners, 3 );
                        tResult.mAreas[ tPhase ] += tArea;
                        tResult.mNumInvertedCells += tArea < -1e-14;

                        // keep the edges on the sides of the background cell
                        std::vector< Segment > tEdges;
                        add_axis_aligned_edges( tCorners, 3, tEdges );
                        for ( const Segment& iEdge : tEdges )
                        {
                            if ( iEdge[ 3 ] - iEdge[ 2 ] > 0.0 and overlap( { iEdge }, tParentSides ) > 0.0 )
                            {
                                tSegments[ iSubphase ].push_back( iEdge );
                            }
                        }
                    }
                }
                else
                {
                    tResult.mAreas[ tPhase ] += polygon_area( tParentCell->get_vertex_coords(), 4 );
                    add_axis_aligned_edges( tParentCell->get_vertex_coords(), 4, tSegments[ iSubphase ] );
                }
            }
            tResult.mNumCutLevels = tCutLevels.size();

            // links between subphases
            std::shared_ptr< Subphase_Neighborhood_Connectivity > tNeighborhood = tCutMesh->get_subphase_neighborhood();
            for ( uint iSubphase = 0; iSubphase < tNumSubphases; iSubphase++ )
            {
                const Vector< moris_index >& tNeighbors = *tNeighborhood->mSubphaseToSubPhase( iSubphase );
                std::multiset< moris_index > tLinks( tNeighbors.begin(), tNeighbors.end() );
                mtk::Cell*                   tCell = tCutMesh->get_subphase_parent_cell( iSubphase );
                for ( uint iOther = 0; iOther < tNumSubphases; iOther++ )
                {
                    mtk::Cell* tOtherCell = tCutMesh->get_subphase_parent_cell( iOther );
                    bool       tTouch     = tCell->get_index() != tOtherCell->get_index()
                              and tCutMesh->get_subphase_bulk_phase( iSubphase ) == tCutMesh->get_subphase_bulk_phase( iOther )
                              and overlap( tSegments[ iSubphase ], tSegments[ iOther ] ) > 1e-10;
                    uint tNumLinks = tLinks.count( iOther );
                    tResult.mNumMissingLinks += tTouch and tNumLinks == 0;
                    tResult.mNumFalseLinks += tNumLinks > ( tTouch ? 1 : 0 );
                    tResult.mNumLevelChangeLinks += tNumLinks > 0 and tCell->get_level() < tOtherCell->get_level()
                                                and tCutMesh->parent_cell_has_children( tCell->get_index() )
                                                and tCutMesh->parent_cell_has_children( tOtherCell->get_index() );
                }
            }

            // an interface only ends on the boundary of the domain
            std::map< moris_index, uint >               tNumFacetsAtVertex;
            std::map< moris_index, mtk::Vertex* >       tVertices;
            std::shared_ptr< Facet_Based_Connectivity > tFacets = tCutMesh->get_face_connectivity();
            for ( uint iFacet = 0; iFacet < tFacets->mFacetVertices.size(); iFacet++ )
            {
                const Vector< mtk::Cell* >& tCells = tFacets->mFacetToCell( iFacet );
                if ( tCells.size() == 2 and tCutMesh->get_cell_bulk_phase( tCells( 0 )->get_index() ) != tCutMesh->get_cell_bulk_phase( tCells( 1 )->get_index() ) )
                {
                    for ( mtk::Vertex* iVertex : tFacets->mFacetVertices( iFacet ) )
                    {
                        tNumFacetsAtVertex[ iVertex->get_index() ]++;
                        tVertices[ iVertex->get_index() ] = iVertex;
                    }
                }
            }
            for ( const auto& iVertex : tNumFacetsAtVertex )
            {
                Matrix< DDRMat > tCoords = tVertices[ iVertex.first ]->get_coords();
                bool             tInside = std::min( tCoords( 0 ), tCoords( 1 ) ) > 1e-10 and std::max( tCoords( 0 ), tCoords( 1 ) ) < 1.0 - 1e-10;
                tResult.mNumOpenEnds += tInside and iVertex.second < 2;
            }

            // the following steps have their own checks of the links
            tModel.perform_basis_enrichment( mtk::EntityRank::BSPLINE, Matrix< IndexMat >( { { 0 } } ), false );
            tModel.construct_face_oriented_ghost_penalization_cells();
            Enriched_Integration_Mesh& tIntegrationMesh = tModel.get_enriched_integ_mesh( 0 );
            for ( uint iSet = 0; iSet < tIntegrationMesh.get_num_double_sided_sets(); iSet++ )
            {
                if ( tIntegrationMesh.get_double_sided_set_label( iSet ).rfind( "ghost", 0 ) == 0 )
                {
                    tResult.mNumGhostFacets += tIntegrationMesh.get_double_side_set_cluster( iSet ).size();
                }
            }
            return tResult;
        }

        std::shared_ptr< gen::Geometry >
        line( real aX, real aY, real aNormalX, real aNormalY )
        {
            return std::make_shared< gen::Level_Set_Geometry >( std::make_shared< gen::Line >( aX, aY, aNormalX, aNormalY ) );
        }

        std::shared_ptr< gen::Geometry >
        circle( real aX, real aY, real aRadius )
        {
            return std::make_shared< gen::Level_Set_Geometry >( std::make_shared< gen::Circle >( aX, aY, aRadius ) );
        }

        // area of the part of the unit square with aNormalX ( x - aX ) + aNormalY ( y - aY ) < 0
        real
        area_behind_line( real aX, real aY, real aNormalX, real aNormalY )
        {
            const real                           tSquare[ 4 ][ 2 ] = { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } };
            std::vector< std::array< real, 2 > > tPoints;
            for ( uint iCorner = 0; iCorner < 4; iCorner++ )
            {
                const real* tA      = tSquare[ iCorner ];
                const real* tB      = tSquare[ ( iCorner + 1 ) % 4 ];
                real        tValueA = aNormalX * ( tA[ 0 ] - aX ) + aNormalY * ( tA[ 1 ] - aY );
                real        tValueB = aNormalX * ( tB[ 0 ] - aX ) + aNormalY * ( tB[ 1 ] - aY );
                if ( tValueA < 0.0 )
                {
                    tPoints.push_back( { tA[ 0 ], tA[ 1 ] } );
                }
                if ( tValueA * tValueB < 0.0 )
                {
                    real tShare = tValueA / ( tValueA - tValueB );
                    tPoints.push_back( { tA[ 0 ] + tShare * ( tB[ 0 ] - tA[ 0 ] ), tA[ 1 ] + tShare * ( tB[ 1 ] - tA[ 1 ] ) } );
                }
            }
            Matrix< DDRMat > tPolygon( tPoints.size(), 2 );
            for ( uint iPoint = 0; iPoint < tPoints.size(); iPoint++ )
            {
                tPolygon( iPoint, 0 ) = tPoints[ iPoint ][ 0 ];
                tPolygon( iPoint, 1 ) = tPoints[ iPoint ][ 1 ];
            }
            return polygon_area( tPolygon, tPoints.size() );
        }

        void
        check( const Result& aResult )
        {
            REQUIRE( aResult.mDecomposed );
            CHECK( aResult.mNumInvertedCells == 0 );
            CHECK( aResult.mNumOpenEnds == 0 );
            CHECK( aResult.mNumMissingLinks == 0 );
            CHECK( aResult.mNumFalseLinks == 0 );
            real tArea = 0.0;
            for ( const auto& iArea : aResult.mAreas )
            {
                tArea += iArea.second;
            }
            CHECK( tArea == Approx( 1.0 ).epsilon( 1e-12 ) );
        }

        const Region gRightHalf = []( real aX, real, uint ) { return aX > 0.5; };
        const Region gCorner    = []( real aX, real aY, uint aPass ) { return aX > 0.5 + 0.25 * aPass and aY > 0.5; };
    }    // namespace multilevel_cut_test

    using namespace multilevel_cut_test;

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK multilevel cut off", "[XTK],[XTK_Multilevel_Cut]" )
    {
        if ( par_size() == 1 )
        {
            // without the option, cut cells on two levels are refused as before
            Square_Mesh tMesh( gRightHalf, 1 );
            CHECK_FALSE( cut( tMesh, { line( 0.5, 0.43, 0.3, 1.0 ) }, false ).mDecomposed );

            // with cut cells on one level, the option changes nothing
            for ( bool tMultilevel : { false, true } )
            {
                Result tResult = cut( tMesh, { line( 0.8, 0.5, 1.0, 0.1 ) }, tMultilevel );
                check( tResult );
                CHECK( tResult.mNumCutLevels == 1 );
                CHECK( tResult.mAreas[ 0 ] == Approx( area_behind_line( 0.8, 0.5, 1.0, 0.1 ) ).epsilon( 1e-12 ) );
            }
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK multilevel cut straight interface", "[XTK],[XTK_Multilevel_Cut]" )
    {
        if ( par_size() == 1 )
        {
            // lines through different points of the level change at x = 0.5, at different angles
            Square_Mesh tMesh( gRightHalf, 1 );
            for ( real tY : { 0.28, 0.375, 0.43, 0.61 } )
            {
                for ( real tSlope : { -0.7, -0.2, 0.0, 0.35, 0.9 } )
                {
                    CAPTURE( tY, tSlope );
                    Result tResult = cut( tMesh, { line( 0.5, tY, tSlope, 1.0 ) } );
                    check( tResult );
                    CHECK( tResult.mNumCutLevels == 2 );
                    CHECK( tResult.mNumLevelChangeLinks > 0 );
                    CHECK( tResult.mNumGhostFacets > 0 );
                    CHECK( tResult.mAreas[ 0 ] == Approx( area_behind_line( 0.5, tY, tSlope, 1.0 ) ).epsilon( 1e-12 ) );
                }
            }

            // three levels, with level changes along x and y
            Square_Mesh tCornerMesh( gCorner, 2 );
            for ( real tSlope : { 0.21, 0.9, 3.0 } )
            {
                CAPTURE( tSlope );
                Result tResult = cut( tCornerMesh, { line( 0.71, 0.63, tSlope, 1.0 ) } );
                check( tResult );
                CHECK( tResult.mNumCutLevels == 3 );
                CHECK( tResult.mAreas[ 0 ] == Approx( area_behind_line( 0.71, 0.63, tSlope, 1.0 ) ).epsilon( 1e-12 ) );
            }
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK multilevel cut curved interface", "[XTK],[XTK_Multilevel_Cut]" )
    {
        if ( par_size() == 1 )
        {
            Square_Mesh tMesh( gRightHalf, 1 );

            // circles across the level change; the second one is crossed twice inside a side of a coarse cell
            for ( const std::array< real, 3 >& tCircle : { std::array< real, 3 >{ 0.52, 0.47, 0.31 }, { 0.61, 0.39, 0.15 }, { 0.44, 0.63, 0.22 } } )
            {
                CAPTURE( tCircle );
                Result tResult = cut( tMesh, { circle( tCircle[ 0 ], tCircle[ 1 ], tCircle[ 2 ] ) } );
                check( tResult );
                CHECK( tResult.mNumCutLevels == 2 );
                CHECK( tResult.mNumLevelChangeLinks > 0 );
                CHECK( tResult.mAreas[ 0 ] == Approx( M_PI * tCircle[ 2 ] * tCircle[ 2 ] ).epsilon( 0.2 ) );
            }

            // the hanging vertex at ( 0.5, 0.375 ) is the only vertex inside this circle
            Result tResult = cut( tMesh, { circle( 0.505, 0.38, 0.05 ) } );
            check( tResult );
            CHECK( tResult.mNumCutLevels == 2 );
            CHECK( tResult.mAreas[ 0 ] > 0.0 );
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK multilevel cut several interfaces", "[XTK],[XTK_Multilevel_Cut]" )
    {
        if ( par_size() == 1 )
        {
            // a thin strip gives two separate pieces of the outer phases on the side of one coarse cell
            Square_Mesh tMesh( gRightHalf, 1 );
            Result      tStrip = cut( tMesh, { line( 0.5, 0.35, 0.1, 1.0 ), line( 0.5, 0.41, 0.15, 1.0 ) } );
            check( tStrip );
            CHECK( tStrip.mNumCutLevels == 2 );
            CHECK( tStrip.mAreas[ 0 ] == Approx( area_behind_line( 0.5, 0.35, 0.1, 1.0 ) ).epsilon( 1e-10 ) );

            // two interfaces that cross right on the level change, and a third one further away
            Result tCrossing = cut( tMesh, { line( 0.5, 0.43, 0.3, 1.0 ), line( 0.5, 0.43, -0.6, 1.0 ), circle( 0.6, 0.55, 0.3 ) } );
            check( tCrossing );
            CHECK( tCrossing.mAreas.size() > 4 );

            // quadratic basis
            Square_Mesh tQuadraticMesh( gRightHalf, 1, "2" );
            Result      tQuadratic = cut( tQuadraticMesh, { line( 0.5, 0.43, 0.3, 1.0 ) } );
            check( tQuadratic );
            CHECK( tQuadratic.mAreas[ 0 ] == Approx( area_behind_line( 0.5, 0.43, 0.3, 1.0 ) ).epsilon( 1e-12 ) );
        }
    }
}    // namespace moris::xtk
