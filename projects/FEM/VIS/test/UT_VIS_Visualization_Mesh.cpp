/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_VIS_Visualization_Mesh.cpp
 *
 */

#include <set>

#include "catch.hpp"
#include "moris_typedefs.hpp"
#include "cl_Map.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "fn_equal_to.hpp"

#include "cl_HMR_Mesh_Interpolation.hpp"
#include "cl_HMR.hpp"
#include "cl_HMR_Background_Mesh.hpp"      //HMR/src
#include "cl_HMR_BSpline_Mesh_Base.hpp"    //HMR/src
#include "cl_HMR_Element.hpp"              //HMR/src
#include "cl_HMR_Factory.hpp"              //HMR/src
#include "cl_HMR_Field.hpp"
#include "cl_HMR_Lagrange_Mesh_Base.hpp"    //HMR/src
#include "cl_HMR_Parameters.hpp"            //HMR/src

#include "cl_MTK_Mesh_Factory.hpp"
#include "cl_MTK_Mesh_Tools.hpp"
#include "cl_MTK_Mesh_Data_Input.hpp"
#include "cl_MTK_Scalar_Field_Info.hpp"
#include "cl_MTK_Mesh.hpp"
#include "cl_MTK_Mesh_Manager.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "cl_MTK_Integration_Mesh.hpp"

#include "cl_XTK_Model.hpp"
#include "cl_XTK_Enriched_Integration_Mesh.hpp"
#include "cl_XTK_Enriched_Interpolation_Mesh.hpp"
#include "cl_GEN_Line.hpp"

#include "cl_VIS_Factory.hpp"
#include "cl_VIS_Output_Manager.hpp"

#include "cl_MTK_Writer_Exodus.hpp"
#include "cl_MTK_Reader_Exodus.hpp"

#define protected public
#define private public
#include "cl_VIS_Factory.hpp"
#include "cl_VIS_Visualization_Mesh.hpp"
#undef protected
#undef private

inline moris::real
PlaneVisTest( const moris::Matrix< moris::DDRMat >& aPoint )
{
    moris::real mXC = 0.11;
    moris::real mYC = 0.11;
    moris::real mNx = 1.0;
    moris::real mNy = 0.0;
    return ( mNx * ( aPoint( 0 ) - mXC ) + mNy * ( aPoint( 1 ) - mYC ) );
}

namespace moris::vis
{

    TEST_CASE( "Visualization Mesh Output", "[VIS],[Vizualization_Mesh_Output]" )
    {
        if ( par_size() == 1 )
        {
            std::string tFieldName = "Geometry";

            moris::uint tLagrangeMeshIndex = 0;

            moris::hmr::Parameters tParameters;

            tParameters.set_number_of_elements_per_dimension( 20, 10 );
            tParameters.set_domain_dimensions( 2, 1 );
            tParameters.set_domain_offset( -1, 0 );
            tParameters.set_bspline_truncation( true );

            tParameters.set_output_meshes( { { 0 } } );

            tParameters.set_lagrange_orders( { 1 } );
            tParameters.set_lagrange_patterns( { 0 } );

            tParameters.set_bspline_orders( { 1 } );
            tParameters.set_bspline_patterns( { 0 } );

            tParameters.set_create_side_sets( true );

            tParameters.set_refinement_buffer( 1 );
            tParameters.set_staircase_buffer( 1 );

            hmr::HMR tHMR( tParameters );

            std::shared_ptr< moris::hmr::Mesh > tMesh = tHMR.create_mesh( tLagrangeMeshIndex );

            // create field
            std::shared_ptr< moris::hmr::Field > tPlaneField = tMesh->create_field( tFieldName, tLagrangeMeshIndex );

            tPlaneField->evaluate_scalar_function( PlaneVisTest );

            for ( uint k = 0; k < 2; ++k )
            {
                tHMR.flag_surface_elements_on_working_pattern( tPlaneField );
                tHMR.perform_refinement_based_on_working_pattern( 0 );
                tPlaneField->evaluate_scalar_function( PlaneVisTest );
            }

            tHMR.finalize();

            //                tHMR.save_to_exodus( 0, "./xtk_exo/xtk_hmr_2d_enr_ip2.e" );

            hmr::Interpolation_Mesh_HMR* tInterpMesh = tHMR.create_interpolation_mesh( tLagrangeMeshIndex );

            auto                                       tField          = std::make_shared< moris::gen::Line >( 0.11, 0.11, 1.0, 0.0 );
            Vector< std::shared_ptr< gen::Geometry > > tGeometryVector = { std::make_shared< gen::Level_Set_Geometry >( tField ) };

            size_t                                 tModelDimension = 2;
            moris::gen::Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = tGeometryVector;
            moris::gen::Geometry_Engine tGeometryEngine( tInterpMesh, tGeometryEngineParameters );

            xtk::Model tXTKModel( tModelDimension, tInterpMesh, &tGeometryEngine );
            tXTKModel.mVerbose = false;

            // Specify decomposition Method and Cut Mesh ---------------------------------------
            Vector< enum Subdivision_Method > tDecompositionMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_QUAD4, Subdivision_Method::C_TRI3 };
            tXTKModel.decompose( tDecompositionMethods );

            tXTKModel.perform_basis_enrichment( mtk::EntityRank::BSPLINE, 0 );

            xtk::Enriched_Interpolation_Mesh& tEnrInterpMesh = tXTKModel.get_enriched_interp_mesh();
            xtk::Enriched_Integration_Mesh&   tEnrIntegMesh  = tXTKModel.get_enriched_integ_mesh();

            // place the pair in mesh manager
            std::shared_ptr< mtk::Mesh_Manager > tMeshManager = std::make_shared< mtk::Mesh_Manager >();
            tMeshManager->register_mesh_pair( &tEnrInterpMesh, &tEnrIntegMesh );

            // with and without the void side of the cut cells, every vertex in the output belongs to a cell
            for ( VIS_Mesh_Type tMeshType : { VIS_Mesh_Type::STANDARD,
                          VIS_Mesh_Type::STANDARD_WITH_OVERLAP,
                          VIS_Mesh_Type::FULL_DISCONTINUOUS,
                          VIS_Mesh_Type::FULL_DISCONTINUOUS_WITH_OVERLAP } )
            {
                Output_Data tOutputData;
                tOutputData.mMeshType = tMeshType;
                tOutputData.mSetNames = { "HMR_dummy_n_p0", "HMR_dummy_c_p0" };

                VIS_Factory tVisFactory( tMeshManager, 0 );
                mtk::Mesh*  tVisMesh = tVisFactory.create_visualization_mesh( tOutputData );

                std::set< moris_index > tVerticesOnCells;
                for ( const std::string& tSetName : tOutputData.mSetNames )
                {
                    for ( const mtk::Cell* tCell : tVisMesh->get_set_cells( tSetName ) )
                    {
                        for ( const mtk::Vertex* tVertex : tCell->get_vertex_pointers() )
                        {
                            tVerticesOnCells.insert( tVertex->get_index() );
                        }
                    }
                }

                CHECK( tVisMesh->get_num_nodes() > 0 );
                CHECK( tVisMesh->get_num_nodes() == tVerticesOnCells.size() );

                delete tVisMesh;
            }

            delete tInterpMesh;
        }
    }
}    // namespace moris::vis
