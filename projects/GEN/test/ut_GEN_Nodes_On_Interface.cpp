/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Nodes_On_Interface.cpp
 *
 */

#include "catch.hpp"
#include "fn_eye.hpp"
#include "fn_check_equal.hpp"
#include "paths.hpp"

#include "cl_GEN_Design_Factory.hpp"
#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "cl_GEN_PDV_Host_Manager.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "fn_PRM_GEN_Parameters.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    /**
     * Creates a geometry engine with the geometries of a parameter list.
     */
    static std::unique_ptr< Geometry_Engine_Test > create_engine(
            mtk::Interpolation_Mesh*         aMesh,
            const Submodule_Parameter_Lists& aParameterLists )
    {
        ADV_Manager                tADVManager;
        Design_Factory             tDesignFactory( aParameterLists, tADVManager );
        Geometry_Engine_Parameters tParameters;
        tParameters.mADVManager = tADVManager;
        tParameters.mGeometries = tDesignFactory.get_geometries();
        return std::make_unique< Geometry_Engine_Test >( aMesh, tParameters );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Creates a geometry engine with straight lines. Each line has two ADVs, the coordinates of a point on it.
     *
     * @param aMesh Background mesh
     * @param aLines For each line, the point and the normal
     * @param aRadius Radius of a fixed circle that touches the line y = 0 from below at x = 0 and is cut last. No circle if zero.
     */
    static std::unique_ptr< Geometry_Engine_Test > create_lines(
            mtk::Interpolation_Mesh*        aMesh,
            const Vector< Vector< real > >& aLines,
            real                            aRadius = 0.0 )
    {
        Submodule_Parameter_Lists tParameterLists( "FIELDS" );
        for ( const Vector< real >& iLine : aLines )
        {
            tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
            tParameterLists.set( "center_x", -1.0, iLine( 0 ), 1.0 );
            tParameterLists.set( "center_y", -1.0, iLine( 1 ), 1.0 );
            tParameterLists.set( "normal_x", iLine( 2 ) );
            tParameterLists.set( "normal_y", iLine( 3 ) );
        }
        if ( aRadius > 0.0 )
        {
            tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
            tParameterLists.set( "center_y", -aRadius );
            tParameterLists.set( "radius", aRadius );
        }

        return create_engine( aMesh, tParameterLists );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Goes through all edges of the mesh like XTK. The lines have to run through nodes of the mesh.
     */
    static void cut_mesh(
            Geometry_Engine_Test& aGeometryEngine,
            mtk::Mesh*            aMesh,
            uint                  aNumShapes )
    {
        const Vector< Matrix< DDRMat > > tCorners = { { { -1.0, -1.0 } }, { { 1.0, -1.0 } }, { { 1.0, 1.0 } }, { { -1.0, 1.0 } } };
        for ( uint iShape = 0; iShape < aNumShapes; iShape++ )
        {
            for ( uint iCell = 0; iCell < aMesh->get_num_elems(); iCell++ )
            {
                Matrix< IndexMat > tCellNodes = aMesh->get_nodes_connected_to_element_loc_inds( iCell );
                for ( uint iEdge = 0; iEdge < 4; iEdge++ )
                {
                    uint tFirst  = iEdge;
                    uint tSecond = ( iEdge + 1 ) % 4;
                    aGeometryEngine.queue_intersection(
                            tCellNodes( tFirst ),
                            tCellNodes( tSecond ),
                            tCorners( tFirst ),
                            tCorners( tSecond ),
                            { { (uint)tCellNodes( 0 ), (uint)tCellNodes( 1 ), (uint)tCellNodes( 2 ), (uint)tCellNodes( 3 ) } },
                            mtk::Geometry_Type::QUAD,
                            mtk::Interpolation_Order::LINEAR );

                    bool tFirstOnLine = aGeometryEngine.queued_intersection_first_parent_on_interface();
                    if ( tFirstOnLine != aGeometryEngine.queued_intersection_second_parent_on_interface() )
                    {
                        moris_index tNode = tCellNodes( tFirstOnLine ? tFirst : tSecond );
                        aGeometryEngine.move_node_with_queued_intersection(
                                tNode,
                                aMesh->get_glb_entity_id_from_entity_loc_index( tNode, mtk::EntityRank::NODE ),
                                aMesh->get_entity_owner( tNode, mtk::EntityRank::NODE ) );
                    }
                }
            }
            aGeometryEngine.advance_geometry_index();
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the derivatives of the node at given coordinates: a row for each direction and a column for each ADV.
     */
    static Matrix< DDRMat > get_node_movement(
            Geometry_Engine_Test& aGeometryEngine,
            real                  aX,
            real                  aY,
            uint                  aNumADVs )
    {
        Node_Manager&    tNodeManager = aGeometryEngine.get_node_manager();
        Matrix< DDRMat > tMovement( 2, aNumADVs, 0.0 );
        for ( uint iNode = 0; iNode < tNodeManager.get_total_number_of_nodes(); iNode++ )
        {
            if ( std::abs( tNodeManager.get_node_coordinate_value( iNode, 0 ) - aX ) < 1e-12 and std::abs( tNodeManager.get_node_coordinate_value( iNode, 1 ) - aY ) < 1e-12 )
            {
                REQUIRE( tNodeManager.node_depends_on_advs( iNode ) );
                Matrix< DDRMat > tDerivatives;
                Matrix< DDRMat > tIdentity;
                eye( 2, 2, tIdentity );
                tNodeManager.append_dcoordinate_dadv_from_derived_node( iNode, tDerivatives, tIdentity );
                Vector< sint > tADVIds = tNodeManager.get_coordinate_determining_adv_ids_from_derived_node( iNode );
                REQUIRE( tDerivatives.n_cols() == tADVIds.size() );
                for ( uint iColumn = 0; iColumn < tADVIds.size(); iColumn++ )
                {
                    // the ID of a constant is -1
                    if ( tADVIds( iColumn ) >= 0 )
                    {
                        tMovement( 0, tADVIds( iColumn ) ) += tDerivatives( 0, iColumn );
                        tMovement( 1, tADVIds( iColumn ) ) += tDerivatives( 1, iColumn );
                    }
                }
            }
        }
        return tMovement;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Nodes On Interface", "[gen], [pdv], [intersection], [nodes on interface]" )
    {
        // 2 x 2 background cells from -1 to 1
        std::unique_ptr< mtk::Interpolation_Mesh > tMesh( create_simple_mesh( 2, 2 ) );

        if ( par_size() == 1 )
        {
            SECTION( "Line through one node" )
            {
                // 0.3 ( x - x0 ) + ( y - y0 ) = 0 crosses the vertical grid line at y = y0 + 0.3 x0
                auto tGeometryEngine = create_lines( tMesh.get(), { { 0.0, 0.0, 0.3, 1.0 } } );
                cut_mesh( *tGeometryEngine, tMesh.get(), 1 );
                CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.0, 0.0, 2 ), Matrix< DDRMat >( { { 0.0, 0.0 }, { 0.3, 1.0 } } ), );
                CHECK( not tGeometryEngine->get_node_manager().node_depends_on_advs( 0 ) );
            }

            SECTION( "Two lines that cross at a node" )
            {
                // y = y0 and ( x - x1 ) - 0.4 ( y - y1 ) = 0 cross at x = x1 + 0.4 ( y0 - y1 )
                auto tGeometryEngine = create_lines( tMesh.get(), { { 0.0, 0.0, 0.0, 1.0 }, { 0.0, 0.0, 1.0, -0.4 } } );
                cut_mesh( *tGeometryEngine, tMesh.get(), 2 );
                CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.0, 0.0, 4 ), Matrix< DDRMat >( { { 0.0, 0.4, 1.0, -0.4 }, { 0.0, 1.0, 0.0, 0.0 } } ), );
                CHECK_EQUAL( get_node_movement( *tGeometryEngine, 1.0, 0.0, 4 ), Matrix< DDRMat >( { { 0.0, 0.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0, 0.0 } } ), );
            }

            SECTION( "Two lines at the same place" )
            {
                // The nodes stay on the line that was cut first
                auto tGeometryEngine = create_lines( tMesh.get(), { { 0.0, 0.0, 0.0, 1.0 }, { 0.0, 0.0, 0.0, 1.0 } } );
                cut_mesh( *tGeometryEngine, tMesh.get(), 2 );
                CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.0, 0.0, 4 ), Matrix< DDRMat >( { { 0.0, 0.0, 0.0, 0.0 }, { 0.0, 1.0, 0.0, 0.0 } } ), );
            }

            SECTION( "Circle that touches a line at a node" )
            {
                // The node follows the line and does not slide along it
                auto tGeometryEngine = create_lines( tMesh.get(), { { 0.0, 0.0, 0.0, 1.0 } }, 0.6 );
                cut_mesh( *tGeometryEngine, tMesh.get(), 2 );
                CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.0, 0.0, 2 ), Matrix< DDRMat >( { { 0.0, 0.0 }, { 0.0, 1.0 } } ), );
            }

            SECTION( "Line that leaves the mesh at a node" )
            {
                // ( x - x0 ) + 2 ( y - y0 ) = 0 crosses the upper side, where the node has to stay, at x = x0 + 2 y0 - 2
                auto tGeometryEngine = create_lines( tMesh.get(), { { 0.0, 1.0, 1.0, 2.0 } } );
                cut_mesh( *tGeometryEngine, tMesh.get(), 1 );
                CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.0, 1.0, 2 ), Matrix< DDRMat >( { { 1.0, 2.0 }, { 0.0, 0.0 } } ), );
            }
        }

        if ( par_size() == 1 )
        {
            SECTION( "Surface mesh" )
            {
                // The rhombus | x | + | y | = size / 2 has its corners or the middle of its sides at nodes. The variables are the
                // translation in x and y, the rotation and the size.
                const real                                 tSize = GENERATE( 1.0, 2.0 );
                std::unique_ptr< mtk::Interpolation_Mesh > tFineMesh( create_simple_mesh( 4, 4 ) );
                Submodule_Parameter_Lists                  tParameterLists( "FIELDS" );
                tParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
                tParameterLists.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj" );
                tParameterLists.set( "translation_x", -1.0, 0.0, 1.0 );
                tParameterLists.set( "translation_y", -1.0, 0.0, 1.0 );
                tParameterLists.set( "rotation_z", -1.0, 0.0, 1.0 );
                tParameterLists.set( "uniform_scale", 0.5, tSize, 4.0 );
                auto tGeometryEngine = create_engine( tFineMesh.get(), tParameterLists );
                cut_mesh( *tGeometryEngine, tFineMesh.get(), 1 );
                if ( tSize == 1.0 )
                {
                    CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.5, 0.0, 4 ), Matrix< DDRMat >( { { 1.0, 0.0, 0.0, 0.5 }, { 0.0, 1.0, 0.5, 0.0 } } ), );
                    CHECK_EQUAL( get_node_movement( *tGeometryEngine, 0.0, -0.5, 4 ), Matrix< DDRMat >( { { 1.0, 0.0, 0.5, 0.0 }, { 0.0, 1.0, 0.0, -0.5 } } ), );
                }
                else
                {
                    Matrix< DDRMat > tMovement = get_node_movement( *tGeometryEngine, 0.5, 0.5, 4 );
                    CHECK_EQUAL( Matrix< DDRMat >( tMovement.get_row( 0 ) + tMovement.get_row( 1 ) ), Matrix< DDRMat >( { { 1.0, 1.0, 0.0, 0.5 } } ), );
                }
            }
        }

        SECTION( "PDV IDs" )
        {
            // All three nodes at y = 0 move, on each process that has them
            auto tGeometryEngine = create_lines( tMesh.get(), { { 0.0, 0.0, 0.0, 1.0 } } );
            cut_mesh( *tGeometryEngine, tMesh.get(), 1 );

            std::unordered_map< moris_id, moris_index > tIdToIndex;
            for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
            {
                tIdToIndex[ tMesh->get_glb_entity_id_from_entity_loc_index( iNode, mtk::EntityRank::NODE ) ] = iNode;
            }
            auto tPDVHostManager = dynamic_cast< PDV_Host_Manager* >( tGeometryEngine->get_design_variable_interface() );
            tPDVHostManager->set_vertex_global_to_local_maps( tIdToIndex, tIdToIndex );
            Matrix< IdMat > tOtherProcesses( par_size() - 1, 1 );
            for ( sint iProcess = 0; iProcess < par_size() - 1; iProcess++ )
            {
                tOtherProcesses( iProcess ) = iProcess < par_rank() ? iProcess : iProcess + 1;
            }
            tPDVHostManager->set_communication_table( tOtherProcesses );
            tPDVHostManager->create_pdv_ids();

            CHECK( sum_all( tPDVHostManager->get_my_local_global_map().numel() ) == 6 );
            const Matrix< DDSMat >& tPDVIds = tPDVHostManager->get_my_local_global_overlapping_map();
            for ( uint iPDV = 0; iPDV < tPDVIds.numel(); iPDV++ )
            {
                CHECK( tPDVIds( iPDV ) >= 0 );
                CHECK( tPDVIds( iPDV ) < 6 );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
