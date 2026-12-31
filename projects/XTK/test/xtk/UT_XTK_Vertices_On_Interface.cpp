/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Vertices_On_Interface.cpp
 *
 */

#include "catch.hpp"
#include "fn_eye.hpp"

#include "cl_XTK_Model.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "cl_GEN_Geometry_Engine.hpp"
#include "fn_PRM_GEN_Parameters.hpp"

namespace moris::xtk
{
    class Geometry_Engine_With_Nodes : public gen::Geometry_Engine
    {
      public:
        using gen::Geometry_Engine::Geometry_Engine;

        gen::Node_Manager& get_node_manager()
        {
            return mNodeManager;
        }
    };

    TEST_CASE( "Vertices on the interface move with it", "[XTK] [XTK_VERTICES_ON_INTERFACE]" )
    {
        if ( par_size() == 1 )
        {
            // The plane 0.2 x + z = 2 contains two vertices of the mesh, the plane 0.2 x + z = 2.3 contains none
            real tHeight = GENERATE( 2.0, 2.3 );

            // One plane with its height as only ADV, alone or with a fixed plane at the same place that is cut before or after it
            Vector< bool > tIsFixed = GENERATE( Vector< bool >{ false }, Vector< bool >{ false, true }, Vector< bool >{ true, false } );

            Submodule_Parameter_Lists tParameterLists( "GEOMETRIES" );
            for ( bool iIsFixed : tIsFixed )
            {
                tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::PLANE ) );
                if ( iIsFixed )
                {
                    tParameterLists.set( "center_z", tHeight );
                }
                else
                {
                    tParameterLists.set( "center_z", 0.0, tHeight, 4.0 );
                }
                tParameterLists.set( "normal_x", 0.2 );
                tParameterLists.set( "normal_z", 1.0 );
            }

            std::unique_ptr< mtk::Interpolation_Mesh > tMesh( mtk::create_interpolation_mesh( mtk::MeshType::STK, "generated:1x1x4", nullptr ) );

            gen::ADV_Manager                tADVManager;
            gen::Design_Factory             tDesignFactory( tParameterLists, tADVManager );
            gen::Geometry_Engine_Parameters tParameters;
            tParameters.mADVManager = tADVManager;
            tParameters.mGeometries = tDesignFactory.get_geometries();
            Geometry_Engine_With_Nodes tGeometryEngine( tMesh.get(), tParameters );

            Model                             tModel( 3, tMesh.get(), &tGeometryEngine );
            Vector< enum Subdivision_Method > tMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_HEX8, Subdivision_Method::C_HIERARCHY_TET4 };
            tModel.decompose( tMethods );

            // Every vertex on the plane moves so that it stays on it
            gen::Node_Manager& tNodeManager     = tGeometryEngine.get_node_manager();
            uint               tNumMeshVertices = 0;
            for ( uint iNode = 0; iNode < tNodeManager.get_total_number_of_nodes(); iNode++ )
            {
                real tX         = tNodeManager.get_node_coordinate_value( iNode, 0 );
                real tZ         = tNodeManager.get_node_coordinate_value( iNode, 2 );
                bool tIsOnPlane = std::abs( 0.2 * tX + tZ - tHeight ) < 1e-10;
                REQUIRE( tNodeManager.node_depends_on_advs( iNode ) == tIsOnPlane );
                if ( tIsOnPlane )
                {
                    Matrix< DDRMat > tMovement;
                    Matrix< DDRMat > tIdentity;
                    eye( 3, 3, tIdentity );
                    tNodeManager.append_dcoordinate_dadv_from_derived_node( iNode, tMovement, tIdentity );

                    Vector< sint > tADVIds = tNodeManager.get_coordinate_determining_adv_ids_from_derived_node( iNode );
                    real           tRise   = 0.0;
                    for ( uint iColumn = 0; iColumn < tADVIds.size(); iColumn++ )
                    {
                        if ( tADVIds( iColumn ) == 0 )
                        {
                            tRise += 0.2 * tMovement( 0, iColumn ) + tMovement( 2, iColumn );
                        }
                    }
                    CHECK( tRise == Approx( 1.0 ) );
                    tNumMeshVertices += iNode < tMesh->get_num_nodes();
                }
            }
            CHECK( tNumMeshVertices == ( tHeight == 2.0 ? 2 : 0 ) );
        }
    }
}    // namespace moris::xtk
