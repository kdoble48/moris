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
#include "fn_norm.hpp"
#include "paths.hpp"

#include "cl_XTK_Model.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "cl_GEN_Combined_Fields.hpp"
#include "cl_GEN_Geometry_Engine.hpp"
#include "cl_GEN_Level_Set_Geometry.hpp"
#include "cl_GEN_Plane.hpp"
#include "cl_GEN_Scaled_Field.hpp"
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

    // ----------------------------------------------------------------------------------

    /**
     * A flat side of a shape, where the normal times the distance from a point on one axis is zero. This point is a design variable.
     */
    struct Side
    {
        Vector< real > mNormal;
        uint           mAxis;
        real           mPosition;
        bool           mIsPocket = false;
    };

    static Vector< Side >
    get_box_sides(
            const Vector< real >& aLowest,
            const Vector< real >& aHighest,
            bool                  aIsPocket = false )
    {
        Vector< Side > tSides;
        for ( uint iAxis = 0; iAxis < 3; iAxis++ )
        {
            Vector< real > tNormal( 3, 0.0 );
            tNormal( iAxis ) = 1.0;
            tSides.push_back( { tNormal, iAxis, aHighest( iAxis ), aIsPocket } );
            tNormal( iAxis ) = -1.0;
            tSides.push_back( { tNormal, iAxis, aLowest( iAxis ), aIsPocket } );
        }
        return tSides;
    }

    /**
     * Cuts a mesh of 4 x 4 x 4 unit cubes with shapes that have flat sides, and checks that each vertex on a shape moves so that it stays
     * on the sides that meet there.
     *
     * @param aShapes Sides of each shape. The design variables have the same order.
     * @param aIgnoredSides Design variables of sides that the vertices cannot follow
     * @return Number of vertices where three or more sides meet
     */
    static uint
    check_movement(
            const Vector< Vector< Side > >& aShapes,
            const Vector< uint >&           aIgnoredSides = {} )
    {
        Vector< real >                  tADVs( 50, 0.0 );
        Vector< Side >                  tSides;
        gen::Geometry_Engine_Parameters tParameters;
        for ( const Vector< Side >& iShape : aShapes )
        {
            Vector< std::shared_ptr< gen::Field > > tBody;
            Vector< std::shared_ptr< gen::Field > > tPocket;
            for ( const Side& iSide : iShape )
            {
                const uint tADV               = tSides.size();
                auto       tPoint             = [ & ]( uint aAxis ) { return aAxis == iSide.mAxis ? gen::ADV( tADVs, tADV ) : gen::ADV( 0.0 ); };
                tADVs( tADV )                 = iSide.mPosition;
                const Vector< real >& tNormal = iSide.mNormal;
                ( iSide.mIsPocket ? tPocket : tBody )
                        .push_back( std::make_shared< gen::Plane >( tPoint( 0 ), tPoint( 1 ), tPoint( 2 ), tNormal( 0 ), tNormal( 1 ), tNormal( 2 ) ) );
                tSides.push_back( iSide );
            }
            if ( tPocket.size() > 0 )
            {
                auto tOpening = std::make_shared< gen::Combined_Fields >( tPocket, false );
                tBody.push_back( std::make_shared< gen::Scaled_Field >( tOpening, gen::ADV( -1.0 ), "" ) );
            }
            gen::Level_Set_Parameters tShapeParameters;
            tShapeParameters.mCrispEdges = true;
            auto tField                  = std::make_shared< gen::Combined_Fields >( tBody, false );
            tParameters.mGeometries.push_back( std::make_shared< gen::Level_Set_Geometry >( tField, tShapeParameters ) );
        }

        std::unique_ptr< mtk::Interpolation_Mesh > tMesh( mtk::create_interpolation_mesh( mtk::MeshType::STK, "generated:4x4x4", nullptr ) );
        Geometry_Engine_With_Nodes                 tGeometryEngine( tMesh.get(), tParameters );
        Model                                      tModel( 3, tMesh.get(), &tGeometryEngine );
        Vector< enum Subdivision_Method >          tMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_HEX8, Subdivision_Method::C_HIERARCHY_TET4 };
        tModel.decompose( tMethods );

        gen::Node_Manager& tNodeManager = tGeometryEngine.get_node_manager();
        uint               tNumCorners  = 0;
        for ( uint iNode = 0; iNode < tNodeManager.get_total_number_of_nodes(); iNode++ )
        {
            Matrix< DDRMat > tPoint( 1, 3 );
            for ( uint iAxis = 0; iAxis < 3; iAxis++ )
            {
                tPoint( iAxis ) = tNodeManager.get_node_coordinate_value( iNode, iAxis );
            }

            // Get the sides at this vertex
            Vector< uint > tSidesAtVertex;
            uint           tSide = 0;
            for ( uint iShape = 0; iShape < aShapes.size(); iShape++ )
            {
                Vector< real > tValues;
                real           tPocketValue = -MORIS_REAL_MAX;
                for ( const Side& iSide : aShapes( iShape ) )
                {
                    tValues.push_back( -iSide.mNormal( iSide.mAxis ) * iSide.mPosition );
                    for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                    {
                        tValues.back() += iSide.mNormal( iAxis ) * tPoint( iAxis );
                    }
                    bool tIsIgnored = std::find( aIgnoredSides.begin(), aIgnoredSides.end(), tSide + tValues.size() - 1 ) != aIgnoredSides.end();
                    tPocketValue    = iSide.mIsPocket and not tIsIgnored ? std::max( tPocketValue, tValues.back() ) : tPocketValue;
                }
                auto tShape       = std::dynamic_pointer_cast< gen::Level_Set_Geometry >( tParameters.mGeometries( iShape ) );
                bool tHasPocket   = tPocketValue > -MORIS_REAL_MAX;
                bool tIsOnSurface = std::abs( tShape->get_field_value_at_point_exact( tPoint ) ) < 1e-12
                                and ( not tHasPocket or tPocketValue > -1e-12 );
                for ( uint iSide = 0; iSide < tValues.size(); iSide++, tSide++ )
                {
                    bool tCanBeFollowed = not aShapes( iShape )( iSide ).mIsPocket or std::abs( tPocketValue ) < 1e-12;
                    if ( tIsOnSurface and tCanBeFollowed and std::abs( tValues( iSide ) ) < 1e-12
                            and std::find( aIgnoredSides.begin(), aIgnoredSides.end(), tSide ) == aIgnoredSides.end() )
                    {
                        tSidesAtVertex.push_back( tSide );
                    }
                }
            }
            if ( tSidesAtVertex.size() == 0 )
            {
                continue;
            }
            tNumCorners += tSidesAtVertex.size() > 2;

            // Get its movement for each design variable
            CAPTURE( iNode, tPoint( 0 ), tPoint( 1 ), tPoint( 2 ), tSidesAtVertex.data() );
            REQUIRE( tNodeManager.node_depends_on_advs( iNode ) );
            Matrix< DDRMat > tColumns;
            Matrix< DDRMat > tIdentity;
            eye( 3, 3, tIdentity );
            tNodeManager.append_dcoordinate_dadv_from_derived_node( iNode, tColumns, tIdentity );
            Vector< sint > tADVIds = tNodeManager.get_coordinate_determining_adv_ids_from_derived_node( iNode );
            REQUIRE( tColumns.n_cols() == tADVIds.size() );
            Matrix< DDRMat > tMovement( 3, tSides.size(), 0.0 );
            for ( uint iColumn = 0; iColumn < tADVIds.size(); iColumn++ )
            {
                for ( uint iAxis = 0; iAxis < 3 and tADVIds( iColumn ) >= 0; iAxis++ )
                {
                    tMovement( iAxis, tADVIds( iColumn ) ) += tColumns( iAxis, iColumn );
                }
            }
            if ( tSidesAtVertex.size() > 2 )
            {
                CHECK( tMovement.max() < 5.0 );
                CHECK( tMovement.min() > -5.0 );
            }

            // It cannot stay on more than three sides
            uint tNumFollowed = 0;
            for ( uint iSide : tSidesAtVertex )
            {
                real tLargestError = 0.0;
                for ( uint iADV = 0; iADV < tSides.size(); iADV++ )
                {
                    real tChange = iADV == iSide ? -tSides( iSide ).mNormal( tSides( iSide ).mAxis ) : 0.0;
                    for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                    {
                        tChange += tSides( iSide ).mNormal( iAxis ) * tMovement( iAxis, iADV );
                    }
                    tLargestError = std::max( tLargestError, std::abs( tChange ) );
                }
                tNumFollowed += tLargestError < 1e-6;
            }
            CHECK( tNumFollowed == std::min< uint >( tSidesAtVertex.size(), 3 ) );

            // It stays on the sides of the mesh
            for ( uint iAxis = 0; iAxis < 3; iAxis++ )
            {
                if ( tPoint( iAxis ) < 1e-12 or tPoint( iAxis ) > 4.0 - 1e-12 )
                {
                    CHECK( norm( tMovement.get_row( iAxis ) ) < 1e-8 );
                }
            }
        }
        return tNumCorners;
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "Vertices on sharp edges move with all sides", "[XTK] [XTK_VERTICES_ON_SHARP_EDGES]" )
    {
        if ( par_size() == 1 )
        {
            SECTION( "Pocket with walls of the same thickness" )
            {
                // The edges of the body and of the pocket are in the same cells, and the planes between their sides are the same
                Vector< Side > tSides = get_box_sides( { 0.35, 0.25, 0.3 }, { 2.9, 2.8, 2.6 } );
                tSides.append( get_box_sides( { 0.95, 0.85, 1.3 }, { 2.3, 2.2, 4.0 }, true ) );
                CHECK( check_movement( { tSides } ) == 16 );
            }

            SECTION( "Box with its edges on grid lines" )
            {
                CHECK( check_movement( { get_box_sides( { 1.0, 1.0, 1.0 }, { 3.0, 3.0, 3.0 } ) } ) == 8 );
            }

            SECTION( "Box that sticks out of the mesh" )
            {
                CHECK( check_movement( { get_box_sides( { -1.0, 0.7, 1.0 }, { 5.0, 3.0, 2.2 } ) } ) == 0 );
            }

            SECTION( "Corner with four sides" )
            {
                Vector< Side > tSides = { { { 1.0, 0.0, 1.0 }, 0, 3.9 }, { { -1.0, 0.0, 1.0 }, 0, -0.9 }, { { 0.0, 1.0, 1.0 }, 1, 3.9 } };
                tSides.append( { { { 0.0, -1.0, 1.0 }, 1, -0.9 }, { { 0.0, 0.0, -1.0 }, 2, 1.3 } } );
                CHECK( check_movement( { tSides } ) == 5 );
            }

            SECTION( "Side that the surface does not follow" )
            {
                // The pocket ends at the height of the body, so its upper side only touches the surface
                Vector< Side > tSides = get_box_sides( { 0.35, 0.25, 0.3 }, { 2.9, 2.8, 2.6 } );
                tSides.append( get_box_sides( { 0.95, 0.75, 1.3 }, { 2.3, 2.1, 2.6 }, true ) );
                check_movement( { tSides }, { 10 } );
            }

            SECTION( "Two shapes that share a side" )
            {
                // The vertices on both stay on the one that is cut first
                Vector< Side > tFirst  = get_box_sides( { 0.35, 0.25, 0.3 }, { 1.6, 2.8, 2.6 } );
                Vector< Side > tSecond = get_box_sides( { 1.6, 0.25, 0.3 }, { 2.7, 2.8, 2.6 } );
                check_movement( { tFirst, tSecond }, { 7, 8, 9, 10, 11 } );
            }
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "Vertices on a surface mesh move with it", "[XTK] [XTK_VERTICES_ON_SURFACE_MESH]" )
    {
        if ( par_size() == 1 )
        {
            // A cube from 1 to 3 has all sides on faces of the mesh. Moved by 0.3 in x, two of its sides cut the cells.
            const real tOffset = GENERATE( 1.0, 1.3 );

            // The variables are the translation, the rotation about the z axis and the size
            Submodule_Parameter_Lists tParameterLists( "GEOMETRIES" );
            tParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tParameterLists.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/cube_blender.obj" );
            tParameterLists.set( "translation_x", 0.0, tOffset, 2.0 );
            tParameterLists.set( "translation_y", 0.0, 1.0, 2.0 );
            tParameterLists.set( "translation_z", 0.0, 1.0, 2.0 );
            tParameterLists.set( "rotation_z", -1.0, 0.0, 1.0 );
            tParameterLists.set( "uniform_scale", 1.0, 2.0, 3.0 );
            const Vector< real > tLowest  = { tOffset, 1.0, 1.0 };
            const Vector< real > tHighest = { tOffset + 2.0, 3.0, 3.0 };

            std::unique_ptr< mtk::Interpolation_Mesh > tMesh( mtk::create_interpolation_mesh( mtk::MeshType::STK, "generated:4x4x4", nullptr ) );
            gen::ADV_Manager                           tADVManager;
            gen::Design_Factory                        tDesignFactory( tParameterLists, tADVManager );
            gen::Geometry_Engine_Parameters            tParameters;
            tParameters.mADVManager = tADVManager;
            tParameters.mGeometries = tDesignFactory.get_geometries();
            Geometry_Engine_With_Nodes        tGeometryEngine( tMesh.get(), tParameters );
            Model                             tModel( 3, tMesh.get(), &tGeometryEngine );
            Vector< enum Subdivision_Method > tMethods = { Subdivision_Method::NC_REGULAR_SUBDIVISION_HEX8, Subdivision_Method::C_HIERARCHY_TET4 };
            tModel.decompose( tMethods );

            // Every vertex on the cube moves with all sides that it lies on
            gen::Node_Manager& tNodeManager = tGeometryEngine.get_node_manager();
            uint               tNumCorners  = 0;
            for ( uint iNode = 0; iNode < tNodeManager.get_total_number_of_nodes(); iNode++ )
            {
                Vector< real > tPoint( 3 );
                Vector< uint > tSideAxes;
                bool           tIsInBox = true;
                for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                {
                    tPoint( iAxis ) = tNodeManager.get_node_coordinate_value( iNode, iAxis );
                    tIsInBox        = tIsInBox and tPoint( iAxis ) > tLowest( iAxis ) - 1e-10 and tPoint( iAxis ) < tHighest( iAxis ) + 1e-10;
                    if ( std::abs( tPoint( iAxis ) - tLowest( iAxis ) ) < 1e-10 or std::abs( tPoint( iAxis ) - tHighest( iAxis ) ) < 1e-10 )
                    {
                        tSideAxes.push_back( iAxis );
                    }
                }
                if ( not tIsInBox or tSideAxes.size() == 0 )
                {
                    continue;
                }
                tNumCorners += tSideAxes.size() == 3;

                REQUIRE( tNodeManager.node_depends_on_advs( iNode ) );
                Matrix< DDRMat > tColumns;
                Matrix< DDRMat > tIdentity;
                eye( 3, 3, tIdentity );
                tNodeManager.append_dcoordinate_dadv_from_derived_node( iNode, tColumns, tIdentity );
                Vector< sint >   tADVIds = tNodeManager.get_coordinate_determining_adv_ids_from_derived_node( iNode );
                Matrix< DDRMat > tMovement( 3, 5, 0.0 );
                for ( uint iColumn = 0; iColumn < tADVIds.size(); iColumn++ )
                {
                    for ( uint iAxis = 0; iAxis < 3; iAxis++ )
                    {
                        tMovement( iAxis, tADVIds( iColumn ) ) += tColumns( iAxis, iColumn );
                    }
                }

                const real       tX                = tPoint( 0 ) - tLowest( 0 );
                const real       tY                = tPoint( 1 ) - tLowest( 1 );
                const real       tZ                = tPoint( 2 ) - tLowest( 2 );
                Matrix< DDRMat > tExpectedMovement = { { 1.0, 0.0, 0.0, -tY, 0.5 * tX }, { 0.0, 1.0, 0.0, tX, 0.5 * tY }, { 0.0, 0.0, 1.0, 0.0, 0.5 * tZ } };
                for ( uint iAxis : tSideAxes )
                {
                    CHECK( norm( tMovement.get_row( iAxis ) - tExpectedMovement.get_row( iAxis ) ) < 1e-8 );
                }
            }
            CHECK( tNumCorners == ( tOffset == 1.0 ? 8 : 0 ) );
        }
    }
}    // namespace moris::xtk
