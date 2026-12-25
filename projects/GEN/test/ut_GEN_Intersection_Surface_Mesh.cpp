/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Intersection_Surface_Mesh.cpp
 *
 */

#include "catch.hpp"
#include <cmath>
#include "fn_eye.hpp"
#include "paths.hpp"

#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "cl_GEN_PDV_Host_Manager.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "cl_GEN_Intersection_Node.hpp"

#include "fn_PRM_GEN_Parameters.hpp"

#include "cl_GEN_Background_Node.hpp"
#include "cl_GEN_Parent_Node.hpp"
#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#include "cl_GEN_ADV_Manager.hpp"
#include "fn_GEN_create_field.hpp"
#include "fn_trans.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Intersections", "[gen], [pdv], [intersection], [surface mesh intersection]" )
    {
        if ( par_size() == 1 )
        {
            real tEpsilon = 1e-9;

            // create surface mesh geometry
            Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
            tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj" );
            Surface_Mesh_Parameters                  tSurfaceMeshParameters( tParameters );
            Surface_Mesh_Geometry                    tSurfaceMesh( tSurfaceMeshParameters );
            std::shared_ptr< Surface_Mesh_Geometry > tSurfaceMeshPointer = std::make_shared< Surface_Mesh_Geometry >( tSurfaceMeshParameters );

            // initialize counter for nodes
            moris_index tNodeIndex = 0;

            // create base nodes with parent coordinates
            Matrix< DDRMat > tFirstParentGlobalCoordinates  = { { 0.2, 0.35 } };
            Matrix< DDRMat > tSecondParentGlobalCoordinates = { { 0.3, 0.15 } };

            Background_Node            tFirstBase( tNodeIndex++, tFirstParentGlobalCoordinates );
            Background_Node            tSecondBase( tNodeIndex++, tSecondParentGlobalCoordinates );
            Background_Node            tThirdBase( tNodeIndex++, { { 0.25, 0.15 } } );
            Background_Node            tFourthBase( tNodeIndex++, { { 0.1, 0.2 } } );
            Vector< Background_Node* >       tBackgroundNodes = { &tFirstBase, &tSecondBase, &tThirdBase, &tFourthBase };

            Matrix< DDRMat > tFirstParentParametricCoordinates  = { { -1.0, 1.0 } };
            Matrix< DDRMat > tSecondParentParametricCoordinates = { { 1.0, 1.0 } };

            Background_Node tBaseFirstParent( tNodeIndex++, tFirstParentGlobalCoordinates );
            Background_Node tBaseSecondParent( tNodeIndex++, tSecondParentGlobalCoordinates );

            Parent_Node tFirstParentNode( tBaseFirstParent, tFirstParentParametricCoordinates );
            Parent_Node tSecondParentNode( tBaseSecondParent, tSecondParentParametricCoordinates );

            // create the intersection node
            Intersection_Node* tIntersectionNode = tSurfaceMeshPointer->create_intersection_node(
                    tNodeIndex++,
                    tBackgroundNodes,
                    tFirstParentNode,
                    tSecondParentNode,
                    mtk::Geometry_Type::QUAD,
                    mtk::Interpolation_Order::LINEAR );

            // check the local coordinate
            real tLocalCoordinateExpected = 0.0;
            real tLocalCoordinate         = tIntersectionNode->get_local_coordinate();
            CHECK( abs( tLocalCoordinateExpected - tLocalCoordinate ) < tEpsilon );
        }
    }

    TEST_CASE( "Engine Surface Mesh Intersections", "[gen], [pdv], [intersection], [surface mesh geometry]," )
    {
        if ( par_size() == 1 )
        {
            // get root from environment
            std::string tMorisRoot = moris::get_base_moris_dir();

            // Create mesh
            mtk::Interpolation_Mesh* tMesh = create_simple_mesh( 2, 2 );

            // surface mesh
            Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
            tFieldParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
            tFieldParameterLists.set( "file_path", tMorisRoot + "projects/GEN/SDF/test/data/tetrahedron.obj" );

            // Create geometry engine
            Geometry_Engine_Parameters tGeometryEngineParameters;
            ADV_Manager tADVManager;
            Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
            tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
            Geometry_Engine tGeometryEngine( tMesh, tGeometryEngineParameters );
        }
    }
    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks the ADV sensitivities of an intersection node on a surface mesh against central finite differences.
     *
     * @param aParameters Surface mesh parameter list, with some shape variables set as design variables
     * @param aFirstParentCoordinates Global coordinates of the first parent node, outside of the surface mesh
     * @param aSecondParentCoordinates Global coordinates of the second parent node, inside of the surface mesh
     * @param aNumExpectedADVs Number of ADVs that the surface mesh must end up with
     * @param aMinNumNonzero Number of sensitivity entries that must be clearly nonzero
     * @param aUseRaycast If true, the intersection is computed by the geometry (raycast) and the sensitivities come
     * from an intersection node. If false, the intersection is computed in the test from the facets of the geometry,
     * and the sensitivities come from the geometry directly. FIXME: false is only needed in 3D, where
     * Surface_Mesh_Geometry::compute_intersection_local_coordinate() currently fails for row vector coordinates.
     */
    static void check_surface_mesh_intersection_sensitivities(
            const Parameter_List&   aParameters,
            const Matrix< DDRMat >& aFirstParentCoordinates,
            const Matrix< DDRMat >& aSecondParentCoordinates,
            uint                    aNumExpectedADVs,
            uint                    aMinNumNonzero,
            bool                    aUseRaycast = true )
    {
        // Create the ADVs the same way the design factory does
        ADV_Manager tADVManager;
        tADVManager.register_parameter_ids( get_active_parameter_ids( aParameters ) );
        Vector< sint > tLatticeIDs( Surface_Mesh_Geometry::get_num_lattice_advs( aParameters ) );
        for ( sint& iLatticeID : tLatticeIDs )
        {
            iLatticeID = Design_Variable( 0.0, 0.0, 1.0 ).get_id();
        }
        tADVManager.register_parameter_ids( tLatticeIDs );
        tADVManager.finalize_parameter_ids();
        uint tReservedADVs = tADVManager.mADVs.capacity();

        // Create surface mesh geometry with design variables
        Surface_Mesh_Geometry tSurfaceMesh( Surface_Mesh_Parameters( aParameters ), tADVManager );
        REQUIRE( tSurfaceMesh.depends_on_advs() );
        REQUIRE( tADVManager.mADVs.size() == aNumExpectedADVs );

        // The ADVs are referred to by pointer, so the ADV vector must not have been reallocated while they were created
        REQUIRE( tADVManager.mADVs.capacity() == tReservedADVs );
        REQUIRE( tSurfaceMesh.get_determining_adv_ids().size() == aNumExpectedADVs );

        // Parent nodes, and a full set of background nodes for a QUAD4 or HEX8 element. The parametric coordinates
        // and the other background nodes do not matter for this test: sensitivities only use the parent edge.
        uint                       tDimension = aFirstParentCoordinates.numel();
        Background_Node            tFirstBase( 0, aFirstParentCoordinates );
        Background_Node            tSecondBase( 1, aSecondParentCoordinates );
        Vector< Background_Node* > tBackgroundNodes( tDimension == 2 ? 4 : 8, &tSecondBase );
        tBackgroundNodes( 0 ) = &tFirstBase;
        Matrix< DDRMat > tFirstParametricCoordinates( 1, tDimension, -1.0 );
        Matrix< DDRMat > tSecondParametricCoordinates( 1, tDimension, 1.0 );
        Parent_Node      tFirstParentNode( tFirstBase, tFirstParametricCoordinates );
        Parent_Node      tSecondParentNode( tSecondBase, tSecondParametricCoordinates );

        // Local coordinate of the intersection for the current ADVs. The ADVs of the surface mesh point into the ADV
        // manager, so after changing a value there, import_advs() makes the surface follow.
        auto tGetLocalCoordinate = [ & ]() {
            tSurfaceMesh.import_advs( nullptr );
            if ( aUseRaycast )
            {
                return tSurfaceMesh.compute_intersection_local_coordinate( tBackgroundNodes, tFirstParentNode, tSecondParentNode );
            }

            // First intersection along the parent edge that is inside of a facet
            Deformation_Point tFirstParent{};
            Deformation_Point tSecondParent{};
            for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
            {
                tFirstParent[ iAxis ]  = aFirstParentCoordinates( iAxis );
                tSecondParent[ iAxis ] = aSecondParentCoordinates( iAxis );
            }
            real tFirstLocalCoordinate = MORIS_REAL_MAX;
            for ( uint iFacet = 0; iFacet < tSurfaceMesh.get_num_facets(); iFacet++ )
            {
                std::array< Deformation_Point, 3 > tFacetVertices{};
                Vector< mtk::Vertex* >             tVertices = tSurfaceMesh.get_facet( iFacet ).get_vertex_pointers();
                for ( uint iVertex = 0; iVertex < tDimension; iVertex++ )
                {
                    for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
                    {
                        tFacetVertices[ iVertex ][ iAxis ] = static_cast< sdf::Facet_Vertex* >( tVertices( iVertex ) )->get_coord( iAxis );
                    }
                }
                Edge_Facet_Intersection tFacetIntersection( tDimension, tFirstParent, tSecondParent, tFacetVertices );
                if ( tFacetIntersection.mExists
                        and tFacetIntersection.get_min_barycentric( tDimension ) >= 0.0
                        and std::abs( tFacetIntersection.mLocalCoordinate ) <= 1.0 )
                {
                    tFirstLocalCoordinate = std::min( tFirstLocalCoordinate, tFacetIntersection.mLocalCoordinate );
                }
            }
            return tFirstLocalCoordinate;
        };
        real tLocalCoordinate = tGetLocalCoordinate();
        REQUIRE( std::abs( tLocalCoordinate ) < 1.0 );

        // The facet search agrees with the raycast, and the derivative is declared valid
        uint                    tFacetIndex   = MORIS_UINT_MAX;
        Edge_Facet_Intersection tIntersection = tSurfaceMesh.find_intersected_facet(
                aFirstParentCoordinates,
                aSecondParentCoordinates,
                tLocalCoordinate,
                tFacetIndex );
        REQUIRE( tIntersection.mExists );
        CHECK( tIntersection.mLocalCoordinate == Approx( tLocalCoordinate ).margin( 1e-8 ) );
        CHECK( tIntersection.get_derivative_status( tDimension, 1e-3 ) == Intersection_Derivative_Status::VALID );

        // Analytic sensitivities
        Matrix< DDRMat > tSensitivities;
        Vector< sint >   tADVIDs;
        Matrix< DDRMat > tParentVector = aSecondParentCoordinates - aFirstParentCoordinates;
        if ( aUseRaycast )
        {
            // Through the intersection node
            Intersection_Node* tIntersectionNode = tSurfaceMesh.create_intersection_node(
                    2,
                    tBackgroundNodes,
                    tFirstParentNode,
                    tSecondParentNode,
                    tDimension == 2 ? mtk::Geometry_Type::QUAD : mtk::Geometry_Type::HEX,
                    mtk::Interpolation_Order::LINEAR );
            CHECK( tIntersectionNode->depends_on_advs() );
            Matrix< DDRMat > tIdentity = eye( tDimension, tDimension );
            tIntersectionNode->append_dcoordinate_dadv( tSensitivities, tIdentity );
            tADVIDs = tIntersectionNode->get_coordinate_determining_adv_ids();
            delete tIntersectionNode;
        }
        else
        {
            // Directly from the geometry, with the same formula as the intersection node
            tSensitivities = 0.5 * trans( tParentVector ) * tSurfaceMesh.get_dlocal_coordinate_dadvs( tFacetIndex, tIntersection );
            tADVIDs        = tSurfaceMesh.get_determining_adv_ids();
        }
        REQUIRE( tSensitivities.n_rows() == tDimension );
        REQUIRE( tSensitivities.n_cols() == aNumExpectedADVs );
        REQUIRE( tADVIDs.size() == aNumExpectedADVs );

        // Finite differences
        real tPerturbation = 1e-6;
        uint tNumNonzero   = 0;
        for ( uint iADV = 0; iADV < aNumExpectedADVs; iADV++ )
        {
            real& tADV      = tADVManager.mADVs( tADVIDs( iADV ) );
            real  tOriginal = tADV;
            tADV            = tOriginal + tPerturbation;
            real tPlus      = tGetLocalCoordinate();
            tADV            = tOriginal - tPerturbation;
            real tMinus     = tGetLocalCoordinate();
            tADV            = tOriginal;

            for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
            {
                real tFiniteDifference = 0.5 * tParentVector( iAxis ) * ( tPlus - tMinus ) / ( 2.0 * tPerturbation );
                CHECK( tSensitivities( iAxis, iADV ) == Approx( tFiniteDifference ).margin( 1e-6 ) );
                tNumNonzero += ( std::abs( tFiniteDifference ) > 1e-3 );
            }
        }

        // Make sure the comparison was not zero against zero
        CHECK( tNumNonzero >= aMinNumNonzero );

        // Back to the starting shape
        tGetLocalCoordinate();
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Shape Variables", "[gen], [pdv], [intersection], [surface mesh intersection]" )
    {
        if ( par_size() == 1 )
        {
            // Rhombus scaled by 2 about the origin and moved by (0.1, 0), all as constants
            Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
            tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj" );
            tParameters.set( "uniform_scale", Design_Variable( 2.0 ) );
            tParameters.set( "translation_x", Design_Variable( 0.1 ) );
            Surface_Mesh_Geometry tSurfaceMesh{ Surface_Mesh_Parameters( tParameters ) };
            CHECK( not tSurfaceMesh.depends_on_advs() );

            // The right corner is now at (1.1, 0)
            CHECK( tSurfaceMesh.get_geometric_region( 0, { { 1.05, 0.0 } } ) == Geometric_Region::NEGATIVE );
            CHECK( tSurfaceMesh.get_geometric_region( 0, { { 1.15, 0.0 } } ) == Geometric_Region::POSITIVE );
            CHECK( tSurfaceMesh.get_geometric_region( 0, { { -0.95, 0.0 } } ) == Geometric_Region::POSITIVE );
            CHECK( tSurfaceMesh.get_geometric_region( 0, { { -0.85, 0.0 } } ) == Geometric_Region::NEGATIVE );

            // Vertical edge at x = 0.6, from outside to inside, crosses the upper right side, which is now the line
            // x + y = 1.1, at y = 0.5
            Background_Node            tFirstBase( 0, { { 0.6, 0.8 } } );
            Background_Node            tSecondBase( 1, { { 0.6, 0.0 } } );
            Vector< Background_Node* > tBackgroundNodes = { &tFirstBase, &tSecondBase };
            Parent_Node                tFirstParentNode( tFirstBase, { { -1.0, -1.0 } } );
            Parent_Node                tSecondParentNode( tSecondBase, { { -1.0, 1.0 } } );
            real                       tLocalCoordinate = tSurfaceMesh.compute_intersection_local_coordinate( tBackgroundNodes, tFirstParentNode, tSecondParentNode );
            CHECK( tLocalCoordinate == Approx( -0.25 ) );

            // The surface keeps its new shape after the raycast has reset the object
            CHECK( tSurfaceMesh.get_geometric_region( 0, { { 1.05, 0.0 } } ) == Geometric_Region::NEGATIVE );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Intersection Sensitivities", "[gen], [pdv], [sensitivity], [surface mesh intersection]" )
    {
        if ( par_size() == 1 )
        {
            SECTION( "2D rigid motion, scale and stretch" )
            {
                Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
                tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj" );
                tParameters.set( "translation_x", Design_Variable( -1.0, 0.02, 1.0 ) );
                tParameters.set( "translation_y", Design_Variable( -1.0, -0.03, 1.0 ) );
                tParameters.set( "rotation_z", Design_Variable( -1.0, 0.1, 1.0 ) );
                tParameters.set( "uniform_scale", Design_Variable( 0.5, 1.1, 2.0 ) );
                tParameters.set( "stretch_x", Design_Variable( 0.5, 0.9, 2.0 ) );
                tParameters.set( "stretch_y", Design_Variable( 1.2 ) );
                tParameters.set( "deformation_center", Vector< real >( { 0.05, -0.02 } ) );
                check_surface_mesh_intersection_sensitivities( tParameters, { { 0.45, 0.45 } }, { { 0.1, 0.1 } }, 5, 5 );
            }

            SECTION( "2D with a constant control lattice" )
            {
                Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
                tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj" );
                tParameters.set( "translation_x", Design_Variable( -1.0, 0.02, 1.0 ) );
                tParameters.set( "rotation_z", Design_Variable( -1.0, -0.05, 1.0 ) );
                tParameters.set( "stretch_y", Design_Variable( 0.5, 1.05, 2.0 ) );
                tParameters.set( "lattice_cells", Vector< uint >( { 1, 1 } ) );
                tParameters.set( "lattice_min", Vector< real >( { -0.6, -0.6 } ) );
                tParameters.set( "lattice_max", Vector< real >( { 0.6, 0.6 } ) );
                tParameters.set( "lattice_displacements", Vector< real >( { 0.0, 0.0, 0.02, -0.01, 0.0, 0.03, 0.04, 0.02 } ) );
                check_surface_mesh_intersection_sensitivities( tParameters, { { 0.45, 0.45 } }, { { 0.1, 0.1 } }, 3, 3 );
            }

            SECTION( "2D with control lattice design variables" )
            {
                for ( const char* iBasis : { "linear", "bernstein" } )
                {
                    // 3 x 3 control points with 2 displacements each, plus one shared translation
                    Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
                    tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/rhombus.obj" );
                    tParameters.set( "translation_y", Design_Variable( -1.0, 0.02, 1.0 ) );
                    tParameters.set( "rotation_z", Design_Variable( 0.1 ) );
                    tParameters.set( "lattice_cells", Vector< uint >( { 2, 2 } ) );
                    tParameters.set( "lattice_min", Vector< real >( { -0.6, -0.7 } ) );
                    tParameters.set( "lattice_max", Vector< real >( { 0.8, 0.6 } ) );
                    tParameters.set( "lattice_basis", std::string( iBasis ) );
                    tParameters.set( "lattice_displacements", Vector< real >( { 0.0, 0.01, 0.02, -0.01, 0.0, 0.03, 0.04, 0.02, -0.02, 0.0, 0.01, 0.01, 0.03, -0.02, 0.0, 0.0, -0.01, 0.02 } ) );
                    tParameters.set( "lattice_displacement_lower_bound", -0.2 );
                    tParameters.set( "lattice_displacement_upper_bound", 0.2 );
                    CHECK( Surface_Mesh_Geometry::get_num_lattice_advs( tParameters ) == 18 );
                    check_surface_mesh_intersection_sensitivities( tParameters, { { 0.45, 0.45 } }, { { 0.1, 0.1 } }, 19, 9 );
                }
            }

            SECTION( "3D control lattice design variables, without the raycast" )
            {
                // 2 x 2 x 2 control points with 3 displacements each
                Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
                tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/tetrahedron.obj" );
                tParameters.set( "rotation_x", Design_Variable( 0.05 ) );
                tParameters.set( "lattice_cells", Vector< uint >( { 1, 1, 1 } ) );
                tParameters.set( "lattice_min", Vector< real >( { 0.4, 0.3, 0.3 } ) );
                tParameters.set( "lattice_max", Vector< real >( { 1.6, 1.4, 1.3 } ) );
                tParameters.set( "lattice_displacement_lower_bound", -0.2 );
                tParameters.set( "lattice_displacement_upper_bound", 0.2 );
                check_surface_mesh_intersection_sensitivities( tParameters, { { 1.9, 1.3, 0.95 } }, { { 1.0, 0.72, 0.61 } }, 24, 24, false );
            }

            SECTION( "3D rigid motion, scale and stretch, without the raycast" )
            {
                Parameter_List tParameters = prm::create_surface_mesh_geometry_parameter_list();
                tParameters.set( "file_path", moris::get_base_moris_dir() + "projects/GEN/SDF/test/data/tetrahedron.obj" );
                tParameters.set( "translation_x", Design_Variable( -1.0, 0.02, 1.0 ) );
                tParameters.set( "translation_y", Design_Variable( -1.0, -0.03, 1.0 ) );
                tParameters.set( "translation_z", Design_Variable( -1.0, 0.01, 1.0 ) );
                tParameters.set( "rotation_x", Design_Variable( -1.0, 0.05, 1.0 ) );
                tParameters.set( "rotation_y", Design_Variable( -1.0, -0.04, 1.0 ) );
                tParameters.set( "rotation_z", Design_Variable( -1.0, 0.03, 1.0 ) );
                tParameters.set( "stretch_x", Design_Variable( 0.5, 1.1, 2.0 ) );
                tParameters.set( "stretch_y", Design_Variable( 0.5, 0.95, 2.0 ) );
                tParameters.set( "stretch_z", Design_Variable( 0.5, 1.05, 2.0 ) );
                tParameters.set( "deformation_center", Vector< real >( { 1.0, 0.72, 0.61 } ) );
                check_surface_mesh_intersection_sensitivities( tParameters, { { 1.9, 1.3, 0.95 } }, { { 1.0, 0.72, 0.61 } }, 9, 9, false );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
