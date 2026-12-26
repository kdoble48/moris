/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Named_CAD_Faces.cpp
 *
 * A bar from an .obj file, tilted against the grid. Its faces have names in the file: held, loaded and sides. Each name
 * gives a side set, so the support and the load are put on faces by name. The bar has no lateral contraction, so the
 * strain energy is exactly F^2 * L / ( 2 * E * A ).
 */

#include <string>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "parameters.hpp"
#include "paths.hpp"

// position of the background mesh, set by the test. The moris program does not have it and takes the first position.
extern moris::uint gCaseIndex __attribute__( ( weak ) );

extern "C" {

namespace moris
{

    void
    Func_Const(
            Matrix< DDRMat >&                  aPropMatrix,
            Vector< Matrix< DDRMat > >&        aParameters,
            fem::Field_Interpolator_Manager*   aFIManager )
    {
        aPropMatrix = aParameters( 0 );
    }

    bool
    Output_Criterion( tsa::Time_Solver* aTimeSolver )
    {
        return true;
    }

    // Total force of 1000 along the axis of the tilted bar
    const std::string tForce = "925.416578398323;336.824088833465;-173.648177666930";

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", false );
    }

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // at these positions, both faces of some sharp edges reach into grid cells that the edge itself does not pass through
        const Vector< Vector< uint > > tNumbersOfElements = {
            { 12, 8, 6 }, { 18, 12, 9 }, { 24, 16, 12 }, { 18, 12, 9 }, { 12, 8, 6 }, { 18, 12, 9 }
        };
        const Vector< Vector< real > > tOffsets = {
            { 0.03, 0.01, 0.02 },
            { 0.05, 0.05, 0.05 },
            { 0.05, 0.05, 0.05 },
            { 0.04762, 0.05391, 0.06128 },
            { 0.05030, 0.04036, 0.02067 },
            { 0.03842, 0.01536, 0.06608 }
        };
        const uint tCase = &gCaseIndex ? gCaseIndex : 0;
        aParameterLists.set( "number_of_elements_per_dimension", tNumbersOfElements( tCase ) );
        aParameterLists.set( "domain_dimensions", Vector< real >{ 1.5, 1.0, 0.8 } );
        aParameterLists.set( "domain_offset", tOffsets( tCase ) );
        aParameterLists.set( "refinement_buffer", 1 );
        aParameterLists.set( "staircase_buffer", 1 );
        aParameterLists.set( "pattern_initial_refinement", Vector< uint >{ 0 } );

        aParameterLists( HMR::LAGRANGE_MESHES ).add_parameter_list();
        aParameterLists.set( "order", 1 );

        aParameterLists( HMR::BSPLINE_MESHES ).add_parameter_list();
        aParameterLists.set( "orders", Vector< uint >{ 1 } );
    }

    void
    XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "enrich_mesh_indices", "0" );
    }

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // Phase 0 is the bar (inside of the closed surface), phase 1 is empty.
        // named_faces makes a side set for every group of the file, crisp_edges cuts the mesh along the edges between them.
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
        aParameterLists.set( "file_path", get_base_moris_dir() + "/projects/EXA/structure/linear/Named_CAD_Faces/Bar.obj" );
        aParameterLists.set( "crisp_edges", true );
        aParameterLists.set( "named_faces", true );
    }

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // Boundary conditions name mesh sets directly instead of phases.
        aParameterLists.hack_for_legacy_fem();

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropYoungs" );
        aParameterLists.set( "function_parameters", "69000000000.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropPoisson" );
        aParameterLists.set( "function_parameters", "0.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "CMElastic" );
        aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY,UZ", "Displacement" ) );
        aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_LIN_ISO );
        aParameterLists.set( "properties", "PropYoungs,YoungsModulus;PropPoisson,PoissonRatio" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGBulk" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_BULK );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,ElastLinIso" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p0,HMR_dummy_c_p0" );

        // Total force on the face with the name loaded
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropForce" );
        aParameterLists.set( "value_function", "Func_Const" );
        aParameterLists.set( "function_parameters", tForce );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGForce" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropForce,Traction" );
        aParameterLists.set( "load_area_IQI", "IQIAreaLoaded" );
        aParameterLists.set( "mesh_set_names", "iside_b0_0_b1_1_loaded" );

        // The face with the name held does not move
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropFixed" );
        aParameterLists.set( "value_function", "Func_Const" );
        aParameterLists.set( "function_parameters", "0.0;0.0;0.0" );

        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "SPNitsche" );
        aParameterLists.set( "function_parameters", "100.0" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
        aParameterLists.set( "leader_properties", "PropYoungs,Material" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGHeld" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_DIRICHLET_UNSYMMETRIC_NITSCHE );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropFixed,Dirichlet" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,ElastLinIso" );
        aParameterLists.set( "stabilization_parameters", "SPNitsche,DirichletNitsche" );
        aParameterLists.set( "mesh_set_names", "iside_b0_0_b1_1_held" );

        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "SPGhost" );
        aParameterLists.set( "function_parameters", "0.01" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
        aParameterLists.set( "leader_properties", "PropYoungs,Material" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGGhost" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "follower_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "stabilization_parameters", "SPGhost,GhostSP" );
        aParameterLists.set( "mesh_set_names", "ghost_p0" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropUnit" );
        aParameterLists.set( "function_parameters", "1.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUX" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 0 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p0,HMR_dummy_c_p0" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUY" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 1 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p0,HMR_dummy_c_p0" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUZ" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 2 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p0,HMR_dummy_c_p0" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIStrainEnergy" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::STRAIN_ENERGY );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,Elast" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p0,HMR_dummy_c_p0" );

        // The areas of the three named faces, and of the whole surface
        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIAreaHeld" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "iside_b0_0_b1_1_held" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIAreaLoaded" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "iside_b0_0_b1_1_loaded" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIAreaSides" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "iside_b0_0_b1_1_sides" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIAreaSurface" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "iside_b0_0_b1_1" );

        aParameterLists( FEM::COMPUTATION );
    }

    void
    SOLParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );
        aParameterLists.set( "Solver_Type", "Amesos_Klu" );

        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", true );
        aParameterLists.set( "NLA_rel_res_norm_drop", 1.0 );
        aParameterLists.set( "NLA_max_iter", 1 );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY,UZ" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY,UZ" );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "Output_Criterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    void
    MSIParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "UX", 0 );
        aParameterLists.set( "UY", 0 );
        aParameterLists.set( "UZ", 0 );
    }

    void
    VISParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "Named_CAD_Faces.exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names",
                "HMR_dummy_n_p0,HMR_dummy_c_p0,iside_b0_0_b1_1,iside_b0_0_b1_1_held,iside_b0_0_b1_1_loaded,iside_b0_0_b1_1_sides" );
        aParameterLists.set( "Field_Names", "UX,UY,UZ,STRAIN_ENERGY,AREA_HELD,AREA_LOADED,AREA_SIDES,AREA_SURFACE" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,NODAL,GLOBAL,GLOBAL,GLOBAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "IQIUX,IQIUY,IQIUZ,IQIStrainEnergy,IQIAreaHeld,IQIAreaLoaded,IQIAreaSides,IQIAreaSurface" );
        aParameterLists.set( "Save_Frequency", 1 );
    }

    void
    MORISGENERALParameterList( Module_Parameter_Lists& aParameterLists )
    {
    }

}    // namespace moris
}
