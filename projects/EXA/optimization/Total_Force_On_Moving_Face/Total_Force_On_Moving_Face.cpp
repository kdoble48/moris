/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Total_Force_On_Moving_Face.cpp
 *
 * A plate on an elastic foundation, pushed by a total force on the wall of a round hole. The radius and the position
 * of the hole are design variables, so the loaded area changes with the design, but the force must not. The foundation
 * carries the whole load, so its reaction, the integral of k * u, equals the applied force for any mesh. The same wall
 * also has a pressure, a load per area, and the end of the plate has a second total force.
 */

#include <string>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "parameters.hpp"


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

    // Loads and foundation stiffness
    const std::string tWallForce  = "1000.0;0.0;0.0";    // total force on the wall of the hole
    const std::string tEndForce   = "0.0;500.0;0.0";     // total force on the end of the plate
    const std::string tFoundation = "1.0E10";

    // Criteria: strain energy, integrals of the displacements UX and UY, area of the hole wall, area of the end.
    // The constraints are the reactions of the foundation in x and y, and the area of the hole wall.
    const real tEnergyScale     = 1.0E7;
    const real tReactionScale   = 1.0E10;
    const uint tNumConstraints  = 3;

    Matrix< DDSMat >
    get_constraint_types()
    {
        return Matrix< DDSMat >( tNumConstraints, 1, 1 );
    }

    Matrix< DDRMat >
    compute_objectives( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return { { tEnergyScale * aCriteria( 0 ) } };
    }

    Matrix< DDRMat >
    compute_constraints( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return { { tReactionScale * aCriteria( 1 ) }, { tReactionScale * aCriteria( 2 ) }, { aCriteria( 3 ) } };
    }

    Matrix< DDRMat >
    compute_dobjective_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    Matrix< DDRMat >
    compute_dobjective_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return { { tEnergyScale, 0.0, 0.0, 0.0, 0.0 } };
    }

    Matrix< DDRMat >
    compute_dconstraint_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( tNumConstraints, aADVs.size(), 0.0 );
    }

    Matrix< DDRMat >
    compute_dconstraint_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return {
            { 0.0, tReactionScale, 0.0, 0.0, 0.0 },
            { 0.0, 0.0, tReactionScale, 0.0, 0.0 },
            { 0.0, 0.0, 0.0, 1.0, 0.0 }
        };
    }

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", true );
        aParameterLists.set( "problem", "user_defined" );
        aParameterLists.set( "library", "./Total_Force_On_Moving_Face.so" );

        aParameterLists( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::SWEEP );
        aParameterLists.set( "hdf5_path", "Total_Force_On_Moving_Face_Sweep.hdf5" );
        aParameterLists.set( "custom_adv_evaluations", "1.03,1.03,1.03;0.2,0.25,0.3" );
        aParameterLists.set( "finite_difference_type", "all" );
        aParameterLists.set( "finite_difference_epsilons", "1E-6" );
    }

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "number_of_elements_per_dimension", Vector< uint >{ 20, 10, 2 } );
        aParameterLists.set( "domain_dimensions", Vector< real >{ 2.0, 1.0, 0.2 } );
        aParameterLists.set( "domain_offset", Vector< real >{ 0.0, 0.0, 0.0 } );
        aParameterLists.set( "refinement_buffer", 1 );
        aParameterLists.set( "staircase_buffer", 1 );
        aParameterLists.set( "pattern_initial_refinement", Vector< uint >{ 0 } );

        aParameterLists( HMR::LAGRANGE_MESHES ).add_parameter_list();
        aParameterLists.set( "order", 1 );

        aParameterLists( HMR::BSPLINE_MESHES ).add_parameter_list();
        aParameterLists.set( "orders", Vector< uint >{ 1 } );

        aParameterLists( HMR::BSPLINE_MESHES ).add_parameter_list();
        aParameterLists.set( "orders", Vector< uint >{ 1 } );
    }

    void
    XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "enrich_mesh_indices", "0,1" );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
    }

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "IQI_types", Vector< std::string >{ "IQIStrainEnergy", "IQIIntegralUX", "IQIIntegralUY", "IQIAreaWall", "IQIAreaEnd" } );

        // Phase 0 is the hole (inside the cylinder), phase 1 the plate.
        // The axis is slightly off the mesh nodes, and the ends lie outside the plate.
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "hole" );
        aParameterLists.set( "center_x", 0.9, 1.03, 1.1 );
        aParameterLists.set( "center_y", 0.52 );
        aParameterLists.set( "center_z", 0.1 );
        aParameterLists.set( "radius", 0.1, 0.2, 0.4 );
        aParameterLists.set( "height", 2.0 );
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
        aParameterLists.set( "function_parameters", "0.33" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "CMElastic" );
        aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY,UZ", "Displacement" ) );
        aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_LIN_ISO );
        aParameterLists.set( "properties", "PropYoungs,YoungsModulus;PropPoisson,PoissonRatio" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropBedding" );
        aParameterLists.set( "function_parameters", tFoundation );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGBulk" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_BULK );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,ElastLinIso" );
        aParameterLists.set( "leader_properties", "PropBedding,Bedding" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        // Total force on the wall of the hole: the property is the force, load_area_IQI measures the area it is spread over.
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropWallForce" );
        aParameterLists.set( "value_function", "Func_Const" );
        aParameterLists.set( "function_parameters", tWallForce );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGWallForce" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropWallForce,Traction" );
        aParameterLists.set( "load_area_IQI", "IQIAreaWall" );
        aParameterLists.set( "mesh_set_names", "iside_b0_1_b1_0" );

        // Pressure on the same wall, a load per area. It has no resulting force, because the wall is closed.
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropPressure" );
        aParameterLists.set( "value_function", "Func_Const" );
        aParameterLists.set( "function_parameters", "5000.0" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGPressure" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropPressure,Pressure" );
        aParameterLists.set( "mesh_set_names", "iside_b0_1_b1_0" );

        // Total force on the end of the plate
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropEndForce" );
        aParameterLists.set( "value_function", "Func_Const" );
        aParameterLists.set( "function_parameters", tEndForce );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGEndForce" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropEndForce,Traction" );
        aParameterLists.set( "load_area_IQI", "IQIAreaEnd" );
        aParameterLists.set( "mesh_set_names", "SideSet_2_n_p1,SideSet_2_c_p1" );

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
        aParameterLists.set( "mesh_set_names", "ghost_p1" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropUnit" );
        aParameterLists.set( "function_parameters", "1.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIIntegralUX" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 0 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIIntegralUY" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 1 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUZ" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 2 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIStrainEnergy" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::STRAIN_ENERGY );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,Elast" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIAreaWall" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "iside_b0_1_b1_0" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIAreaEnd" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "SideSet_2_n_p1,SideSet_2_c_p1" );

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

        // two time steps, because the gradient of a total load is a sum over the time steps
        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "TSA_Num_Time_Steps", 2 );
        aParameterLists.set( "TSA_Time_Frame", 1.0 );

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY,UZ" );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "Output_Criterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    void
    MSIParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "UX", 1 );
        aParameterLists.set( "UY", 1 );
        aParameterLists.set( "UZ", 1 );
    }

    void
    VISParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "Total_Force_On_Moving_Face.exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );
        aParameterLists.set( "Field_Names", "UX,UY,UZ,STRAIN_ENERGY" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,NODAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "IQIIntegralUX,IQIIntegralUY,IQIUZ,IQIStrainEnergy" );
        aParameterLists.set( "Save_Frequency", 1 );
        aParameterLists.set( "Time_Offset", 10.0 );
    }

    void
    MORISGENERALParameterList( Module_Parameter_Lists& aParameterLists )
    {
    }

}    // namespace moris
}
