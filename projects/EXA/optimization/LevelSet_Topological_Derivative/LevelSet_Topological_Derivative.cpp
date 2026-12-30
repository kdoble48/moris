/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * LevelSet_Topological_Derivative.cpp
 *
 * Level-set optimization of a cantilever with the topological derivative (OPT algorithm TD_SLERP). The start is a solid
 * plate without any hole: the topological derivative says where material is not needed, and holes open there.
 *
 * Plate on [0, 2] x [0, 1], clamped at x = 0, traction (0, -1) on x = 2, y in [0.45, 0.55]; plane stress, E = 1, nu = 0.3;
 * the holes are filled with a weak material, E = 0.001.
 * Objective J = compliance + tAreaWeight * area of the material, no constraints.
 * 60 x 30 background cells, linear Lagrange and B-splines; material where the level set is negative (phase 0).
 *
 */

#include <string>
#include <iostream>
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_MSI_Equation_Object.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "cl_DLA_Solver_Interface.hpp"
#include "parameters.hpp"
#include "EXA_Mode.hpp"    // exa::pick: regression vs showcase (gallery) run length

#ifdef __cplusplus
extern "C" {
#endif
//------------------------------------------------------------------------------
namespace moris
{
    real tAreaWeight = 0.5;     // weight of the material area in the objective
    real tWeak       = 1e-3;    // Young's modulus of the weak material that fills the holes (material: 1)
    real tLoadY0     = 0.45;
    real tLoadY1     = 0.55;

    // phase 0: material (level set < 0), phase 1: holes
    std::string tMaterialSets  = "HMR_dummy_n_p0,HMR_dummy_c_p0";
    std::string tHoleSets      = "HMR_dummy_n_p1,HMR_dummy_c_p1";
    std::string tAllSets       = tMaterialSets + "," + tHoleSets;
    std::string tInterfaceSets = "dbl_iside_p0_1_p1_0";

    //--------------------------------------------------------------------------------------------------------------

    void
    Func_Const(
            moris::Matrix< moris::DDRMat >&           aPropMatrix,
            Vector< moris::Matrix< moris::DDRMat > >& aParameters,
            moris::fem::Field_Interpolator_Manager*   aFIManager )
    {
        aPropMatrix = aParameters( 0 );
    }

    // traction on x = 2, y in [0.45, 0.55]
    void
    Func_Traction(
            moris::Matrix< moris::DDRMat >&           aPropMatrix,
            Vector< moris::Matrix< moris::DDRMat > >& aParameters,
            moris::fem::Field_Interpolator_Manager*   aFIManager )
    {
        real tY       = aFIManager->get_IG_geometry_interpolator()->valx()( 1 );
        bool tOnPatch = tY >= tLoadY0 - 1e-12 and tY <= tLoadY1 + 1e-12;
        aPropMatrix   = { { 0.0 }, { tOnPatch ? aParameters( 0 )( 0 ) : 0.0 } };
    }

    // start: material everywhere
    real
    Func_Solid(
            const moris::Matrix< DDRMat >& aCoordinates,
            const Vector< real >&          aGeometryParameters )
    {
        return -1.0;
    }

    bool
    Output_Criterion( moris::tsa::Time_Solver* aTimeSolver )
    {
        return true;
    }

    //--------------------------------------------------------------------------------------------------------------
    // OPT callbacks: criteria 0, 1 = strain energy of the material and of the holes, criterion 2 = area of the material

    Matrix< DDSMat >
    get_constraint_types()
    {
        Matrix< DDSMat > tConstraintTypes( 1, 1, 1 );
        return tConstraintTypes;
    }

    // compliance (twice the strain energy) + weighted area
    Matrix< DDRMat >
    compute_objectives( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        Matrix< DDRMat > tObjectives = { { 2.0 * ( aCriteria( 0 ) + aCriteria( 1 ) ) + tAreaWeight * aCriteria( 2 ) } };
        return tObjectives;
    }

    // TD_SLERP has no constraints; this one is always satisfied
    Matrix< DDRMat >
    compute_constraints( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        Matrix< DDRMat > tConstraints = { { -1.0 } };
        return tConstraints;
    }

    // TD_SLERP uses no gradients
    Matrix< DDRMat >
    compute_dobjective_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    Matrix< DDRMat >
    compute_dobjective_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return { { 2.0, 2.0, tAreaWeight } };
    }

    Matrix< DDRMat >
    compute_dconstraint_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    Matrix< DDRMat >
    compute_dconstraint_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( 1, 3, 0.0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", true );
        aParameterLists.set( "problem", "user_defined" );
        aParameterLists.set( "library", "LevelSet_Topological_Derivative.so" );

        aParameterLists( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::TD_SLERP );
        aParameterLists.set( "max_its", (sint)moris::exa::pick( 20, 100 ) );
        aParameterLists.set( "theta_tol", 1.0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    MORISGENERALParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // from the topological derivative in every background cell to a smooth direction for the level-set coefficients
        aParameterLists( MORISGENERAL_Submodule::TD_OPERATOR ).add_parameter_list( prm::create_td_operator_parameter_list() );
        aParameterLists.set( "adv_field", "Design" );
        aParameterLists.set( "td_field_names", "TDMaterial,TDHoles" );
        aParameterLists.set( "filter_gamma", 4.0e-4 );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "number_of_elements_per_dimension", 60, 30 );
        aParameterLists.set( "domain_dimensions", 2.0, 1.0 );
        aParameterLists.set( "domain_offset", 0.0, 0.0 );
        aParameterLists.set( "lagrange_output_meshes", "0" );

        aParameterLists.set( "lagrange_orders", "1" );
        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "bspline_orders", "1" );
        aParameterLists.set( "bspline_pattern", "0" );

        aParameterLists.set( "lagrange_to_bspline", "0" );

        aParameterLists.set( "refinement_buffer", 0 );
        aParameterLists.set( "staircase_buffer", 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "enrich_mesh_indices", "0" );
        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "multigrid", false );
        aParameterLists.set( "verbose", false );
        aParameterLists.set( "print_enriched_ig_mesh", false );
        aParameterLists.set( "exodus_output_XTK_ig_mesh", false );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );

        // the start has no holes: keep the sets of the empty phase, so that FEM and VIS can name them
        aParameterLists.set( "deactivate_empty_sets", false );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "IQI_types", "IQIEnergyMaterial", "IQIEnergyHoles", "IQIArea" );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
        aParameterLists.set( "name", "Design" );
        aParameterLists.set( "field_function_name", "Func_Solid" );
        aParameterLists.set( "discretization_mesh_index", 0 );
        aParameterLists.set( "discretization_lower_bound", -100.0 );
        aParameterLists.set( "discretization_upper_bound", 100.0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    add_property( Module_Parameter_Lists& aParameterLists, const std::string& aName, const std::string& aValue, const std::string& aFunction = "Func_Const" )
    {
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", aName );
        aParameterLists.set( "function_parameters", aValue );
        aParameterLists.set( "value_function", aFunction );
    }

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        add_property( aParameterLists, "PropDensity", "1.0" );
        add_property( aParameterLists, "PropYoungsMaterial", "1.0" );
        add_property( aParameterLists, "PropYoungsHoles", std::to_string( tWeak ) );
        add_property( aParameterLists, "PropPoisson", "0.3" );
        add_property( aParameterLists, "PropDirichlet", "0.0;0.0" );
        add_property( aParameterLists, "PropTraction", "-1.0", "Func_Traction" );

        // topological derivative: stiffness ratio / -1 = hole in the material, +1 = material in a hole / weight of the area
        std::string tTDMaterial = std::to_string( tWeak ) + "/-1.0/" + std::to_string( tAreaWeight );
        std::string tTDHoles    = std::to_string( 1.0 / tWeak ) + "/1.0/" + std::to_string( tAreaWeight );

        // both phases have the same physics with their own Young's modulus
        for ( uint iPhase = 0; iPhase < 2; iPhase++ )
        {
            std::string tName  = iPhase == 0 ? "Material" : "Holes";
            std::string tSets  = iPhase == 0 ? tMaterialSets : tHoleSets;
            std::string tPhase = "p" + std::to_string( iPhase );

            aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
            aParameterLists.set( "constitutive_name", "CM" + tName );
            aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_LIN_ISO );
            aParameterLists.set( "model_type", fem::Model_Type::PLANE_STRESS );
            aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
            aParameterLists.set( "properties", "PropYoungs" + tName + ",YoungsModulus;PropPoisson,PoissonRatio" );

            aParameterLists( FEM::STABILIZATION ).add_parameter_list();
            aParameterLists.set( "stabilization_name", "SPNitsche" + tName );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
            aParameterLists.set( "function_parameters", "100.0" );
            aParameterLists.set( "leader_properties", "PropYoungs" + tName + ",Material" );

            aParameterLists( FEM::STABILIZATION ).add_parameter_list();
            aParameterLists.set( "stabilization_name", "SPGhost" + tName );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
            aParameterLists.set( "function_parameters", "0.01" );
            aParameterLists.set( "leader_properties", "PropYoungs" + tName + ",Material" );

            aParameterLists( FEM::IWG ).add_parameter_list();
            aParameterLists.set( "IWG_name", "IWGBulk" + tName );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_BULK );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_constitutive_models", "CM" + tName + ",ElastLinIso" );
            aParameterLists.set( "mesh_set_names", tSets );

            aParameterLists( FEM::IWG ).add_parameter_list();
            aParameterLists.set( "IWG_name", "IWGClamp" + tName );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_properties", "PropDirichlet,Dirichlet" );
            aParameterLists.set( "leader_constitutive_models", "CM" + tName + ",ElastLinIso" );
            aParameterLists.set( "stabilization_parameters", "SPNitsche" + tName + ",DirichletNitsche" );
            aParameterLists.set( "mesh_set_names", "SideSet_4_n_" + tPhase + ",SideSet_4_c_" + tPhase );

            aParameterLists( FEM::IWG ).add_parameter_list();
            aParameterLists.set( "IWG_name", "IWGTraction" + tName );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_properties", "PropTraction,Traction" );
            aParameterLists.set( "mesh_set_names", "SideSet_2_n_" + tPhase + ",SideSet_2_c_" + tPhase );

            aParameterLists( FEM::IWG ).add_parameter_list();
            aParameterLists.set( "IWG_name", "IWGGhost" + tName );
            aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "follower_dof_dependencies", "UX,UY" );
            aParameterLists.set( "stabilization_parameters", "SPGhost" + tName + ",GhostSP" );
            aParameterLists.set( "mesh_set_names", "ghost_" + tPhase );

            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", "IQIEnergy" + tName );
            aParameterLists.set( "IQI_type", fem::IQI_Type::STRAIN_ENERGY );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_constitutive_models", "CM" + tName + ",Elast" );
            aParameterLists.set( "mesh_set_names", tSets );

            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", "IQITD" + tName );
            aParameterLists.set( "IQI_type", fem::IQI_Type::TOPOLOGICAL_DERIVATIVE );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_constitutive_models", "CM" + tName + ",Elast" );
            aParameterLists.set( "function_parameters", iPhase == 0 ? tTDMaterial : tTDHoles );
            aParameterLists.set( "mesh_set_names", tSets );

            // the topological derivative in every background cell; the two parts of a cut background cell add up
            aParameterLists( FEM::FIELDS ).add_parameter_list();
            aParameterLists.set( "field_name", "TD" + tName );
            aParameterLists.set( "field_entity_type", "ELEMENTAL" );
            aParameterLists.set( "field_type", "FIELD_1" );
            aParameterLists.set( "IQI_Name", "IQITD" + tName );
            aParameterLists.set( "field_elemental_normalization", "ip_cell" );
        }

        // the two materials are bonded
        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "SPInterface" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::NITSCHE_INTERFACE );
        aParameterLists.set( "function_parameters", "100.0" );
        aParameterLists.set( "leader_properties", "PropYoungsHoles,Material" );
        aParameterLists.set( "follower_properties", "PropYoungsMaterial,Material" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGInterface" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_INTERFACE_SYMMETRIC_NITSCHE );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "follower_dof_dependencies", "UX,UY" );
        aParameterLists.set( "leader_constitutive_models", "CMHoles,ElastLinIso" );
        aParameterLists.set( "follower_constitutive_models", "CMMaterial,ElastLinIso" );
        aParameterLists.set( "stabilization_parameters", "SPInterface,NitscheInterface" );
        aParameterLists.set( "mesh_set_names", tInterfaceSets );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIArea" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_properties", "PropDensity,Density" );
        aParameterLists.set( "mesh_set_names", tMaterialSets );

        aParameterLists( FEM::COMPUTATION );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    SOLParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );
        aParameterLists.set( "Solver_Type", "Amesos_Klu" );

        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", false );
        aParameterLists.set( "NLA_max_iter", 1 );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "TSA_Num_Time_Steps", 1 );
        aParameterLists.set( "TSA_Time_Frame", 1.0 );

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY" );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "Output_Criterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    MSIParameterList( Module_Parameter_Lists& aParameterLists )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    VISParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "LevelSet_Topological_Derivative.exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", tAllSets );
        aParameterLists.set( "Field_Names", "EnergyMaterial,EnergyHoles,Area,TDMaterial,TDHoles" );
        aParameterLists.set( "Field_Type", "GLOBAL,GLOBAL,GLOBAL,ELEMENTAL_AVG,ELEMENTAL_AVG" );
        aParameterLists.set( "IQI_Names", "IQIEnergyMaterial,IQIEnergyHoles,IQIArea,IQITDMaterial,IQITDHoles" );
        aParameterLists.set( "Save_Frequency", 1 );
        aParameterLists.set( "Time_Offset", 10.0 );    // one file per evaluation: the design history
    }

    //------------------------------------------------------------------------------
}    // namespace moris

//------------------------------------------------------------------------------
#ifdef __cplusplus
}
#endif
