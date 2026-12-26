/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Multilevel_Cut_Patch_Test.cpp
 *
 * Constant stress across an interface whose cut cells have three sizes (XTK parameter "multilevel_cut_cells").
 *
 * Two bodies of the same material fill a square and are tied at their interface (Nitsche). The outer sides get the
 * displacement u = A x, so the exact answer is u = A x everywhere with a constant stress. It is only met if the two
 * sides of each change of the cell size are cut at the same points and the pieces of the bodies are connected across it.
 *
 * Cases (gCaseIndex): 0 straight interface, 1 circle, 2 circle with a quadratic basis.
 */

#include <cmath>
#include <string>

#include "cl_Bitset.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_HMR_Element.hpp"
#include "cl_Matrix.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include "parameters.hpp"

extern uint gCaseIndex;

//---------------------------------------------------------------

#ifdef __cplusplus
extern "C" {
#endif
namespace moris
{
    // gradient of the displacement; must match example_test_case.cpp
    const real tA[ 2 ][ 2 ] = { { 1.0e-3, 4.0e-4 }, { -2.0e-4, -6.0e-4 } };

    const uint tNumElems = 8;

    /* ----------------------------------------- Functions ------------------------------------------ */

    void
    Func_Const(
            Matrix< DDRMat >           &aPropMatrix,
            Vector< Matrix< DDRMat > > &aParameters,
            fem::Field_Interpolator_Manager * )
    {
        aPropMatrix = aParameters( 0 );
    }

    void
    Func_Boundary(
            Matrix< DDRMat > &aPropMatrix,
            Vector< Matrix< DDRMat > > &,
            fem::Field_Interpolator_Manager *aFIManager )
    {
        const Matrix< DDRMat > tX = aFIManager->get_IG_geometry_interpolator()->valx();

        aPropMatrix.set_size( 2, 1, 0.0 );
        for ( uint i = 0; i < 2; i++ )
        {
            aPropMatrix( i ) = tA[ i ][ 0 ] * tX( 0 ) + tA[ i ][ 1 ] * tX( 1 );
        }
    }

    real
    Interface( const Matrix< DDRMat > &aCoordinates, const Vector< real > & )
    {
        const real tX = aCoordinates( 0 );
        const real tY = aCoordinates( 1 );

        return gCaseIndex == 0 ? tY - 0.023 - 0.31 * tX : std::hypot( tX - 0.013, tY + 0.017 ) - 0.29;
    }

    // one refinement for x > 0, a second one for x > 0 and y > 0
    sint
    Refine( hmr::Element *aElement, const Matrix< DDRMat > & )
    {
        const Matrix< DDRMat > tVertices = aElement->get_vertex_coords();

        real tX = 0.0;
        real tY = 0.0;
        for ( uint iVertex = 0; iVertex < 4; iVertex++ )
        {
            tX += 0.25 * tVertices( iVertex, 0 );
            tY += 0.25 * tVertices( iVertex, 1 );
        }

        const uint tLevel = tX < 0.0 ? 0 : ( tY < 0.0 ? 1 : 2 );
        return aElement->get_level() < tLevel ? 1 : 0;
    }

    bool
    Output_Criterion( tsa::Time_Solver * )
    {
        return true;
    }

    /* --------------------------------------------- OPT -------------------------------------------- */

    void
    OPTParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", false );
    }

    /* --------------------------------------------- HMR -------------------------------------------- */

    void
    HMRParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "number_of_elements_per_dimension", tNumElems, tNumElems );
        aParameterLists.set( "domain_dimensions", 1.0, 1.0 );
        aParameterLists.set( "domain_offset", -0.5, -0.5 );

        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "lagrange_orders", gCaseIndex == 2 ? "2" : "1" );
        aParameterLists.set( "lagrange_output_meshes", "0" );

        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "bspline_orders", gCaseIndex == 2 ? "2" : "1" );
        aParameterLists.set( "lagrange_to_bspline", "0" );

        aParameterLists.set( "refinement_buffer", gCaseIndex == 2 ? 2 : 1 );
        aParameterLists.set( "staircase_buffer", gCaseIndex == 2 ? 2 : 1 );
        aParameterLists.set( "refinement_function_names", "Refine" );
    }

    /* --------------------------------------------- XTK -------------------------------------------- */

    void
    XTKParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "enrich_mesh_indices", "0" );
        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "multigrid", false );
        aParameterLists.set( "multilevel_cut_cells", true );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
    }

    /* --------------------------------------------- GEN -------------------------------------------- */

    void
    GENParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
        aParameterLists.set( "field_function_name", "Interface" );
        aParameterLists.set( "number_of_refinements", 2u );
        aParameterLists.set( "refinement_mesh_index", 0u );
        aParameterLists.set( "refinement_function_index", 0 );
    }

    /* --------------------------------------------- FEM -------------------------------------------- */

    void
    FEMParameterList( Module_Parameter_Lists &aParameterLists )
    {
        const Vector< std::pair< std::string, std::string > > tPhases = { { "Phase0", "0" }, { "Phase1", "1" }, { "PhaseAll", "0,1" } };

        /* ---------------------------------------- Phases ---------------------------------------- */

        for ( const auto &tPhase : tPhases )
        {
            aParameterLists( FEM::PHASES ).add_parameter_list( prm::create_phase_parameter_list() );
            aParameterLists.set( "phase_name", tPhase.first );
            aParameterLists.set( "phase_indices", tPhase.second );
        }

        /* -------------------------------------- Properties -------------------------------------- */

        const Vector< Vector< std::string > > tProperties = {
            { "PropYoungs", "1000.0", "Func_Const" },
            { "PropPoisson", "0.3", "Func_Const" },
            { "PropBoundary", "0.0", "Func_Boundary" }
        };

        for ( const auto &tProperty : tProperties )
        {
            aParameterLists( FEM::PROPERTIES ).add_parameter_list( prm::create_property_parameter_list() );
            aParameterLists.set( "property_name", tProperty( 0 ) );
            aParameterLists.set( "function_parameters", tProperty( 1 ) );
            aParameterLists.set( "value_function", tProperty( 2 ) );
        }

        for ( uint iBody = 0; iBody < 2; iBody++ )
        {
            const std::string tBody  = std::to_string( iBody );
            const std::string tPhase = "Phase" + tBody;

            /* ------------------------------------- Material ------------------------------------- */

            aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list( prm::create_constitutive_model_parameter_list() );
            aParameterLists.set( "constitutive_name", "Material" + tBody );
            aParameterLists.set( "phase_name", tPhase );
            aParameterLists.set( "model_type", fem::Model_Type::PLANE_STRAIN );
            aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_LIN_ISO );
            aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY", "Displacement" ) );
            aParameterLists.set( "properties", "PropYoungs,YoungsModulus;PropPoisson,PoissonRatio" );

            /* ----------------------------------- Stabilization ---------------------------------- */

            aParameterLists( FEM::STABILIZATION ).add_parameter_list( prm::create_stabilization_parameter_parameter_list() );
            aParameterLists.set( "stabilization_name", "SPSupport" + tBody );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
            aParameterLists.set( "function_parameters", "100.0" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "leader_properties", "PropYoungs,Material" );

            aParameterLists( FEM::STABILIZATION ).add_parameter_list( prm::create_stabilization_parameter_parameter_list() );
            aParameterLists.set( "stabilization_name", "SPGhost" + tBody );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
            aParameterLists.set( "function_parameters", "0.05" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "follower_phase_name", tPhase );
            aParameterLists.set( "leader_properties", "PropYoungs,Material" );

            /* --------------------------------------- IWGs --------------------------------------- */

            aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
            aParameterLists.set( "IWG_name", "IWGBulk" + tBody );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_BULK );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::BULK );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );

            aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
            aParameterLists.set( "IWG_name", "IWGSupport" + tBody );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
            aParameterLists.set( "side_ordinals", "1,2,3,4" );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_properties", "PropBoundary,Dirichlet" );
            aParameterLists.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
            aParameterLists.set( "stabilization_parameters", "SPSupport" + tBody + ",DirichletNitsche" );

            aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
            aParameterLists.set( "IWG_name", "IWGGhost" + tBody );
            aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::DOUBLE_SIDESET );
            aParameterLists.set( "dof_residual", "UX,UY" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "follower_phase_name", tPhase );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "follower_dof_dependencies", "UX,UY" );
            aParameterLists.set( "stabilization_parameters", "SPGhost" + tBody + ",GhostSP" );
        }

        /* --------------------------------------- Interface -------------------------------------- */

        aParameterLists( FEM::STABILIZATION ).add_parameter_list( prm::create_stabilization_parameter_parameter_list() );
        aParameterLists.set( "stabilization_name", "SPInterface" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::NITSCHE_INTERFACE );
        aParameterLists.set( "function_parameters", "100.0" );
        aParameterLists.set( "leader_phase_name", "Phase0" );
        aParameterLists.set( "follower_phase_name", "Phase1" );
        aParameterLists.set( "leader_properties", "PropYoungs,Material" );
        aParameterLists.set( "follower_properties", "PropYoungs,Material" );

        aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
        aParameterLists.set( "IWG_name", "IWGInterface" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_INTERFACE_SYMMETRIC_NITSCHE );
        aParameterLists.set( "IWG_bulk_type", fem::Element_Type::DOUBLE_SIDESET );
        aParameterLists.set( "dof_residual", "UX,UY" );
        aParameterLists.set( "leader_phase_name", "Phase0" );
        aParameterLists.set( "follower_phase_name", "Phase1" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "follower_dof_dependencies", "UX,UY" );
        aParameterLists.set( "leader_constitutive_models", "Material0,ElastLinIso" );
        aParameterLists.set( "follower_constitutive_models", "Material1,ElastLinIso" );
        aParameterLists.set( "stabilization_parameters", "SPInterface,NitscheInterface" );

        /* ----------------------------------------- IQIs ----------------------------------------- */

        for ( uint iDim = 0; iDim < 2; iDim++ )
        {
            aParameterLists( FEM::IQI ).add_parameter_list( prm::create_IQI_parameter_list() );
            aParameterLists.set( "IQI_name", iDim == 0 ? "IQIUX" : "IQIUY" );
            aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
            aParameterLists.set( "dof_quantity", "UX,UY" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_phase_name", "PhaseAll" );
            aParameterLists.set( "vectorial_field_index", (sint)iDim );
        }

        aParameterLists( FEM::IQI ).add_parameter_list( prm::create_IQI_parameter_list() );
        aParameterLists.set( "IQI_name", "IQIArea" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
        aParameterLists.set( "leader_phase_name", "PhaseAll" );

        for ( uint iBody = 0; iBody < 2; iBody++ )
        {
            aParameterLists( FEM::IQI ).add_parameter_list( prm::create_IQI_parameter_list() );
            aParameterLists.set( "IQI_name", "IQIEnergy" + std::to_string( iBody ) );
            aParameterLists.set( "IQI_type", fem::IQI_Type::STRAIN_ENERGY );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY" );
            aParameterLists.set( "leader_phase_name", "Phase" + std::to_string( iBody ) );
            aParameterLists.set( "leader_constitutive_models", "Material" + std::to_string( iBody ) + ",Elast" );
        }

        aParameterLists( FEM::COMPUTATION );
    }

    /* --------------------------------------------- SOL -------------------------------------------- */

    void
    SOLParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );

        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", true );
        aParameterLists.set( "NLA_max_iter", 2 );
        aParameterLists.set( "NLA_rel_res_norm_drop", 1.0e-9 );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY" );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "Output_Criterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    /* --------------------------------------------- MSI -------------------------------------------- */

    void
    MSIParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "UX", 0 );
        aParameterLists.set( "UY", 0 );
    }

    /* --------------------------------------------- VIS -------------------------------------------- */

    void
    VISParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "Multilevel_Cut_Patch_Test_" + std::to_string( gCaseIndex ) + ".exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", "HMR_dummy_n_p0,HMR_dummy_c_p0,HMR_dummy_n_p1,HMR_dummy_c_p1" );
        aParameterLists.set( "Field_Names", "UX,UY,AREA,ENERGY0,ENERGY1" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,GLOBAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "IQIUX,IQIUY,IQIArea,IQIEnergy0,IQIEnergy1" );
        aParameterLists.set( "Save_Frequency", 1 );
    }

    void
    MORISGENERALParameterList( Module_Parameter_Lists & )
    {
    }
}    // namespace moris

#ifdef __cplusplus
}
#endif
