/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Struc_Contact_Spheres_3D.cpp
 *
 * Two steel bodies with spherical caps are pressed together. The model is one quarter of the pair, cut at the
 * symmetry planes x = 0 and y = 0. The contact area is small compared with the bodies, so the pressure can be
 * compared with the theory of Hertz. This checks contact between surfaces in 3D.
 */

#include <cmath>
#include <string>

#include "cl_Bitset.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_Matrix.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include "parameters.hpp"

//---------------------------------------------------------------

#ifdef __cplusplus
extern "C" {
#endif
namespace moris
{
    /* ------------------------------------------ Geometry ------------------------------------------ */

    // each body is 10 x 10 x 5 mm; the quarter model of both bodies is 5 x 5 x 10 mm
    const uint tNumElems = 10;
    const real tWidth    = 5.0;
    const real tHeight   = 5.0;

    // radius of the caps and distance between them at x = y = 0; the radius must match example_test_case.cpp
    const real tRadius = 200.0;
    const real tGap    = 0.0005;

    /* ------------------------------------------- Loading ------------------------------------------ */

    // the supports push each body this far towards the other one
    const std::string tPush = "0.02";

    /* ----------------------------------------- Functions ------------------------------------------ */

    // selects the direction in which a support holds the body
    void
    Func_Select(
            Matrix< DDRMat >           &aPropMatrix,
            Vector< Matrix< DDRMat > > &aParameters,
            fem::Field_Interpolator_Manager * )
    {
        aPropMatrix.set_size( 3, 3, 0.0 );
        aPropMatrix( (uint)aParameters( 0 )( 0 ), (uint)aParameters( 0 )( 0 ) ) = 1.0;
    }

    void
    Func_Const(
            Matrix< DDRMat >           &aPropMatrix,
            Vector< Matrix< DDRMat > > &aParameters,
            fem::Field_Interpolator_Manager * )
    {
        aPropMatrix = aParameters( 0 );
    }

    // cap with its apex at x = y = 0; the parameter is 1 for the top body and -1 for the bottom body
    // the paraboloid differs from the sphere by less than 0.02 micrometers inside the contact area
    real
    Cap( const Matrix< DDRMat > &aCoordinates, const Vector< real > &aParameters )
    {
        const real tDistanceSquared = aCoordinates( 0 ) * aCoordinates( 0 ) + aCoordinates( 1 ) * aCoordinates( 1 );
        const real tValue           = aCoordinates( 2 ) - aParameters( 0 ) * ( 0.5 * tGap + tDistanceSquared / ( 2.0 * tRadius ) );

        return std::abs( tValue ) < 1.0e-8 ? 1.0e-8 : tValue;
    }

    // 0: gap, 1: top body, 2: bottom body
    uint
    Phase_Index( const Bitset< 2 > &aGeometrySigns )
    {
        if ( !aGeometrySigns.test( 1 ) )
        {
            return 2;
        }
        return aGeometrySigns.test( 0 ) ? 1 : 0;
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
        aParameterLists.set( "number_of_elements_per_dimension", tNumElems, tNumElems, 2 * tNumElems );
        aParameterLists.set( "domain_dimensions", tWidth, tWidth, 2.0 * tHeight );
        aParameterLists.set( "domain_offset", 0.0, 0.0, -tHeight );

        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "lagrange_orders", "1" );
        aParameterLists.set( "lagrange_output_meshes", "0" );

        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "bspline_orders", "1" );
        aParameterLists.set( "lagrange_to_bspline", "0" );

        aParameterLists.set( "refinement_buffer", 1 );
        aParameterLists.set( "staircase_buffer", 1 );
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
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
    }

    /* --------------------------------------------- GEN -------------------------------------------- */

    void
    GENParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "number_of_phases", 3 );
        aParameterLists.set( "phase_function_name", "Phase_Index" );

        // lower surface of the top body, upper surface of the bottom body
        for ( const real tSign : { 1.0, -1.0 } )
        {
            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
            aParameterLists.set( "field_function_name", "Cap" );
            aParameterLists.insert( "variable_1", tSign );
        }
    }

    /* --------------------------------------------- FEM -------------------------------------------- */

    void
    FEMParameterList( Module_Parameter_Lists &aParameterLists )
    {
        const Vector< std::string > tBodies = { "Top", "Bottom" };

        /* ---------------------------------------- Phases ---------------------------------------- */

        const Vector< std::pair< std::string, std::string > > tPhases = {
            { "PhaseGap", "0" }, { "PhaseTop", "1" }, { "PhaseBottom", "2" }, { "PhaseAll", "1,2" }
        };

        for ( const auto &tPhase : tPhases )
        {
            aParameterLists( FEM::PHASES ).add_parameter_list( prm::create_phase_parameter_list() );
            aParameterLists.set( "phase_name", tPhase.first );
            aParameterLists.set( "phase_indices", tPhase.second );
        }

        /* -------------------------------------- Properties -------------------------------------- */

        const Vector< Vector< std::string > > tProperties = {
            { "PropYoungs", "206000.0", "Func_Const" },
            { "PropPoisson", "0.3", "Func_Const" },
            { "PropZero", "0.0;0.0;0.0", "Func_Const" },
            { "PropPushTop", "0.0;0.0;-" + tPush, "Func_Const" },
            { "PropPushBottom", "0.0;0.0;" + tPush, "Func_Const" },
            { "PropSelectX", "0.0", "Func_Select" },
            { "PropSelectY", "1.0", "Func_Select" },
            { "PropSelectZ", "2.0", "Func_Select" }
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
            const std::string tBody  = tBodies( iBody );
            const std::string tOther = tBodies( 1 - iBody );
            const std::string tPhase = "Phase" + tBody;

            /* ------------------------------------- Material ------------------------------------- */

            aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list( prm::create_constitutive_model_parameter_list() );
            aParameterLists.set( "constitutive_name", "Material" + tBody );
            aParameterLists.set( "phase_name", tPhase );
            aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_NON_LIN_ISO_SAINT_VENANT_KIRCHHOFF );
            aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY,UZ", "Displacement" ) );
            aParameterLists.set( "properties", "PropYoungs,YoungsModulus;PropPoisson,PoissonRatio" );

            /* ----------------------------------- Stabilization ---------------------------------- */

            aParameterLists( FEM::STABILIZATION ).add_parameter_list( prm::create_stabilization_parameter_parameter_list() );
            aParameterLists.set( "stabilization_name", "SPSupport" + tBody );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
            aParameterLists.set( "function_parameters", "100.0" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "leader_properties", "PropYoungs,Material" );

            aParameterLists( FEM::STABILIZATION ).add_parameter_list( prm::create_stabilization_parameter_parameter_list() );
            aParameterLists.set( "stabilization_name", "SPContact" + tBody );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
            aParameterLists.set( "function_parameters", "1.0;1.0" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "leader_properties", "PropYoungs,Material" );

            aParameterLists( FEM::STABILIZATION ).add_parameter_list( prm::create_stabilization_parameter_parameter_list() );
            aParameterLists.set( "stabilization_name", "SPGhost" + tBody );
            aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
            aParameterLists.set( "function_parameters", "0.01" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "follower_phase_name", tPhase );
            aParameterLists.set( "leader_properties", "PropYoungs,Material" );

            /* --------------------------------------- IWGs --------------------------------------- */

            aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
            aParameterLists.set( "IWG_name", "IWGBulk" + tBody );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_NON_LINEAR_BULK_PF );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::BULK );
            aParameterLists.set( "dof_residual", "UX,UY,UZ" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
            aParameterLists.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );

            // symmetry planes x = 0 and y = 0, and the push on the outer face
            const Vector< Vector< std::string > > tSupports = {
                { "SymmetryX", "4", "PropZero", "PropSelectX" },
                { "SymmetryY", "1", "PropZero", "PropSelectY" },
                { "Push", iBody == 0 ? "6" : "5", "PropPush" + tBody, "PropSelectZ" }
            };

            for ( const auto &tSupport : tSupports )
            {
                aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
                aParameterLists.set( "IWG_name", "IWG" + tSupport( 0 ) + tBody );
                aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_NON_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE_PF );
                aParameterLists.set( "IWG_bulk_type", fem::Element_Type::SIDESET );
                aParameterLists.set( "side_ordinals", tSupport( 1 ) );
                aParameterLists.set( "dof_residual", "UX,UY,UZ" );
                aParameterLists.set( "leader_phase_name", tPhase );
                aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
                aParameterLists.set( "leader_properties", tSupport( 2 ) + ",Dirichlet;" + tSupport( 3 ) + ",Select" );
                aParameterLists.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
                aParameterLists.set( "stabilization_parameters", "SPSupport" + tBody + ",DirichletNitsche" );
            }

            aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
            aParameterLists.set( "IWG_name", "IWGContact" + tBody );
            aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_NONLINEAR_CONTACT_MLIKA_UNBIASED_NEUTRAL );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::NONCONFORMAL_SIDESET );
            aParameterLists.set( "dof_residual", "UX,UY,UZ" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "neighbor_phases", "PhaseGap" );
            aParameterLists.set( "follower_phase_name", "Phase" + tOther );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
            aParameterLists.set( "follower_dof_dependencies", "UX,UY,UZ" );
            aParameterLists.set( "leader_constitutive_models", "Material" + tBody + ",ElastLinIso" );
            aParameterLists.set( "follower_constitutive_models", "Material" + tOther + ",ElastLinIso" );
            aParameterLists.set( "stabilization_parameters", "SPContact" + tBody + ",NitscheInterface" );
            aParameterLists.set( "analytical_jacobian", false );

            aParameterLists( FEM::IWG ).add_parameter_list( prm::create_IWG_parameter_list() );
            aParameterLists.set( "IWG_name", "IWGGhost" + tBody );
            aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
            aParameterLists.set( "IWG_bulk_type", fem::Element_Type::DOUBLE_SIDESET );
            aParameterLists.set( "dof_residual", "UX,UY,UZ" );
            aParameterLists.set( "leader_phase_name", tPhase );
            aParameterLists.set( "follower_phase_name", tPhase );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
            aParameterLists.set( "follower_dof_dependencies", "UX,UY,UZ" );
            aParameterLists.set( "stabilization_parameters", "SPGhost" + tBody + ",GhostSP" );
        }

        /* ----------------------------------------- IQIs ----------------------------------------- */

        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            aParameterLists( FEM::IQI ).add_parameter_list( prm::create_IQI_parameter_list() );
            aParameterLists.set( "IQI_name", std::string( "IQIU" ) + "XYZ"[ iDim ] );
            aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
            aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
            aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
            aParameterLists.set( "leader_phase_name", "PhaseAll" );
            aParameterLists.set( "vectorial_field_index", (sint)iDim );
        }

        /* -------------------------------------- Computation ------------------------------------- */

        aParameterLists( FEM::COMPUTATION ).set( "is_analytical_forward", true );
        aParameterLists.set( "finite_difference_scheme_forward", fem::FDScheme_Type::POINT_3_CENTRAL );
        aParameterLists.set( "finite_difference_perturbation_size_forward", 1.0e-6 );
        aParameterLists.set( "finite_difference_perturbation_strategy", fem::Perturbation_Type::ABSOLUTE );

        aParameterLists.set( "nonconformal_integration_order", mtk::Integration_Order::TRI_3 );
        aParameterLists.set( "nonconformal_max_negative_ray_length", -0.1 );
        aParameterLists.set( "nonconformal_max_positive_ray_length", 0.3 );

        aParameterLists.set( "use_moment_fitting", true );
        aParameterLists.set( "moment_fitting_degree", 4u );

        // where the contact is closed, and its pressure
        aParameterLists.set( "contact_report_file", "Struc_Contact_Spheres_3D_Contact.csv" );
    }

    /* --------------------------------------------- SOL -------------------------------------------- */

    void
    SOLParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );

        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", true );
        aParameterLists.set( "NLA_max_iter", 30 );
        aParameterLists.set( "NLA_rel_res_norm_drop", 1.0e-7 );
        aParameterLists.set( "NLA_relaxation_strategy", sol::SolverRelaxationType::ConstantDamped );
        aParameterLists.set( "NLA_relaxation_parameter", 1.0 );
        aParameterLists.set( "NLA_remap_strategy", sol::SolverRaytracingStrategy::EveryNthIteration );
        aParameterLists.set( "NLA_remap_iteration_frequency", 1 );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY,UZ" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "TSA_Num_Time_Steps", 1 );
        aParameterLists.set( "TSA_Time_Frame", 1.0 );

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY,UZ" );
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
        aParameterLists.set( "UZ", 0 );
    }

    /* --------------------------------------------- VIS -------------------------------------------- */

    void
    VISParameterList( Module_Parameter_Lists &aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "Struc_Contact_Spheres_3D.exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", "HMR_dummy_n_p1,HMR_dummy_c_p1,HMR_dummy_n_p2,HMR_dummy_c_p2" );
        aParameterLists.set( "Field_Names", "UX,UY,UZ" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,NODAL" );
        aParameterLists.set( "IQI_Names", "IQIUX,IQIUY,IQIUZ" );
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
