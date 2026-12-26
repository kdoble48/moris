/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Struc_Hertz_Contact.cpp
 *
 * 2D frictionless Hertzian-contact benchmark (small-patch regime).
 *
 * A rigid-ish parabolic indenter (top body, curved lower boundary) is pressed a small
 * DISPLACEMENT-CONTROLLED penetration into a flat elastic body (bottom). The parabola
 * surface is  y_s(x) = tTopYShift + tFactor*(x - 0.5)^2  (apex DOWN at (0.5, ~0.5035),
 * local radius R = 1/(2*tFactor)). With a small penetration the contact half-width a is
 * small relative to R (a/R ~ 0.1), so the response sits in the Hertz small-patch regime.
 *
 * Loading is displacement-controlled (we MEASURE the load P and the contact pressure in
 * post, we do NOT prescribe P). The KEY output is the FULL 2D stress tensor per body on
 * the unzipped (FULL_DISCONTINUOUS) VIS mesh, so that the interface normal traction
 *     sigma_nn = nx^2 * sigma_xx + 2*nx*ny * sigma_xy + ny^2 * sigma_yy
 * can be recovered in post using the ANALYTIC parabola normal (see below), then compared
 * to the Hertz pressure distribution p(x) = p0*sqrt(1 - (x/a)^2).
 *
 * Analytic parabola normal (for post-processing sigma_nn):
 *   level set (top geometry) phi_top = (y - tTopYShift) - tFactor*(x - tTopXShift)^2
 *   surface  y_s(x)  = tTopYShift + tFactor*(x - tTopXShift)^2
 *   grad(phi_top)    = ( -2*tFactor*(x - tTopXShift), 1 )   (points UP, +phi side = top body)
 *   OUTWARD normal of the top (indenter) body, pointing DOWN into contact:
 *     n = ( 2*tFactor*(x - tTopXShift), -1 ) / sqrt( 1 + (2*tFactor*(x - tTopXShift))^2 )
 *   at the apex x = tTopXShift:  n = (0, -1)  ->  sigma_nn = sigma_yy.
 *
 * Contact formulation: neutral Nitsche, unbiased, theta = 0
 *   (STRUC_LINEAR_CONTACT_NORMAL_NEUTRAL_NITSCHE_UNBIASED) -- the robust variant from the
 *   Struc_Contact_Patch_Test study -- with ghost stabilization ON and the combined
 *   residual/jacobian assembly path (the Nitsche IWG implements it).
 *
 * Adapted from ../Parabolic_Indenter/Parabolic_Indenter_Linear.cpp (geometry) and
 * ../Struc_Contact_Patch_Test/Struc_Contact_Patch_Test.cpp (phase-based contact wiring,
 * one-workflow-per-TEST_CASE harness, FULL_DISCONTINUOUS bulk-only VIS).
 *
 * Case matrix: gCaseIndex = load*3 + mesh  (0..8), a 3 (penetration) x 3 (mesh) sweep.
 *   load = gCaseIndex / 3 :  0 -> 0.0025, 1 -> 0.005, 2 -> 0.01   (tPenetrationLevels)
 *   mesh = gCaseIndex % 3 :  0 -> 40,     1 -> 80,    2 -> 160     (tMeshLevels, uniform NxN)
 */

#include "cl_Bitset.hpp"
#include "cl_DLA_Linear_Solver_Aztec.hpp"
#include "cl_DLA_Solver_Interface.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_MSI_Equation_Object.hpp"
#include "cl_Matrix.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "parameters.hpp"
#include "fn_equal_to.hpp"
#include "fn_norm.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include <iostream>
#include <string>

#include "AztecOO.h"
#include "cl_HMR_Element.hpp"
//---------------------------------------------------------------

#define F2STR( func ) #func

using moris::fem::IWG_Type;

//---------------------------------------------------------------


extern "C" {
namespace moris
{
    const real cS[3]={98.6677251825204,115,92.5}, cP[3]={183.240061053252,205,182.5}, cR[3]={465.147847289025,507.5,485};
    const int LV=4; const real H0=20.0, OX=-580.371, OY=-580.213, TWIST=0.001, CD=300.0;
    real inv(real a){return std::tan(a)-a;}
    // signed distance of a gear: r = {base, tip, root radius}; negative inside
    real gear(real x,real y,int z,const real* r,real psib,real ph,real fil,real tipr){
        real rho=std::sqrt(x*x+y*y), p=2*M_PI/z; real t=std::atan2(y,x)-ph; t-=p*std::round(t/p); t=std::abs(t);
        real rb=r[0]; real a= rho>rb? rb*(t-psib+inv(std::acos(rb/rho))) : rho*(t-psib);
        real b=rho-r[1]; real c;
        if(tipr>0&&a>-tipr&&b>-tipr) c=std::sqrt((a+tipr)*(a+tipr)+(b+tipr)*(b+tipr))-tipr; else c=std::max(a,b);
        real d=rho-r[2];
        if(fil>0&&c<fil&&d<fil) return fil-std::sqrt((fil-c)*(fil-c)+(fil-d)*(fil-d));
        return std::min(c,d); }
    void planet(real&x,real&y){ // map to planet 1's frame (centre at 90 deg)
        real a=std::atan2(y,x)-M_PI/2; int k=(int)std::round(a/(2*M_PI/3)); real b=-k*2*M_PI/3; real X=x*std::cos(b)-y*std::sin(b),Y=x*std::sin(b)+y*std::cos(b); x=X;y=Y-CD; }
    real nz(real v){ return std::abs(v)<1e-8?1e-8:v; }
    real phi(int i,real x,real y){ real r=std::sqrt(x*x+y*y);
        switch(i){ case 0: return gear(x,y,21,cS,0.0886907063123545,1.76527587201712,3.0,0);
          case 1: planet(x,y); return gear(x,y,39,cP,0.0546354805685,-1.59387641703013,3.0,0);
          case 2: return gear(x,y,99,cR,0.0307710134309213,1.53018374650607,0,2.5);
          case 3: return r-50; case 4: planet(x,y); return std::sqrt(x*x+y*y)-110; default: return r-560; } }
#define GEO(n) real Geo##n(const Matrix<DDRMat>&X,const Vector<real>&){ return nz(phi(n,X(0),X(1))); }
    GEO(0) GEO(1) GEO(2) GEO(3) GEO(4) GEO(5)
    uint PhaseFn(const Bitset<6>&b){ if(!b.test(0)) return b.test(3)?1:4; if(!b.test(1)) return b.test(4)?2:5; if(!b.test(2)) return 0; return b.test(5)?6:3; }
    sint Refine( hmr::Element* e, const Matrix<DDRMat>& v ){
        Matrix<DDRMat> X=e->get_vertex_coords(); real x=0,y=0; for(uint i=0;i<4;i++){x+=X(i,0)/4;y+=X(i,1)/4;}
        real h=H0/std::pow(2.0,(double)e->get_level()), hb=H0/std::pow(2.0,LV); real d=1e9; for(int i=0;i<6;i++) d=std::min(d,std::abs(phi(i,x,y)));
        return h>1.01*std::max(hb,0.3*(d-0.75*h)) ? 1:0; }
    void Func_Const(Matrix<DDRMat>&a,Vector<Matrix<DDRMat>>&p,fem::Field_Interpolator_Manager*){a=p(0);}
    void Func_Twist(Matrix<DDRMat>&a,Vector<Matrix<DDRMat>>&p,fem::Field_Interpolator_Manager*F){
        real l=gLogger.get_action_data("NonLinearAlgorithm","Newton","Solve","LoadFactor"); auto X=F->get_IG_geometry_interpolator()->valx();
        a={{-X(1)*TWIST*l},{X(0)*TWIST*l}}; }
    void Func_Radial(Matrix<DDRMat>&a,Vector<Matrix<DDRMat>>&p,fem::Field_Interpolator_Manager*F){
        auto X=F->get_IG_geometry_interpolator()->valx(); real x=X(0),y=X(1),A=std::atan2(y,x)-M_PI/2; A=std::round(A/(2*M_PI/3))*2*M_PI/3+M_PI/2;
        x-=CD*std::cos(A); y-=CD*std::sin(A); real r=std::sqrt(x*x+y*y); x/=r;y/=r; a={{x*x,x*y},{x*y,y*y}}; }
    bool Output_Criterion(tsa::Time_Solver*){return true;}
    void OPTParameterList(Module_Parameter_Lists&a){a.set("is_optimization_problem",false);}
    void HMRParameterList(Module_Parameter_Lists&a){
        a.set("number_of_elements_per_dimension",58,58); a.set("domain_dimensions",1160.0,1160.0); a.set("domain_offset",OX,OY);
        a.set("lagrange_pattern","0");a.set("lagrange_orders","1");a.set("lagrange_output_meshes","0");a.set("bspline_pattern","0");a.set("bspline_orders","1");a.set("lagrange_to_bspline","0");
        a.set("refinement_buffer",1);a.set("staircase_buffer",1);a.set("refinement_function_names","Refine"); }
    void XTKParameterList(Module_Parameter_Lists&a){
        a.set("decompose",true);a.set("decomposition_type","conformal");a.set("enrich_mesh_indices","0");a.set("ghost_stab",true);a.set("multigrid",false);a.set("verbose",true);
        a.set("print_enriched_ig_mesh",false);a.set("exodus_output_XTK_ig_mesh",false);a.set("high_to_low_dbl_side_sets",true);a.set("only_generate_xtk_temp",false); }
    void GENParameterList(Module_Parameter_Lists&a){
        a.set("number_of_phases",7);a.set("phase_function_name","PhaseFn");
        for(int i=0;i<6;i++){ a(GEN::GEOMETRIES).add_parameter_list(prm::create_level_set_geometry_parameter_list(gen::Field_Type::USER_DEFINED));
            a.set("field_function_name","Geo"+std::to_string(i));
            if(i==0){a.set("number_of_refinements",LV);a.set("refinement_mesh_index",0);a.set("refinement_function_index",0);} } }
    void FEMParameterList(Module_Parameter_Lists&A){
        const std::string N[3]={"Sun","Planet","Ring"}; Parameter_List q("");
        auto phase=[&](std::string n,std::string i){q=prm::create_phase_parameter_list();q.set("phase_name",n);q.set("phase_indices",i);A(FEM::PHASES).add_parameter_list(q);};
        phase("PhaseVoid","0");phase("PhaseSun","1");phase("PhasePlanet","2");phase("PhaseRing","3");phase("PhaseBore","4");phase("PhasePin","5");phase("PhaseOut","6");phase("PhaseAll","1,2,3");
        auto prop=[&](std::string n,std::string p,std::string f){q=prm::create_property_parameter_list();q.set("property_name",n);q.set("function_parameters",p);q.set("value_function",f);A(FEM::PROPERTIES).add_parameter_list(q);};
        prop("PropE","206000","Func_Const");prop("PropNu","0.3","Func_Const");prop("PropBed","1e-05","Func_Const");prop("PropZero","0.0;0.0","Func_Const");prop("PropTwist","0.0;0.0","Func_Twist");prop("PropRadial","0.0","Func_Radial");
        for(auto n:N){ q=prm::create_constitutive_model_parameter_list();q.set("constitutive_name","Mat"+n);q.set("phase_name","Phase"+n);q.set("model_type",fem::Model_Type::PLANE_STRAIN);
            q.set("constitutive_type",(uint)fem::Constitutive_Type::STRUC_LIN_ISO);q.set("dof_dependencies",std::pair<std::string,std::string>("UX,UY","Displacement"));
            q.set("properties","PropE,YoungsModulus;PropNu,PoissonRatio");A(FEM::CONSTITUTIVE_MODELS).add_parameter_list(q); }
        auto sp=[&](std::string n,fem::Stabilization_Type t,std::string p,std::string ph,bool f){q=prm::create_stabilization_parameter_parameter_list();q.set("stabilization_name",n);q.set("stabilization_type",(uint)t);
            q.set("function_parameters",p);q.set("leader_phase_name",ph);if(f)q.set("follower_phase_name",ph);q.set("leader_properties","PropE,Material");A(FEM::STABILIZATION).add_parameter_list(q);};
        for(auto n:N){ sp("SPD"+n,fem::Stabilization_Type::DIRICHLET_NITSCHE,"100.0","Phase"+n,false); sp("SPC"+n,fem::Stabilization_Type::DIRICHLET_NITSCHE,"20;1.0","Phase"+n,false); sp("SPG"+n,fem::Stabilization_Type::GHOST_DISPL,"0.05","Phase"+n,true);}
        auto iwg=[&](std::string n,fem::IWG_Type t,fem::Element_Type b,std::string ph){q=prm::create_IWG_parameter_list();q.set("IWG_name",n);q.set("IWG_type",(uint)t);q.set("IWG_bulk_type",(uint)b);q.set("dof_residual","UX,UY");q.set("leader_phase_name","Phase"+ph);q.set("leader_dof_dependencies","UX,UY");};
        auto add=[&](){A(FEM::IWG).add_parameter_list(q);};
        for(auto n:N){ iwg("Bulk"+n,fem::IWG_Type::STRUC_LINEAR_BULK,fem::Element_Type::BULK,n);q.set("leader_constitutive_models","Mat"+n+",ElastLinIso"); if(n=="Planet")q.set("leader_properties","PropBed,Bedding"); add();
            iwg("Ghost"+n,fem::IWG_Type::GHOST_NORMAL_FIELD,fem::Element_Type::DOUBLE_SIDESET,n);q.set("follower_phase_name","Phase"+n);q.set("follower_dof_dependencies","UX,UY");q.set("stabilization_parameters","SPG"+n+",GhostSP");add(); }
        auto dir=[&](std::string n,std::string nb,std::string p){iwg("Dir"+n,fem::IWG_Type::STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE,fem::Element_Type::SIDESET,n);q.set("neighbor_phases",nb);q.set("leader_properties",p);
            q.set("leader_constitutive_models","Mat"+n+",ElastLinIso");q.set("stabilization_parameters","SPD"+n+",DirichletNitsche");add();};
        dir("Sun","PhaseBore","PropTwist,Dirichlet");dir("Planet","PhasePin","PropZero,Dirichlet;PropRadial,Select");dir("Ring","PhaseOut","PropZero,Dirichlet");
        auto con=[&](std::string n,std::string o){iwg("Con"+n+o,fem::IWG_Type::STRUC_LINEAR_CONTACT_NORMAL_NEUTRAL_NITSCHE_UNBIASED,fem::Element_Type::NONCONFORMAL_SIDESET,n);q.set("neighbor_phases","PhaseVoid");q.set("follower_phase_name","Phase"+o);
            q.set("follower_dof_dependencies","UX,UY");q.set("leader_constitutive_models","Mat"+n+",ElastLinIso");q.set("follower_constitutive_models","Mat"+o+",ElastLinIso");q.set("stabilization_parameters","SPC"+n+",NitscheInterface");q.set("analytical_jacobian",false);add();};
        con("Sun","Planet");con("Planet","Sun");con("Planet","Ring");con("Ring","Planet");
        for(int i=0;i<2;i++){q=prm::create_IQI_parameter_list();q.set("IQI_name",i?"IQIUY":"IQIUX");q.set("IQI_type",(uint)fem::IQI_Type::DOF);q.set("dof_quantity","UX,UY");q.set("leader_dof_dependencies","UX,UY");q.set("leader_phase_name","PhaseAll");q.set("vectorial_field_index",i);A(FEM::IQI).add_parameter_list(q);}
        for(auto n:N)for(int i=0;i<3;i++){q=prm::create_IQI_parameter_list();q.set("IQI_name","S"+std::to_string(i)+n);q.set("IQI_type",(uint)(i<2?fem::IQI_Type::NORMAL_STRESS:fem::IQI_Type::SHEAR_STRESS));q.set("leader_dof_dependencies","UX,UY");
            q.set("leader_constitutive_models","Mat"+n+",ElastLinIso");q.set("leader_phase_name","Phase"+n);q.set("vectorial_field_index",i);A(FEM::IQI).add_parameter_list(q);}
        A(FEM::COMPUTATION).set("is_analytical_forward",true);A.set("finite_difference_scheme_forward",(uint)fem::FDScheme_Type::POINT_3_CENTRAL);A.set("finite_difference_perturbation_size_forward",1e-6);
        A.set("finite_difference_perturbation_strategy",(uint)fem::Perturbation_Type::ABSOLUTE);A.set("nonconformal_integration_order",(uint)mtk::Integration_Order::BAR_6);
        A.set("nonconformal_max_negative_ray_length",-0.15);A.set("nonconformal_max_positive_ray_length",0.3); }
    void SOLParameterList(Module_Parameter_Lists&A){
        Parameter_List q=prm::create_linear_algorithm_parameter_list(sol::SolverType::AMESOS_IMPL);q.set("Solver_Type","Amesos_Mumps");A(SOL::LINEAR_ALGORITHMS).add_parameter_list(q);
        q=prm::create_linear_solver_parameter_list();A(SOL::LINEAR_SOLVERS).add_parameter_list(q);
        q=prm::create_nonlinear_algorithm_parameter_list();q.set("NLA_combined_res_jac_assembly",true);q.set("NLA_Linear_solver",0);q.set("NLA_max_iter",80);q.set("NLA_rel_res_norm_drop",1e-7);
        q.set("NLA_load_control_strategy",(uint)sol::SolverLoadControlType::Linear);q.set("NLA_load_control_factor",0.1);q.set("NLA_load_control_steps",5);q.set("NLA_load_control_relres",1e-2);q.set("NLA_relaxation_parameter",1.0);
        q.set("NLA_remap_strategy",(uint)sol::SolverRaytracingStrategy::EveryNthIteration);q.set("NLA_remap_load_step_frequency",1);q.set("NLA_remap_iteration_frequency",1);q.set("NLA_remap_residual_change_tolerance",-1e-2);
        A(SOL::NONLINEAR_ALGORITHMS).add_parameter_list(q);q=prm::create_nonlinear_solver_parameter_list();q.set("NLA_DofTypes","UX,UY");A(SOL::NONLINEAR_SOLVERS).add_parameter_list(q);
        q=prm::create_time_solver_algorithm_parameter_list();q.set("TSA_Num_Time_Steps",1);q.set("TSA_Time_Frame",10.0);A(SOL::TIME_SOLVER_ALGORITHMS).add_parameter_list(q);
        q=prm::create_time_solver_parameter_list();q.set("TSA_DofTypes","UX,UY");q.set("TSA_Output_Indices","0");q.set("TSA_Output_Criteria","Output_Criterion");A(SOL::TIME_SOLVERS).add_parameter_list(q);
        q=prm::create_preconditioner_parameter_list(sol::PreconditionerType::NONE);A(SOL::PRECONDITIONERS).add_parameter_list(q); }
    void MSIParameterList(Module_Parameter_Lists&a){a.set("UX",0);a.set("UY",0);}
    void VISParameterList(Module_Parameter_Lists&a){
        a.set("File_Name",std::pair<std::string,std::string>("./","out"));a.set("Mesh_Type",(uint)vis::VIS_Mesh_Type::FULL_DISCONTINUOUS);
        a.set("Set_Names","HMR_dummy_n_p1,HMR_dummy_c_p1,HMR_dummy_n_p2,HMR_dummy_c_p2,HMR_dummy_n_p3,HMR_dummy_c_p3");
        std::string f="UX,UY",t="NODAL,NODAL",i="IQIUX,IQIUY"; for(std::string n:{"Sun","Planet","Ring"})for(int k=0;k<3;k++)for(int e=0;e<2;e++){std::string s="S"+std::to_string(k)+n;f+=(e?",E":",N")+s;t+=e?",ELEMENTAL_AVG":",NODAL";i+=","+s;}
        a.set("Field_Names",f);a.set("Field_Type",t);a.set("IQI_Names",i);a.set("Save_Frequency",1);a.set("Time_Offset",0.1);a.set("Output_Index",0); }
    void MORISGENERALParameterList(Module_Parameter_Lists&){}
}
#ifdef __cplusplus
}
#endif
