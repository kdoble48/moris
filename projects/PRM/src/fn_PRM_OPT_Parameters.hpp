/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_PRM_OPT_Parameters.hpp
 *
 */

#pragma once

#include "cl_Parameter_List.hpp"

namespace moris::opt
{
    enum class Optimization_Algorithm_Type
    {
        GCMMA,
        MMA,
        LBFGS,
        SQP,
        SWEEP,
        ROL,
        ADAM_PROJ,
        TD_SLERP
    };
}

namespace moris::prm
{
    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_opt_problem_parameter_list()
    {
        Parameter_List tParameterList( "Problem" );

        tParameterList.insert( "is_optimization_problem", false );        // Whether or not to use OPT
        tParameterList.insert( "workflow", "HMR_XTK" );                   // Workflow to use, HMR_XTK - standard workflow, STK_XTK
        tParameterList.insert( "problem", "user_defined" );               // OPT Problem class type
        tParameterList.insert( "restart_file", "" );                      // Name of restart file
        tParameterList.insert( "finite_difference_type", "none" );        // Type of finite differencing for gradients;
                                                                          // central, forward, backward, or none
        tParameterList.insert( "finite_difference_epsilons", "1E-8" );    // Epsilon(s) to use per ADV for finite differencing
        tParameterList.insert( "library", "" );                           // Path to a shared object file for user-defined functions
        tParameterList.insert( "constraint_types", "" );                  // Constraint types when the deck defines no get_constraint_types():
                                                                          // comma-separated 0 (equality) / 1 (inequality) per constraint, e.g. "1,1"
        tParameterList.insert( "objective", "" );                         // Objective as a formula of IQI names, instead of functions in the deck:
                                                                          // "IQIStrainEnergy / initial( IQIStrainEnergy )", where initial() is the first design
        tParameterList.insert( "constraints", "" );                       // Constraints as formulas with <=, >= or ==, separated by semicolons:
                                                                          // "IQIVolume <= 0.5; IQIMass >= 1"

        // Consolidated end-of-run performance report (per-module wall time + memory).
        // Granularity level: 0 = run total only, 1 = top-level modules, 2 = modules +
        // nested sub-regions, 3 = full nested tracer tree. < 0 disables the report.
        // Overridable at run time by the MORIS_PERF_LEVEL env var or the --perf-level CLI flag.
        tParameterList.insert( "performance_report_level", 1 );
        tParameterList.insert( "performance_report_file", "perf_report.json" );    // JSON report path (rank 0)

        tParameterList.insert( "reinitialize_interface_iter", INT_MAX );          // number of iterations until the interface will be reinitialized
        tParameterList.insert( "first_reinitialize_interface_iter", INT_MAX );    // number of iterations until the interface will be reinitialized

        // SDF reinitialization mode: "field_remap" (default), "interface" or "user_function"
        // "field_remap": Original mode - map solution field to target mesh
        // "interface": Compute exact SDF from XTK interface facets
        // "user_function": the deck function reinit_user_function maps the ADVs of the mapping sublist's adv_field design to
        //     new ADVs of the same size; called on the optimizer restart that reinitialize_interface_iter /
        //     first_reinitialize_interface_iter request (the optimizer state restarts at the new design)
        tParameterList.insert( "sdf_reinit_mode", "field_remap" );

        // user_function mode: name of the deck function Vector< real > f( const Vector< real >& aADVs, uint aIteration )
        tParameterList.insert( "reinit_user_function", "" );

        // Material phase index for sign determination in interface mode
        // Nodes in this phase get negative SDF (inside), others get positive (outside)
        tParameterList.insert( "sdf_reinit_material_phase", 0 );

        // Phases to exclude from interface facets (comma-separated, e.g., "0" or "0,2")
        // Use this to exclude external material zones from SDF interface
        tParameterList.insert( "sdf_exclude_phases", "" );

        // Initialize the design as a signed distance field on the first optimization
        // iteration (a one-time reinit at iter 1), so the optimizer starts from a true
        // SDF (|grad phi| = 1) rather than a raw, possibly-clipped level-set field.
        tParameterList.insert( "sdf_initialize_at_start", false );

        // Wean off the SDF reinitialization once the design has converged. When the relative
        // design-variable change between successive reinits, ||x_k - x_{k-1}||/||x_{k-1}||,
        // drops below this tolerance, the optimizer has settled and further reinits only perturb
        // the converged design -- so reinitialization is disabled for the rest of the run.
        // 0 = disabled (always reinitialize on schedule).
        tParameterList.insert( "sdf_reinit_wean_tol", 0.0 );

        // In-place (every-step) mode: the wean test is the optimizer's own step between ACCEPTED iterates,
        // ||psi_k - x_{k-1}|| / ||x_{k-1}|| (psi_k = accepted subproblem solution, x_{k-1} = committed design; the redistance
        // itself is not counted), and the redistance stops once it stays below sdf_reinit_wean_tol for this many
        // consecutive accepted iterations.
        tParameterList.insert( "sdf_reinit_wean_patience", 3 );

        // In-place mode: hard cutoff, no redistance after this many accepted iterations (0 = off)
        tParameterList.insert( "sdf_reinit_stop_iter", 0 );

        // Number of Laplacian smoothing iterations to apply after SDF reinitialization
        // 0 = disabled (default), 2-5 for aggressive smoothing to remove thin features
        tParameterList.insert( "sdf_smoothing_iterations", 0 );

        // Laplacian smoothing strength (lambda) per iteration
        // 0.0-1.0, smaller = lighter smoothing. Default 0.5
        tParameterList.insert( "sdf_smoothing_lambda", 0.5 );

        // Redistance the level set to a true SDF every iteration, applied in-place without a GCMMA
        // restart (each per-step correction is tiny, so the optimizer's asymptotes stay valid).
        // This keeps the field pinned near |grad phi|=1 at all times instead of letting it drift
        // and collapse between scheduled reinits. When enabled, smoothing is decoupled and applied
        // only every reinitialization_frequency iterations (on a clean SDF rather than a drifted one).
        // false (default) = original behavior: redistance + smooth + NaN/restart on the schedule.
        tParameterList.insert( "sdf_reinit_every_step", false );

        // diagnostics for the in-place redistance: log its footprint on every application (max |delta coefficient| on
        // the coefficients that touch cut cells and elsewhere, nodal sign flips, cut cells changed)
        tParameterList.insert( "sdf_reinit_diagnostics", false );

        // interface-preserving in-place redistance (MB-027): coefficients whose support reaches a possibly cut cell keep
        // their value, only the rest is replaced by the projected SDF, so the cut is bit-identical and repeated
        // redistances do not drift the criteria. The band can grow until every other cell keeps a strict sign.
        tParameterList.insert( "sdf_preserve_interface", false );

        // Gradient-explosion clip: cap each objective/constraint gradient entry at
        // grad_clip_factor x the median of the nonzero |entries| (the active-sensitivity
        // scale). Intended as a recovery tool for ill-conditioned designs where small XFEM
        // cut cells make a few dIQI/dADV entries explode (~1/cell_volume). Note that it
        // also caps legitimately large sensitivities, which can bias the descent direction.
        // <= 0 (default) = disabled, the raw gradient is passed to the optimizer.
        tParameterList.insert( "grad_clip_factor", 0.0 );

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_opt_interface_manager_parameter_list()
    {
        Parameter_List tParameterList( "Interface Manager" );

        tParameterList.insert( "shared_advs", false );                  // If all of the ADVs are shared between criteria interfaces
        tParameterList.insert( "parallel", false );                     // If to execute criteria evaluations in parallel
        tParameterList.insert( "num_processors_per_interface", "" );    // Matrix of processors to use per interface

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_opt_interface_parameter_list()
    {
        Parameter_List tParameterList( "Interface" );

        tParameterList.insert( "field_type", "user_defined" );    // OPT Interface class type
        tParameterList.insert( "library", "" );                   // Path to a shared object file for user-defined functions

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_gcmma_parameter_list()
    {
        Parameter_List tParameterList( "GCMMA" );

        tParameterList.insert( "algorithm", "gcmma" );    // Algorithm name, don't change
        tParameterList.insert( "restart_index", 0 );      // Restart iteration index
        tParameterList.insert( "max_its", 100 );          // Maximum number of iterations
        tParameterList.insert( "max_inner_its", 0 );      // Maximum inner iterations per every optimization iteration
        tParameterList.insert( "norm_drop", 1e-4 );       // Relative change in objective convergence criteria
        tParameterList.insert( "asymp_adapt0", 0.5 );     // Initial asymptote adaptation factor
        tParameterList.insert( "asymp_adaptb", 0.7 );     // Shrinking asymptote adaptation factor
        tParameterList.insert( "asymp_adaptc", 1.2 );     // Expanding asymptote adaptation factor
        tParameterList.insert( "step_size", 0.01 );       // GCMMA step size
        tParameterList.insert( "penalty", 100.0 );        // GCMMA constraint penalty
        tParameterList.insert( "version", 1 );            // GCMMA version

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_mma_parameter_list()
    {
        // Native in-tree GCMMA (cl_OPT_Algorithm_MMA). Same parameters as the TPL-backed "gcmma"
        // algorithm; only "algorithm" differs so the factory dispatches to the native solver.
        Parameter_List tParameterList( "MMA" );

        tParameterList.insert( "algorithm", "mma" );      // Algorithm name, don't change
        tParameterList.insert( "restart_index", 0 );      // Restart iteration index
        tParameterList.insert( "max_its", 100 );          // Maximum number of iterations
        tParameterList.insert( "max_inner_its", 0 );      // Maximum inner conservative cycles
        tParameterList.insert( "norm_drop", 1e-4 );       // KKT relative-residual accuracy
        tParameterList.insert( "asymp_adapt0", 0.5 );     // Initial asymptote adaptation factor
        tParameterList.insert( "asymp_adaptb", 0.7 );     // Shrinking asymptote adaptation factor
        tParameterList.insert( "asymp_adaptc", 1.2 );     // Expanding asymptote adaptation factor
        tParameterList.insert( "step_size", 0.01 );       // Move-limit step size
        tParameterList.insert( "penalty", 100.0 );        // Constraint penalty
        tParameterList.insert( "version", 1 );            // Reserved (2002 solve only)
        tParameterList.insert( "reinit_in_place", false );// In-place SDF redistance hook each iteration
        // with reinit_in_place and max_inner_its > 0: evaluate the inner conservatism trials at the raw subproblem
        // solution and redistance only the accepted iterate (one extra evaluation per iteration). false = every
        // evaluation is redistanced (the trials are then tested at R(psi) against an approximation built for psi)
        tParameterList.insert( "reinit_on_accept_only", false );
        // diagnostics: per trial, log approximation vs true criteria and the criteria at the other design (psi / R(psi)),
        // by one extra evaluation per trial
        tParameterList.insert( "debug_inner_trials", false );

        // Oscillation-adaptive per-ADV move limit (off by default => identical to the fixed step_size box).
        // Each ADV keeps its own move limit m_i (fraction of its range). After every accepted outer iteration,
        // for an ADV whose step reached its subproblem move bound (alfa/beta, not an ADV bound) in either of the
        // last two steps: a sign flip of the last two increments sets m_i = shrink * min(m_i, |last step|/range);
        // two increments of the same sign set m_i = grow * m_i. Then m_i is clamped to [move_adapt_min,
        // move_adapt_max]. With move_adapt_gate = false every ADV is adapted (the classic ungated rule).
        tParameterList.insert( "move_adapt", false );          // enable the per-ADV adaptive move limit
        tParameterList.insert( "move_adapt_gate", true );      // adapt only ADVs whose step hit the move bound
        tParameterList.insert( "move_adapt_shrink", 0.7 );     // factor on a sign flip of consecutive increments
        tParameterList.insert( "move_adapt_grow", 1.2 );       // factor on two increments of the same sign
        tParameterList.insert( "move_adapt_min", 1.0e-4 );     // floor of m_i (fraction of range)
        tParameterList.insert( "move_adapt_max", -1.0 );       // cap of m_i (fraction of range); < 0 => step_size
        tParameterList.insert( "move_adapt_init", -1.0 );      // initial m_i (e.g. on a warm restart); < 0 => step_size
        // Oscillation shrink (off by default; needs move_adapt and move_adapt_gate = true). The gated rule never adapts an
        // ADV whose steps stay inside its move box, so a period-2 cycle inside the box (e.g. with the asymptotes on their
        // 0.01 * range floor, which caps the step at 0.009 * range before the box does) is never damped. With
        // move_adapt_oscillation, each ADV the gate leaves out is adapted when both of its last two increments are
        // significant, |d| >= move_adapt_oscillation_tol * min( m_i, 0.009 ) * range_i: a sign flip sets m_i = move_adapt_shrink * m_i,
        // two increments of the same sign m_i = move_adapt_grow * m_i, then the clamp. Smaller increments (round-off, a
        // converged ADV) leave m_i unchanged. With restart_keep_state the last increment is kept across restarts.
        tParameterList.insert( "move_adapt_oscillation", false );      // also adapt ADVs that oscillate inside the box
        tParameterList.insert( "move_adapt_oscillation_tol", 0.25 );    // significant increment, fraction of min( m_i, 0.009 ) * range

        // Rise guard (off by default): when the current design is feasible (every constraint <= move_guard_feas) and
        // a trial step raises the objective by more than move_guard_rise * |f0|, the step is rejected and the move
        // box is multiplied by move_guard_shrink and the subproblem re-solved (up to move_guard_max_backtracks
        // times; the last trial is then accepted). With move_adapt the reduced limits persist. Catches a member
        // severed in one step, which neither asymptote nor oscillation rules anticipate.
        tParameterList.insert( "move_guard_rise", -1.0 );      // relative objective rise that rejects a step; < 0 off
        tParameterList.insert( "move_guard_feas", 2.0e-3 );    // the current design counts as feasible below this
        tParameterList.insert( "move_guard_shrink", 0.5 );     // move-box factor per rejected trial
        tParameterList.insert( "move_guard_max_backtracks", 4 );

        // Settled-design stop (off by default => the run ends at max_its or norm_drop, as before). The run also ends when,
        // over the last settled_window accepted steps, the objective stayed within settled_objective_change of its latest
        // value (max - min, relative) and no step changed the ADVs by more than settled_design_change of their range on
        // average, and every constraint of the latest design is <= settled_feasibility. A step accepted at the inner-loop
        // cap (max_inner_its) or a failed iteration starts the count again. Every iteration logs the measured values
        // ("MMA settled check"), so the tolerances can be tuned from the log of a run.
        tParameterList.insert( "settled_window", 0 );                  // accepted steps the design stays settled; 0 off
        tParameterList.insert( "settled_objective_change", 2.0e-3 );    // relative objective spread over the window
        tParameterList.insert( "settled_design_change", 2.0e-3 );       // mean ADV change per step (fraction of range)
        tParameterList.insert( "settled_feasibility", 1.0e-3 );         // largest constraint value of a settled design

        // Warm restart (off by default => every restart re-initializes the optimizer state, as before). With
        // restart_keep_state, a restart keeps: the per-ADV move limits, the asymptote widths (x - low, upp - x),
        // re-centred on the restart design, the conservatism weights raa0/raa, the constraint penalties, the
        // objective scale and the KKT reference residual; the first iterations after it continue the asymptote
        // history (factor 1) instead of resetting the asymptotes to x +- asymp_adapt0 * range. Widths and move steps
        // are kept in ADV units and re-expressed as fractions of the range the restarted problem provides (bounds
        // are always taken from the problem). An ADV whose restart design is further than
        // restart_keep_state_moved_fraction of its range from the design the state belongs to restarts fresh.
        // In-process restarts (reinitialization schedule, user_function re-fit, failed decomposition) keep the state
        // in memory. Every completed iteration also writes MMA_State_Alg_<a>_Iter_<N>.hdf5, N = the iteration of the
        // committed design's ADV_Alg_<a>_Iter_<N>.hdf5; restart_state_file loads one at the start of a new run.
        // The ADV order depends on the processor count. The state file stores the ADV IDs (IjklIds, as the ADV restart
        // file) and the processor count, and without a row map it is mapped to the current order by ID, so a state
        // written on any processor count restarts on any other. Where there are no IDs (a file written before they
        // were stored, or ADVs without IDs), the file is read in file order if the processor count is that of the file
        // (for an old file: that of the ADV restart file read with it), and the run stops otherwise. With
        // restart_state_row_map the positions are those of the file, as given; the IDs are not used.
        // Limitations:
        // - An in-process restart maps kept state slot i to ADV slot i (restart_state_row_map applies to
        //   restart_state_file only). When the restart replaces the design and reuses a slot for a different variable
        //   (e.g. a re-fit that re-assigns ADVs), that variable inherits the slot's asymptote widths and move limit,
        //   unless it lies further than restart_keep_state_moved_fraction of its range from the slot's kept design.
        // - The convergence reference (the KKT residual the norm drop is measured against) stays that of the first
        //   design of the run, or of the run that wrote restart_state_file; it is not re-derived at the restart design.
        tParameterList.insert( "restart_keep_state", false );
        tParameterList.insert( "restart_keep_state_moved_fraction", 0.25 );    // <= 0: no ADV counts as moved
        tParameterList.insert( "restart_state_file", "" );                     // MMA_State_*.hdf5 of a previous run
        // new ADV index -> ADV index in restart_state_file (-1 = fresh state), e.g. after a prune; empty = identity
        // (same number of ADVs): integers separated by commas or whitespace, inline or in a text file (_file)
        tParameterList.insert( "restart_state_row_map", "" );
        tParameterList.insert( "restart_state_row_map_file", "" );

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_lbfgs_parameter_list()
    {
        Parameter_List tParameterList( "LBFGS" );

        tParameterList.insert( "algorithm", "lbfgs" );    // Algorithm name, don't change
        tParameterList.insert( "restart_index", 0 );      // Restart iteration index
        tParameterList.insert( "max_its", 10 );           // maximum optimization iterations allowed
        tParameterList.insert( "num_corr", 5 );           // number of limited memory corrections used in the LBFGS update

        tParameterList.insert( "num_function_evaluations", 1000 );       // maximum number of function calls in inner iteration
        tParameterList.insert( "norm_drop", 1.0e-8 );                    // convergence criterion (converted internally to criterion used by LBFGS algorithm)
        tParameterList.insert( "grad_tol", 0.0 );                        // convergence criterion based on projected gradients
        tParameterList.insert( "internal_lbfgs_print_severity", -1 );    // -1 suppresses all printing

        tParameterList.insert( "step_size", "1.0" );                 // default step size, 1.0 is for no modification
        tParameterList.insert( "outer_iteration_index", "0" );       // iterations to start the lbfgs
        tParameterList.insert( "number_inner_iterations", "10" );    // number of inner iterations

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_sqp_parameter_list()
    {
        Parameter_List tParameterList( "SQP" );

        tParameterList.insert( "algorithm", "sqp" );    // Algorithm name, don't change

        tParameterList.insert( "restart_index", 0 );    // Restart iteration index

        // Printing
        tParameterList.insert( "Major print level", 1 );      // Controls the amount of output to print each major iteration.
        tParameterList.insert( "Minor print level", 1 );      // Controls the amount of output during the QP subproblems.
        tParameterList.insert( "Print file", 0 );             // Change to >0 to print output to file.
        tParameterList.insert( "Summary file", 0 );           // Change to >0 to print summary to file.
        tParameterList.insert( "Print frequency", 100 );      // Every nth minor iteration we print output to file.
        tParameterList.insert( "Log frequency", 100 );        // Related to print frequency.
        tParameterList.insert( "Summary frequency", 100 );    // Every nth minor iteration we print output to file.
        tParameterList.insert( "Timing level", 3 );           // prints CPU times

        // SQP method
        tParameterList.insert( "Major iterations limit", 1000 );                // number of allowed major iterations
        tParameterList.insert( "Minor iterations limit", 500 );                 // number of allowed minor iterations
        tParameterList.insert( "Iterations limit", 10000 );                     // number of total minor iterations allowed over all major iterations
        tParameterList.insert( "Major step limit", 2.0 );                       // limits the change in variable during line search
        tParameterList.insert( "Superbasics limit", 500 );                      // places a limit on the storage of super basic variables
        tParameterList.insert( "New superbasics limit", 99 );                   // controls early termination of QPs
        tParameterList.insert( "linesearch_type", "Derivative linesearch" );    // other options are:
                                                                                // "Non-derivative line-search"
        tParameterList.insert( "Linesearch tolerance", 0.9 );                   // controls accuracy of line search
        tParameterList.insert( "Function precision", 3e-13 );                   // relative accuracy with which nonlinear functions are computed
        tParameterList.insert( "Difference interval", 5.5e-7 );                 // sets the interval for forward differencing
        tParameterList.insert( "Central difference interval", 6.7e-5 );         // sets the interval for central differencing
        tParameterList.insert( "Proximal point method", 1 );                    // satisfies linear constraints near initial guess
        tParameterList.insert( "Violation limit", 10.0 );                       // limit on maximum constraint violation after line search
        tParameterList.insert( "Unbounded step size", 1.0e18 );                 // determines unboundedness of line search step size
        tParameterList.insert( "Unbounded objective value", 1.0e15 );           // determines unboundedness of objective
        tParameterList.insert( "Infinite bound size", 1.0e+20 );                // any upper bound greater than this value is regarded as infinity

        // QP subproblems
        tParameterList.insert( "Elastic weight", 2.0e+4 );      // weighting of infeasibility in the objective of the QP subproblem
        tParameterList.insert( "Partial price", 1 );            // reduces the work required for each "pricing" operation
        tParameterList.insert( "Pivot tolerance", 3.7e-11 );    // guards the basis matrix from becoming singular

        // Hessian approximation
        tParameterList.insert( "hessian_type", "Hessian Full memory" );    // Method for storing and updating the Hessian.
                                                                           // Set to "Hessian Limited memory" for variables > 75.
        tParameterList.insert( "Hessian frequency", 999999 );              // for full memory Hessian
        tParameterList.insert( "Hessian updates", 20 );                    // for limited memory Hessian

        // Frequencies
        tParameterList.insert( "Expand frequency", 10000 );        // for anti-cycling procedure
        tParameterList.insert( "Factorization frequency", 50 );    // for basis updates

        // LU options
        tParameterList.insert( "LU factor tolerance", 10.0 );                  // limits size of multipliers in L
        tParameterList.insert( "LU update tolerance", 10.0 );                  // limits size of multipliers in L during updates
        tParameterList.insert( "LU density tolerance", 0.6 );                  // handles sparsity of LU factorization
        tParameterList.insert( "LU singularity tolerance", 2e-6 );             // handles guard against singularity during factorization
        tParameterList.insert( "lu_pivoting_type", "LU Partial Pivoting" );    // Related to LU factorization. Other options are
                                                                               // "LU Rook Pivoting" - more costly and stable
                                                                               // "LU Complete Pivoting" - more costly and stable

        // Convergence Tolerances
        tParameterList.insert( "Major optimality tolerance", 1e-6 );     // target accuracy of the dual variable
        tParameterList.insert( "Minor optimality tolerance", 5e-7 );     // Also related to target accuracy of the dual variable
        tParameterList.insert( "Major feasibility tolerance", 1e-6 );    // feasibility with respect to nonlinear constraints
        tParameterList.insert( "Feasibility tolerance", 1e-6 );          // See minor feasibility tolerance (deprecated)
        tParameterList.insert( "Minor feasibility tolerance", 1e-6 );    // feasibility with respect to linear constraints

        // Derivative checking
        tParameterList.insert( "Verify level", 0 );    // Finite difference check on derivatives computed by user-provided routines

        // Scaling
        tParameterList.insert( "Scale option", 1 );         // flag for scaling of constraints and variables
        tParameterList.insert( "Scale tolerance", 0.9 );    // affects effectiveness with which constraint matrix is scaled

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_sweep_parameter_list()
    {
        Parameter_List tParameterList( "Sweep" );

        tParameterList.insert( "algorithm", "sweep" );                     // Algorithm name, don't change
        tParameterList.insert( "num_evaluations_per_adv", "10" );          // Uniformly sweep each adv with this many evaluation points per adv
                                                                           // Can specify different number per adv, or one value (applies to all advs)
        tParameterList.insert( "custom_adv_evaluations", "" );             // Evaluate with ADVs at specified values, overrides num_evaluations_per_adv
        tParameterList.insert( "include_bounds", true );                   // Allow evaluations with ADVs at the lower and upper bounds
        tParameterList.insert( "evaluate_objectives", true );              // Calculate and output the objective at each point
        tParameterList.insert( "evaluate_constraints", true );             // Calculate and output the constraints at each point
        tParameterList.insert( "evaluate_objective_gradients", true );     // Calculate and output the objective gradients at each point
        tParameterList.insert( "evaluate_constraint_gradients", true );    // Calculate and output the constraint gradients at each point
        tParameterList.insert( "finite_difference_type", "none" );         // Type of finite differencing for gradients;
                                                                           // central, forward, backward, all, or none
        tParameterList.insert( "finite_difference_epsilons", "1E-8" );     // Use finite differencing to obtain gradients with these epsilons
        tParameterList.insert( "finite_difference_adv_indices", "" );      // Indices of ADVs with respect to which sensitivities are computed by FD
        tParameterList.insert( "save", true );                             // Save the sweep evaluations in "hdf5_path"
        tParameterList.insert( "print", false );                           // Print the sweep evaluations to the screen with moris::print
        tParameterList.insert( "hdf5_path", "" );                          // Path and file name for saving if "save" is set to true

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    inline Parameter_List
    create_rol_parameter_list()
    {
        // Trilinos ROL (Rapid Optimization Library) trust-region optimizer -- the algorithm family
        // Sandia's Plato uses. Curated keys map onto ROL's Teuchos ParameterList (see rol_solve);
        // set "xml_file" to a ROL parameter XML (e.g. Plato's rol_inputs.xml) to bypass these keys.
        Parameter_List tParameterList( "ROL" );

        tParameterList.insert( "algorithm", "rol" );    // Algorithm name, don't change
        tParameterList.insert( "restart_index", 0 );    // Restart iteration index
        tParameterList.insert( "max_its", 100 );        // Maximum number of (outer) iterations

        // Step / trust-region / Lin-More configuration
        tParameterList.insert( "step_type", "Trust Region" );          // "Trust Region" or "Augmented Lagrangian"
        tParameterList.insert( "subproblem_model", "Lin-More" );       // trust-region subproblem model
        tParameterList.insert( "subproblem_solver", "Truncated CG" );  // trust-region subproblem solver
        tParameterList.insert( "initial_tr_radius", 10.0 );            // initial trust-region radius
        tParameterList.insert( "max_tr_radius", 5.0e3 );               // maximum trust-region radius

        // Hessian approximation (secant)
        tParameterList.insert( "secant_type", "Limited-Memory BFGS" );    // Hessian approximation type
        tParameterList.insert( "secant_storage", 10 );                    // secant history length

        // Augmented-Lagrangian outer loop (used when general constraints are present)
        tParameterList.insert( "use_augmented_lagrangian", true );      // wrap constraints in an AL outer loop
        tParameterList.insert( "subproblem_iteration_limit", 25 );      // inner (TR) subproblem iteration cap per AL outer step
        tParameterList.insert( "al_initial_penalty", 10.0 );           // AL initial penalty parameter
        tParameterList.insert( "al_penalty_growth", 100.0 );           // AL penalty growth factor

        // Status-test tolerances
        tParameterList.insert( "gradient_tol", 1.0e-10 );      // gradient (optimality) tolerance
        tParameterList.insert( "constraint_tol", 1.0e-10 );    // constraint (feasibility) tolerance
        tParameterList.insert( "step_tol", 1.0e-14 );          // step tolerance

        // Optional full ROL ParameterList XML; empty -> build the list from the curated keys above
        tParameterList.insert( "xml_file", "" );

        // Constraint handling: "rol" = ROL's Type-G Augmented-Lagrangian solver (multipliers update only when
        // an inner solve converges; L-BFGS memory and TR radius restart every outer iteration);
        // "persistent" = PHR augmented Lagrangian driven by MORIS: max_its outer iterations of at most
        // subproblem_iteration_limit Lin-More steps each, one secant and TR radius kept across outers, and
        // multipliers updated after every outer iteration.
        tParameterList.insert( "al_mode", "rol" );
        tParameterList.insert( "al_initial_multiplier", -1.0 );      // persistent: < 0 -> least-squares estimate
        tParameterList.insert( "al_feasibility_reduction", 0.25 );   // persistent: grow penalty if violation > this x previous
        tParameterList.insert( "al_max_penalty", 1.0e8 );            // persistent: penalty cap

        // Stop after this many forward (criteria) solves and return the last accepted iterate; <= 0: unlimited
        tParameterList.insert( "max_forward_solves", 0 );

        return tParameterList;
    }

    inline Parameter_List
    create_adam_proj_parameter_list()
    {
        // Adam with an exact one-constraint projection (Algorithm_Adam_Projected; 3DGS-style first-order method)
        Parameter_List tParameterList( "ADAM_PROJ" );

        tParameterList.insert( "algorithm", "adam_proj" );    // Algorithm name, don't change
        tParameterList.insert( "restart_index", 0 );          // Restart iteration index
        tParameterList.insert( "max_its", 300 );              // iterations (each: >= 1 forward + 1 adjoint solve)

        tParameterList.insert( "learning_rate", 0.5 );            // initial base learning rate, ADV units
        tParameterList.insert( "learning_rate_pattern", "" );     // per-ADV multipliers cycled over ADVs ("" = all 1)
        tParameterList.insert( "lr_decay_final", 0.01 );          // exponential decay: lr(last) = this x lr(first)
        tParameterList.insert( "adam_beta1", 0.9 );
        tParameterList.insert( "adam_beta2", 0.999 );
        tParameterList.insert( "adam_epsilon", 1.0e-8 );

        tParameterList.insert( "projection_mask", "" );           // 0/1 (or weights) cycled over ADVs ("" = all)
        tParameterList.insert( "projection_direction", "uniform" );  // "uniform" (the mask) | "gradient" (masked dg/dx)
        tParameterList.insert( "projection_mode", "equality" );   // "equality": g = 0 always; "inequality": only if g > 0
        tParameterList.insert( "projection_tol", 2.0e-4 );        // |g| tolerance of the 1D root find
        tParameterList.insert( "projection_max_its", 4 );         // secant corrections (forward solves) per iteration
        tParameterList.insert( "tangent_moments", true );         // Adam on the objective gradient tangent to g

        return tParameterList;
    }

    inline Parameter_List
    create_td_slerp_parameter_list()
    {
        // Topological-derivative level-set evolution on the unit sphere (Algorithm_TD_Slerp; Amstutz and Andrae 2006,
        // Teixeira et al. 2025 Algorithm 1): phi <- [sin((1-k) theta) phi/|phi|_M + sin(k theta) g~/|g~|_M] / sin(theta),
        // g~ the filtered topological derivative of the criteria interface (MORISGENERAL TD_OPERATOR), M its mass matrix.
        // No gradients and no constraints are used; the objective is the deck's J (compliance + l |Omega|).
        Parameter_List tParameterList( "TD_SLERP" );

        tParameterList.insert( "algorithm", "td_slerp" );    // Algorithm name, don't change
        tParameterList.insert( "restart_index", 0 );         // accepted-iteration index to resume from (restart_file holds phi)
        tParameterList.insert( "max_its", 200 );             // maximum number of accepted iterations (exit N_MAX)

        tParameterList.insert( "theta_tol", 1.0 );             // exit THETA (converged) once theta < theta_tol (degrees)
        tParameterList.insert( "theta_pi_tol", 1.0 );          // exit THETA_PI once theta > 180 - theta_pi_tol (degrees)
        tParameterList.insert( "kappa_init", 1.0 );            // step fraction of the first trial of every iteration
        tParameterList.insert( "kappa_min", 9.765625e-4 );     // line search fails (exit LINE_SEARCH) once kappa < kappa_min (2^-10)
        tParameterList.insert( "accept_rel_tol", 1.0e-10 );    // accept a trial if J_t <= J_i (1 + accept_rel_tol) (non-strict)
        tParameterList.insert( "kappa_policy", "reset" );      // "reset": kappa = kappa_init every iteration; "carry": start
                                                               // from the previous accepted kappa (Amstutz and Andrae 2006)
        tParameterList.insert( "normalize_start", true );      // divide the start phi_0 by |phi_0|_M (and evaluate it again)

        return tParameterList;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Creates an optimization algorithm parameter list depending on the optimziation algorithm type given.
     *
     * @param aOptimizationAlgorithmType Type of optimization algorithm supported
     * @return Parameter list
     */
    inline Parameter_List create_optimization_algorithm_parameter_list( opt::Optimization_Algorithm_Type aOptimizationAlgorithmType )
    {
        switch ( aOptimizationAlgorithmType )
        {
            case opt::Optimization_Algorithm_Type::GCMMA:
                return create_gcmma_parameter_list();
            case opt::Optimization_Algorithm_Type::MMA:
                return create_mma_parameter_list();
            case opt::Optimization_Algorithm_Type::LBFGS:
                return create_lbfgs_parameter_list();
            case opt::Optimization_Algorithm_Type::SQP:
                return create_sqp_parameter_list();
            case opt::Optimization_Algorithm_Type::SWEEP:
                return create_sweep_parameter_list();
            case opt::Optimization_Algorithm_Type::ROL:
                return create_rol_parameter_list();
            case opt::Optimization_Algorithm_Type::ADAM_PROJ:
                return create_adam_proj_parameter_list();
            case opt::Optimization_Algorithm_Type::TD_SLERP:
                return create_td_slerp_parameter_list();
            default:
                MORIS_ERROR( false, "Unknown optimization algorithm type provided." );
                return Parameter_List( "Error" );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::prm
