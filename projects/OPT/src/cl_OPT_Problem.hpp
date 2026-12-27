/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_OPT_Problem.hpp
 *
 */

#pragma once

#include "core.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_OPT_Criteria_Interface.hpp"
#include "cl_Parameter_List.hpp"

namespace moris::opt
{
    class Problem
    {

      private:
        std::shared_ptr< Criteria_Interface > mInterface;

        Vector< real >   mUpperBounds;                 // upper bounds on ADV vector
        Vector< real >   mLowerBounds;                 // lower bounds on ADV vector
        Matrix< DDSMat > mConstraintTypes;             // flags for types of constraints
        Matrix< DDRMat > mObjectives = { { 0.0 } };    // objectives (always 1)
        Matrix< DDRMat > mConstraints;                 // constraints
        Matrix< DDRMat > mObjectiveGradient;           // full gradient of the objectives with respect to the ADVs
        Matrix< DDRMat > mConstraintGradient;          // full gradient of the constraints with respect to the ADVs

        // Gradient fallback: store previous iteration's gradients for explosion detection
        Matrix< DDRMat > mPrevObjectiveGradient;       // previous iteration objective gradient
        Matrix< DDRMat > mPrevConstraintGradient;      // previous iteration constraint gradient
        real mPrevObjGradNorm  = 0.0;                  // previous objective gradient norm
        real mPrevConGradNorm  = 0.0;                  // previous constraint gradient norm
        real mPrevObjGradMax   = 0.0;                  // last HEALTHY max |objective gradient entry|
        real mPrevConGradMax   = 0.0;                  // last HEALTHY max |constraint gradient entry|
        bool mHasPrevGradients = false;                 // whether previous gradients are valid
        real mGradExplosionRatio = 1.0e6;              // (legacy) norm ratio threshold, kept for diagnostics
        real mGradClipFactor     = 0.0;                // clip entries above this x the median nonzero |gradient|; <= 0 = off (set via "grad_clip_factor")

        real           mConstraintStep = 0.0;          // largest share that a design has to lose of a constrained amount; 0 = off
        Vector< real > mConstraintRelief;              // factor on the limit of each constraint for the current design, at least 1

        std::string mRestartFile;                      // Restart file
        sint        mRestartFileNumProcs = -1;         // Processor count of the restart file read (-1: none read)

        real mADVNormTolerance = 1e-12;                // Tolerance for determining whether ADV vector has changed

        uint mNumObjectives;                           // Number of objectives (should be one)
        uint mNumConstraints;                          // Number of constraints

      protected:
        Vector< real > mADVs;        // Abstract Design Variable vector
        Vector< real > mCriteria;    // vector of criteria values
        Matrix< IdMat >  mIjklIds;     // ijklIds for restart
        Vector< std::string > mADVNames;    // names of the first ADVs, empty for ADVs without a name

      public:
        /**
         * Constructor
         *
         * @param aParameterList Parameter list for constructing the problem
         * @param aInterface Interface class written for other module
         */
        Problem(
                Parameter_List&                        aParameterList,
                std::shared_ptr< Criteria_Interface >& aInterface );

        /**
         * Destructor
         */
        virtual ~Problem();

        /**
         * Get the number of advs
         */
        uint get_num_advs()
        {
            return mADVs.size();
        }

        /**
         * Get the number of objectives (should almost always be 1)
         */
        uint get_num_objectives()
        {
            return mNumObjectives;
        }

        /**
         * Get the number of constraints
         */
        uint get_num_constraints()
        {
            return mNumConstraints;
        }

        /**
         * Get number of equality constraints
         */
        uint get_num_equality_constraints();

        /**
         * Get reference to the adv vector
         */
        Vector< real >& get_advs()
        {
            return mADVs;
        }

        /**
         * Computes design criteria for given ADV vector.
         *
         * @param vector of ADV values
         */
        void compute_design_criteria( Vector< real >& aNewADVs );

        /**
         * Computes analytically the criteria gradients for current ADV vector of problem
         */
        void compute_design_criteria_gradients( const Vector< real >& aNewADVs );

        /**
         * Get reference to the adv upper bounds
         *
         * @return vector of upper bounds
         */
        Vector< real >& get_upper_bounds()
        {
            return mUpperBounds;
        }

        /**
         * Get reference to the adv lower bounds
         *
         * @return vector of lower bounds
         */
        Vector< real >& get_lower_bounds()
        {
            return mLowerBounds;
        }

        /**
         * Gets the names of the ADVs, separated by commas and in the order of the ADV vector
         *
         * @return names, up to the last ADV that has one; empty if no ADV has a name
         */
        std::string get_adv_names() const;

        Matrix< IdMat >& get_ijklIDs()
        {
            return mIjklIds;
        }

        /**
         * Processor count the ADV restart file of this run was written on (its ADV order belongs to that count)
         *
         * @return processor count, -1 if no restart file was read
         */
        sint get_restart_file_num_procs() const
        {
            return mRestartFileNumProcs;
        }

        /**
         * Initializes the ADVs and the upper and lower bounds, plus gets constraint types
         */
        void initialize();

        /**
         * Gets the largest share that a design has to lose of a constrained amount, see the parameter constraint_step.
         *
         * @return Share, 0 if the full limits always apply
         */
        real get_constraint_step() const
        {
            return mConstraintStep;
        }

        /**
         * get restart optimization flag
         */
        bool restart_optimization()
        {
            return mInterface->get_restart_optimization();
        }

        /**
         * request a restart of the optimization (re-initializes the problem from the
         * current design); used by algorithms to recover from non-finite iterates
         */
        void request_restart()
        {
            mInterface->request_restart_optimization();
        }

        /**
         * suppress (or allow) the in-place SDF redistance of the following criteria evaluations
         * (native MMA, reinit_on_accept_only: inner trials are not redistanced)
         */
        void set_reinit_suppressed( bool aSuppressed )
        {
            mInterface->set_reinit_suppressed( aSuppressed );
        }

        /** forward an accepted iterate to the interface (SDF taper) */
        void notify_accepted_iterate( const Vector< real >& aPrevious, const Vector< real >& aAccepted )
        {
            mInterface->notify_accepted_iterate( aPrevious, aAccepted );
        }

        /** whether the in-place redistance is still active (not tapered off) */
        bool is_reinit_active() const
        {
            return mInterface->is_reinit_active();
        }

        /**
         * Checks that the constraints are given in the correct order (equality constraints first)
         *
         * @return bool, if order is correct
         */
        bool check_constraint_order();

        /**
         * Gets the objective values
         *
         * @return vector of objectives
         */
        const Matrix< DDRMat >& get_objectives();

        /**
         * Gets the constraint values
         *
         * @return vector of constraints
         */
        const Matrix< DDRMat >& get_constraints();

        /**
         * Sets objective and  constraint values
         *
         * @param[in] aObjectives - vector of objectives
         * @param[in] aConstraints - vector of constraints
         */
        void set_objectives_and_constraints(
                const Matrix< DDRMat >& aObjectives,
                const Matrix< DDRMat >& aConstraints );

        /**
         * Returns the objective gradient, and computes it if not already available.
         *
         * @return full derivative matrix d(objective)_i/d(adv)_j
         */
        const Matrix< DDRMat >& get_objective_gradients();

        /**
         * Returns the constraint gradient, and computes it if not already available.
         *
         * @return full derivative matrix d(constraint)_i/d(adv)_j
         */
        const Matrix< DDRMat >& get_constraint_gradients();

        /**
         * Modifies the optimization solution. Not currently implemented.
         */
        void scale_solution();

        /**
         * Update the optimization problem. Not currently implemented.
         */
        void update_problem();

        /**
         * Gets the constraint types
         *
         * @return vector of integers, 0 = equality constraint, 1 = inequality constraint
         */
        virtual Matrix< DDSMat > get_constraint_types() = 0;

      public:
        /**
         * Map values read from a restart file to the current ADV layout. An entry whose file ijkl ID is a real ID goes
         * to the position of that ID in the current layout; an ID that is not found is an error. An entry without an ID
         * (gNoID: ADVs not tied to a mesh entity) keeps its position.
         *
         * @param aFileIjklIds ijkl IDs in the order of the file
         * @param aIjklIds ijkl IDs in the current order
         * @param aFileValues values in the order of the file
         * @return values in the current order
         */
        static Vector< real > map_restart_values_to_layout(
                const Matrix< IdMat >& aFileIjklIds,
                const Matrix< IdMat >& aIjklIds,
                const Vector< real >&  aFileValues );

      private:
        /**
         * Read restart file
         */
        void read_restart_file();

        /**
         * Moves the limits of the inequality constraints that are far from met closer to the current design, by the parameter
         * constraint_step.
         */
        void relax_constraints();

        /**
         * Override the ADV values given by the interface. Optional.
         */
        virtual void override_advs(){
            // ADVs remain unchanged in base implementation
        };

        /**
         * Calculates the objective value
         *
         * @return vector of objectives
         */
        virtual Matrix< DDRMat > compute_objectives() = 0;

        /**
         * Calculates the constraint values
         *
         * @return vector of constraints
         */
        virtual Matrix< DDRMat > compute_constraints() = 0;

        /**
         * Calculates the derivative of the objectives with respect to the advs
         *
         * @return matrix d(objective)_i/d(adv)_j
         */
        virtual Matrix< DDRMat > compute_dobjective_dadv() = 0;

        /**
         * Calculates the derivative of the objective with respect to the criteria.
         *
         * @return matrix d(objective)_i/d(criteria)_j
         */
        virtual Matrix< DDRMat > compute_dobjective_dcriteria() = 0;

        /**
         * Calculates the derivative of the constraints with respect to the advs
         *
         * @return matrix d(constraints)_i/d(adv)_j
         */
        virtual Matrix< DDRMat > compute_dconstraint_dadv() = 0;

        /**
         * Calculates the derivative of the constraints with respect to the criteria.
         *
         * @return matrix d(constraint)_i/d(criteria)_j
         */
        virtual Matrix< DDRMat > compute_dconstraint_dcriteria() = 0;
    };
}
