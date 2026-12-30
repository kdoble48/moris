/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_OPT_Criteria_Interface.hpp
 *
 */

#pragma once

#include <functional>

#include "cl_Matrix.hpp"
#include "cl_Parameter_List.hpp"

namespace moris::opt
{
    class Criteria_Interface
    {
      private:
        bool             mEvaluated = false;
        Matrix< DDRMat > mSensitivities;

        // Called with the criteria values after every evaluation, if set
        std::function< void( const Vector< real >&, const Vector< real >& ) > mCriteriaObserver;

      protected:
        bool mInitializeOptimizationRestart = false;

        /// set by the optimizer for an evaluation whose design must not be redistanced in place (an inner GCMMA trial
        /// in reinit_on_accept_only mode); read on rank 0 by the workflow and broadcast there
        bool mReinitSuppressed = false;

        uint mReinitializeIterInterval = MORIS_UINT_MAX;
        uint mReinitializeIterFirst    = MORIS_UINT_MAX;

        uint mIter = 0;

      public:
        /**
         * Constructor
         */
        Criteria_Interface()
        {
        }

        /**
         * Destructor
         */
        virtual ~Criteria_Interface()
        {
        }

        /**
         * Initializes the vectors of ADV values, lower bounds, and upper bounds
         *
         * @param aADVs Initial ADVs to be filled.
         * @param aLowerBounds Lower ADV bounds to be filled.
         * @param aUpperBounds Upper ADV bounds to be filled.
         */
        virtual void initialize(
                Vector< real >& aADVs,
                Vector< real >& aLowerBounds,
                Vector< real >& aUpperBounds,
                Matrix< IdMat >&  aIjklIds ) = 0;

        /**
         * Gets the names of the ADVs, after initialize() has been called. ADVs behind the last entry have no name.
         *
         * @return vector of names, empty for ADVs without a name
         */
        virtual Vector< std::string >
        get_adv_names()
        {
            return {};
        }

        /**
         * Gets the criteria values given a new set of ADVs
         *
         * @return vector of criteria
         */
        Vector< real > get_criteria( Vector< real >& aNewADVs );

        /**
         * Sets a function to be called with the criteria values after every evaluation, e.g. for reporting progress.
         *
         * @param aObserver Function taking the vector of criteria and the vector of ADVs they were evaluated for
         */
        void
        set_criteria_observer( std::function< void( const Vector< real >&, const Vector< real >& ) > aObserver )
        {
            mCriteriaObserver = std::move( aObserver );
        }

        /**
         * Gets the derivatives of the criteria with respect to the advs, and computes if not already done
         *
         * @return matrix d(criteria)_i/d(adv)_j
         */
        Matrix< DDRMat > get_dcriteria_dadv();

        /**
         * indicates a request to restart the optimization
         *
         */
        bool
        get_restart_optimization()
        {
            return mInitializeOptimizationRestart;
        }

        /**
         * requests a restart of the optimization (e.g. when an optimization algorithm
         * produces a non-finite design and needs to be re-initialized from the current
         * design); the flag is cleared by the workflow on the restart's initialize
         */
        void
        request_restart_optimization()
        {
            mInitializeOptimizationRestart = true;
        }

        /**
         * Suppress (or allow) the in-place SDF redistance for the following criteria evaluations. Used by the native
         * MMA in reinit_on_accept_only mode: inner conservatism trials are evaluated at the raw subproblem solution,
         * only the accepted iterate is redistanced. Virtual so that an interface manager can forward it.
         */
        virtual void
        set_reinit_suppressed( bool aSuppressed )
        {
            mReinitSuppressed = aSuppressed;
        }

        bool
        is_reinit_suppressed() const
        {
            return mReinitSuppressed;
        }

        /**
         * Called by the native MMA (rank 0) once per ACCEPTED iterate, before it is redistanced: aPrevious is the
         * committed design of the previous iteration, aAccepted the accepted subproblem solution. Used by the workflow
         * to taper the in-place SDF redistance. Default: nothing.
         */
        virtual void
        notify_accepted_iterate( const Vector< real >& aPrevious, const Vector< real >& aAccepted )
        {
        }

        /** false once the in-place redistance has been tapered off (the optimizer then skips the accept evaluation) */
        virtual bool
        is_reinit_active() const
        {
            return true;
        }

        /**
         * Design direction of a direction-driven algorithm (TD_SLERP): the filtered topological derivative g~ of the
         * last criteria evaluation, a full ADV vector. Called on rank 0 (the optimizer's rank) right after an accepted
         * evaluation. Default: error (the interface has no direction).
         */
        virtual Vector< real >
        get_design_direction()
        {
            MORIS_ERROR( false,
                    "Criteria_Interface::get_design_direction - this criteria interface provides no design direction "
                    "(TD_SLERP needs the MORISGENERAL TD_OPERATOR sublist and the HMR_XTK workflow)." );
            return {};
        }

        /**
         * Inner product a^T M b with the mass matrix of the design field (full ADV vectors), the inner product of the
         * TD_SLERP update. Called on rank 0. Default: error.
         */
        virtual real
        mass_inner_product( const Vector< real >& aFirst, const Vector< real >& aSecond )
        {
            MORIS_ERROR( false,
                    "Criteria_Interface::mass_inner_product - this criteria interface provides no design mass matrix "
                    "(TD_SLERP needs the MORISGENERAL TD_OPERATOR sublist and the HMR_XTK workflow)." );
            return 0.0;
        }

        void
        set_reinitialize_iter( uint aReinitializeIter )
        {
            mReinitializeIterInterval = aReinitializeIter;
        }

        void
        set_first_reinitialize_iter( uint aReinitializeIter )
        {
            mReinitializeIterFirst = aReinitializeIter;
        }

      private:
        /**
         * Gets the criteria values given a new set of ADVs
         *
         * @return vector of criteria
         */
        virtual Vector< real > perform( Vector< real >& aNewADVs ) = 0;

        /**
         * Computes the derivatives of the criteria with respect to the advs
         *
         * @return matrix d(criteria)_i/d(adv)_j
         */
        virtual Matrix< DDRMat > compute_dcriteria_dadv() = 0;
    };
}
