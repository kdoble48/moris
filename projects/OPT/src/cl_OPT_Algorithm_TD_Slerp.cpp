/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_OPT_Algorithm_TD_Slerp.cpp
 *
 * Topological-derivative level-set evolution on the unit sphere (see header).
 */

#include <algorithm>
#include <cmath>

#include "cl_OPT_Algorithm_TD_Slerp.hpp"
#include "cl_Communication_Tools.hpp"
#include "cl_Logger.hpp"
#include "cl_Tracer.hpp"

namespace moris::opt
{
    //------------------------------------------------------------------------------

    namespace
    {
        const real gDegToRad = M_PI / 180.0;

        // relative growth of the objective that counts as rounding in the line search
        const real gObjectiveRounding = 1.0e-10;
    }    // namespace

    //------------------------------------------------------------------------------

    std::string
    Algorithm_TD_Slerp::get_exit_name( Exit aExit )
    {
        switch ( aExit )
        {
            case Exit::NONE:
                return "NONE";
            case Exit::THETA:
                return "THETA";
            case Exit::THETA_PI:
                return "THETA_PI";
            case Exit::N_MAX:
                return "N_MAX";
            case Exit::LINE_SEARCH:
                return "LINE_SEARCH";
            case Exit::G_ZERO:
                return "G_ZERO";
        }
        return "UNKNOWN";
    }

    //------------------------------------------------------------------------------

    Algorithm_TD_Slerp::Algorithm_TD_Slerp( const Parameter_List& aParameterList )
            : mThetaTol( aParameterList.get< real >( "theta_tol" ) )
            , mKappaInit( aParameterList.get< real >( "kappa_init" ) )
            , mKappaMin( aParameterList.get< real >( "kappa_min" ) )
            , mNormalizeStart( aParameterList.get< bool >( "normalize_start" ) )
    {
        mRestartIndex         = aParameterList.get< sint >( "restart_index" );
        mMaxIterationsInitial = aParameterList.get< sint >( "max_its" );
        mMaxIterations        = mMaxIterationsInitial;

        const std::string tPolicy = aParameterList.get< std::string >( "kappa_policy" );
        MORIS_ERROR( tPolicy == "reset" || tPolicy == "carry",
                "Algorithm_TD_Slerp: kappa_policy must be \"reset\" or \"carry\" (got \"%s\").",
                tPolicy.c_str() );
        mKappaCarry = tPolicy == "carry";

        MORIS_ERROR( mKappaInit > 0.0 && mKappaInit <= 1.0, "Algorithm_TD_Slerp: kappa_init must be in (0, 1]." );
        MORIS_ERROR( mKappaMin > 0.0 && mKappaMin <= mKappaInit, "Algorithm_TD_Slerp: kappa_min must be in (0, kappa_init]." );
        MORIS_ERROR( mThetaTol > 0.0 && mThetaTol < 90.0, "Algorithm_TD_Slerp: theta_tol must be between 0 and 90 degrees." );
        MORIS_ERROR( mMaxIterationsInitial >= 0 && mRestartIndex >= 0, "Algorithm_TD_Slerp: max_its and restart_index must be >= 0." );

        MORIS_LOG_INFO(
                "TD_SLERP initialized: max_its=%d, restart_index=%d, theta_tol=%.4g deg, kappa_init=%.6g, kappa_min=%.6g, "
                "kappa_policy=%s, normalize_start=%s",
                (int)mMaxIterations,
                (int)mRestartIndex,
                mThetaTol,
                mKappaInit,
                mKappaMin,
                tPolicy.c_str(),
                mNormalizeStart ? "true" : "false" );
    }

    //------------------------------------------------------------------------------

    Algorithm_TD_Slerp::~Algorithm_TD_Slerp() {}

    //------------------------------------------------------------------------------

    uint
    Algorithm_TD_Slerp::solve( uint aCurrentOptAlgInd, std::shared_ptr< Problem > aOptProb )
    {
        Tracer tTracer( "OptimizationAlgorithm", "TDSlerp", "Solve" );

        mRunning          = opt::Task::wait;
        mCurrentOptAlgInd = aCurrentOptAlgInd;
        mProblem          = aOptProb;

        if ( par_rank() == 0 )
        {
            this->td_slerp_solve();

            mRunning = opt::Task::exit;
            this->communicate_running_status();
        }
        else
        {
            this->dummy_solve();
        }

        uint tOptIter = gLogger.get_opt_iteration();
        gLogger.set_iteration( "OPT", "Manager", "Perform", tOptIter );

        return tOptIter;
    }

    //------------------------------------------------------------------------------

    real
    Algorithm_TD_Slerp::mass_inner( const Vector< real >& aFirst, const Vector< real >& aSecond )
    {
        return mProblem->mass_inner_product( aFirst, aSecond );
    }

    //------------------------------------------------------------------------------

    real
    Algorithm_TD_Slerp::mass_norm( const Vector< real >& aVector )
    {
        real tSquare = this->mass_inner( aVector, aVector );
        MORIS_ERROR( std::isfinite( tSquare ) && tSquare >= 0.0,
                "Algorithm_TD_Slerp: non-finite or negative squared M norm (%e); is M symmetric positive definite?",
                tSquare );
        return std::sqrt( tSquare );
    }

    //------------------------------------------------------------------------------

    void
    Algorithm_TD_Slerp::check_bounds( const Vector< real >& aADVs )
    {
        const Vector< real >& tLower = mProblem->get_lower_bounds();
        const Vector< real >& tUpper = mProblem->get_upper_bounds();
        for ( uint iADV = 0; iADV < aADVs.size(); iADV++ )
        {
            MORIS_ERROR( std::isfinite( aADVs( iADV ) ), "Algorithm_TD_Slerp: non-finite design coefficient %u.", iADV );
            MORIS_ERROR( aADVs( iADV ) > tLower( iADV ) && aADVs( iADV ) < tUpper( iADV ),
                    "Algorithm_TD_Slerp: design coefficient %u = %e at or beyond its bounds [%e, %e]; the update has no bound "
                    "projection (it would leave the sphere): raise discretization bounds.",
                    iADV,
                    aADVs( iADV ),
                    tLower( iADV ),
                    tUpper( iADV ) );
        }
    }

    //------------------------------------------------------------------------------

    real
    Algorithm_TD_Slerp::evaluate( Vector< real >& aADVs )
    {
        this->check_bounds( aADVs );

        // the evaluation advances the optimization iteration: write the restart file under the index before it
        const uint tOptIter = gLogger.get_opt_iteration();
        this->write_advs_to_file( aADVs, tOptIter );

        const Vector< real > tSubmitted = aADVs;
        this->compute_design_criteria( aADVs );
        mNumEvaluations++;

        // the workflow must not edit the design (in-place reinitialization): the iterate would leave the sphere
        real tChange = 0.0;
        for ( uint iADV = 0; iADV < aADVs.size(); iADV++ )
        {
            tChange = std::max( tChange, std::abs( aADVs( iADV ) - tSubmitted( iADV ) ) );
        }
        MORIS_ERROR( tChange == 0.0,
                "Algorithm_TD_Slerp: the criteria evaluation changed the design (max change %e); switch off level-set "
                "reinitialization (reinitialize_interface_iter, sdf_*) for TD_SLERP.",
                tChange );

        const real tObjective = this->get_objectives()( 0 );
        MORIS_ERROR( std::isfinite( tObjective ), "Algorithm_TD_Slerp: non-finite objective at evaluation %u.", mNumEvaluations );
        return tObjective;
    }

    //------------------------------------------------------------------------------

    real
    Algorithm_TD_Slerp::evaluate_start( Vector< real >& aPhi )
    {
        // M is available only once an evaluation has built it, so the start is evaluated as given first
        real       tObjective = this->evaluate( aPhi );
        const real tNorm      = this->mass_norm( aPhi );
        MORIS_ERROR( tNorm > 0.0, "Algorithm_TD_Slerp: the start design has zero M norm." );

        // a restart is on the unit sphere already
        if ( mNormalizeStart && std::abs( tNorm - 1.0 ) > 1.0e-12 )
        {
            for ( real& iCoefficient : aPhi )
            {
                iCoefficient = iCoefficient / tNorm;
            }
            tObjective = this->evaluate( aPhi );
        }
        MORIS_LOG_INFO( "TD_SLERP start: |phi_0|_M = %.15e as given, %.15e used (J = %.15e)", tNorm, this->mass_norm( aPhi ), tObjective );
        return tObjective;
    }

    //------------------------------------------------------------------------------

    Vector< real >
    Algorithm_TD_Slerp::fetch_direction()
    {
        Vector< real > tDirection = mProblem->get_design_direction();
        MORIS_ERROR( tDirection.size() == mProblem->get_num_advs(),
                "Algorithm_TD_Slerp: design direction has %zu entries, %u ADVs.",
                tDirection.size(),
                mProblem->get_num_advs() );
        return tDirection;
    }

    //------------------------------------------------------------------------------

    real
    Algorithm_TD_Slerp::compute_angle( const Vector< real >& aPhi, const Vector< real >& aDirection )
    {
        const real tCos = this->mass_inner( aPhi, aDirection ) / ( this->mass_norm( aPhi ) * this->mass_norm( aDirection ) );
        return std::acos( std::max( -1.0, std::min( 1.0, tCos ) ) ) / gDegToRad;
    }

    //------------------------------------------------------------------------------

    Algorithm_TD_Slerp::Exit
    Algorithm_TD_Slerp::check_exit( real aTheta, uint aIteration ) const
    {
        if ( aTheta < mThetaTol )
        {
            return Exit::THETA;
        }
        if ( aTheta > 180.0 - mThetaTol )
        {
            if ( aIteration == (uint)mRestartIndex )
            {
                MORIS_LOG_WARNING(
                        "TD_SLERP: theta = %.4f deg at the first iteration (g~ ~ -s phi): check the sign "
                        "convention (material phase on the negative side, the TD's sign).",
                        aTheta );
            }
            return Exit::THETA_PI;
        }
        return aIteration >= (uint)mMaxIterations ? Exit::N_MAX : Exit::NONE;
    }

    //------------------------------------------------------------------------------

    bool
    Algorithm_TD_Slerp::line_search(
            const Vector< real >& aPhi,
            const Vector< real >& aDirection,
            real                  aTheta,
            real                  aObjective,
            uint                  aIteration,
            Vector< real >&       aTrial,
            real&                 aTrialObjective )
    {
        const real tNormPhi  = this->mass_norm( aPhi );
        const real tNormG    = this->mass_norm( aDirection );
        const real tThetaRad = aTheta * gDegToRad;
        const real tSinTheta = std::sin( tThetaRad );
        const real tFirst    = mKappaCarry && !mKappaHistory.empty() ? mKappaHistory.back() : mKappaInit;

        for ( real tKappa = tFirst; tKappa >= mKappaMin; tKappa *= 0.5 )
        {
            // the great circle through phi and g~
            const real tSinPhi = std::sin( ( 1.0 - tKappa ) * tThetaRad );
            const real tSinG   = std::sin( tKappa * tThetaRad );
            for ( uint iADV = 0; iADV < aPhi.size(); iADV++ )
            {
                aTrial( iADV ) = ( tSinPhi * aPhi( iADV ) / tNormPhi + tSinG * aDirection( iADV ) / tNormG ) / tSinTheta;
            }

            // rounding: back onto the unit sphere
            const real tNormTrial = this->mass_norm( aTrial );
            for ( real& iCoefficient : aTrial )
            {
                iCoefficient = iCoefficient / tNormTrial;
            }

            aTrialObjective      = this->evaluate( aTrial );
            const bool tAccepted = aTrialObjective <= aObjective + gObjectiveRounding * std::abs( aObjective );

            MORIS_LOG_INFO( "TD_SLERP iter %u trial: kappa = %.10g J = %.15e (J_i = %.15e) %s",
                    aIteration + 1,
                    tKappa,
                    aTrialObjective,
                    aObjective,
                    tAccepted ? "accepted" : "rejected" );

            if ( tAccepted )
            {
                mKappaHistory.push_back( tKappa );
                return true;
            }
        }
        return false;
    }

    //------------------------------------------------------------------------------

    void
    Algorithm_TD_Slerp::td_slerp_solve()
    {
        const uint tNumADVs = mProblem->get_num_advs();
        MORIS_ERROR( tNumADVs > 0, "Algorithm_TD_Slerp: no design variables." );

        mNumAccepted    = (uint)mRestartIndex;
        mNumEvaluations = 0;
        mObjectiveHistory.clear();
        mThetaHistory.clear();
        mKappaHistory.clear();

        Vector< real > tPhi = mProblem->get_advs();
        real           tJ   = this->evaluate_start( tPhi );
        Vector< real > tTrial( tNumADVs );
        real           tJTrial = 0.0;

        while ( true )
        {
            // tPhi was evaluated last: keep its criteria, a rejected trial overwrites them
            Matrix< DDRMat > tObjectives  = mProblem->get_objectives();
            Matrix< DDRMat > tConstraints = mProblem->get_constraints();
            Vector< real >   tG           = this->fetch_direction();

            mObjectiveHistory.push_back( tJ );
            if ( this->mass_norm( tG ) == 0.0 )
            {
                MORIS_LOG_INFO( "TD_SLERP iter %u: J = %.15e, |g~|_M = 0", mNumAccepted, tJ );
                mExit = Exit::G_ZERO;
                break;
            }

            const real tTheta = this->compute_angle( tPhi, tG );
            mThetaHistory.push_back( tTheta );
            MORIS_LOG_INFO( "TD_SLERP iter %u: J = %.15e theta = %.12f deg", mNumAccepted, tJ, tTheta );

            mExit = this->check_exit( tTheta, mNumAccepted );
            if ( mExit != Exit::NONE )
            {
                break;
            }

            if ( !this->line_search( tPhi, tG, tTheta, tJ, mNumAccepted, tTrial, tJTrial ) )
            {
                // the last restart file holds the accepted design again, the problem its objective and constraints
                this->write_advs_to_file( tPhi );
                mProblem->set_objectives_and_constraints( tObjectives, tConstraints );
                MORIS_LOG_INFO( "TD_SLERP iter %u: line search failed below kappa_min = %.6g; restored phi_%u (J = %.15e)",
                        mNumAccepted + 1,
                        mKappaMin,
                        mNumAccepted,
                        tJ );
                mExit = Exit::LINE_SEARCH;
                break;
            }

            tPhi = tTrial;
            tJ   = tJTrial;
            mNumAccepted++;
        }

        MORIS_LOG_INFO( "TD_SLERP exit %s: accepted iterations %u (restart_index %d), evaluations %u, J = %.15e, theta = %.12f deg",
                get_exit_name( mExit ).c_str(),
                mNumAccepted,
                (int)mRestartIndex,
                mNumEvaluations,
                tJ,
                mThetaHistory.empty() ? 0.0 : mThetaHistory.back() );
    }

    //------------------------------------------------------------------------------

}    // namespace moris::opt
