/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_OPT_Manager.cpp
 *
 */

#include "cl_OPT_Manager.hpp"

#include <utility>
#include "fn_OPT_create_problem.hpp"
#include "fn_OPT_create_interface.hpp"
#include "fn_OPT_create_algorithm.hpp"
#include "cl_Communication_Tools.hpp"

// Logger package
#include "cl_Logger.hpp"
#include "cl_Tracer.hpp"

namespace moris::opt
{
    // -------------------------------------------------------------------------------------------------------------

    Manager::Manager(
            const Module_Parameter_Lists&              aParameterLists,
            const Vector< std::shared_ptr< Criteria_Interface > >& aInterfaces,
            std::shared_ptr< Library_IO >                          aLibrary )
            : Manager(
                      aParameterLists( 2 ),
                      create_problem(
                              aParameterLists( 0 )( 0 ),
                              create_interface(
                                      aParameterLists( 1 ),
                                      aInterfaces ),
                              std::move( aLibrary ) ) )
    {
    }

    // -------------------------------------------------------------------------------------------------------------

    Manager::Manager(
            const Submodule_Parameter_Lists& aAlgorithmParameterLists,
            std::shared_ptr< Problem >      aProblem )
            : mProblem( std::move( aProblem ) )
    {
        // Construct Algorithm cell
        uint tNumAlgorithms = aAlgorithmParameterLists.size();

        for ( uint tAlgorithmIndex = 0; tAlgorithmIndex < tNumAlgorithms; tAlgorithmIndex++ )
        {
            // With trial designs, each one would get a limit of its own, and none would ever meet it
            const Parameter_List& tParameters = aAlgorithmParameterLists( tAlgorithmIndex );
            MORIS_ERROR( mProblem->get_constraint_step() == 0.0 or ( tParameters.get< std::string >( "algorithm" ) == "mma" and tParameters.get< sint >( "max_inner_its" ) == 0 ),
                    "The parameter constraint_step needs an algorithm that evaluates one design in each step: MMA with max_inner_its = 0." );

            mAlgorithms.push_back( create_algorithm( tParameters ) );
        }
    }

    // -------------------------------------------------------------------------------------------------------------

    Manager::~Manager()
    {
    }

    // -------------------------------------------------------------------------------------------------------------

    void Manager::perform()
    {
        // Trace optimization
        Tracer tTracer( "OPT", "Manager", "Perform" );

        // initialize the problem
        mProblem->initialize();

        for ( uint i = 0; i < mAlgorithms.size(); i++ )
        {
            // solve the optimization problem based on the algorithm cell
            uint tOptIteration = mAlgorithms( i )->solve( i, mProblem );

            this->reinitialize( i, tOptIteration );

            // scale the solution of the optimization problem
            mProblem->scale_solution();

            // update the optimization problem
            mProblem->update_problem();
        }
    }

    // -------------------------------------------------------------------------------------------------------------

    void Manager::reinitialize(
            uint aI,
            uint aOptIteration )
    {
        // The restart request can originate on processor 0 only (the optimization algorithm's
        // solve loop -- e.g. the non-finite-iterate guards -- runs on rank 0 while the other
        // ranks are in dummy_solve), but Problem::initialize() below is collective. Synchronize
        // the decision so all processors take the same branch; one-sided entry deadlocks.
        bool tRestart = all_lor( mProblem->restart_optimization() );

        if ( tRestart )
        {
            mAlgorithms( aI )->set_restart_index( aOptIteration - 1 );

            mProblem->initialize();

            uint tOptIteration = mAlgorithms( aI )->solve( aI, mProblem );

            this->reinitialize( aI, tOptIteration );
        }
    }

    // -------------------------------------------------------------------------------------------------------------

    Vector< real > Manager::get_advs()
    {
        return mProblem->get_advs();
    }

    // -------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Manager::get_objectives()
    {
        return mProblem->get_objectives();
    }

    // -------------------------------------------------------------------------------------------------------------
    }
