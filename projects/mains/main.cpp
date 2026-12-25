/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * main.cpp
 *
 */

#include <iostream>
#include <exception>
#include <ios>
#include <limits>

#include "cl_Communication_Manager.hpp"      // COM/src
#include "cl_Logger.hpp"                     // MRS/IOS/src
#include "cl_Performance_Reporter.hpp"       // MRS/IOS/src
#include "cl_Git_info.hpp"                   // MRS/IOS/src
#include "banner.hpp"                        // COR/src
#include "cl_WRK_Command_Line.hpp"           // WRK/src
#include "cl_WRK_Run_Reporter.hpp"           // WRK/src
#include <Kokkos_Core.hpp>

moris::Comm_Manager gMorisComm;
moris::Logger       gLogger;

using namespace moris;
//---------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char* argv[] );

//---------------------------------------------------------------

void moris_pause( int& argc, char* argv[] )
{
    // go through user arguments and look for flags
    for ( int k = 0; k < argc; ++k )
    {
        // user requests delayed start
        if ( std::string( argv[ k ] ) == "--pause" || std::string( argv[ k ] ) == "-p" )
        {
            // communicate process ids
            pid_t tPId = getpid();

            Matrix< DDSMat > tPIdVec;
            allgather_scalar( tPId, tPIdVec );

            if ( par_rank() == 0 )
            {
                // print process Ids
                for ( int i = 0; i < par_size(); ++i )
                {
                    fprintf( stderr, "Process Rank %d ID: %d\n", i, tPIdVec( i ) );
                }

                std::string dummy;

                std::cout << "Press enter to continue . . .\n"
                          << std::flush;
                std::getline( std::cin, dummy );
            }
        }
    }

    // wait until all processors are ready to continue
    barrier();
}

//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

int main( int argc, char* argv[] )
{
    // Check for --version flag before any initialization
    if ( argc == 2 && ( std::string( argv[1] ) == "--version" || std::string( argv[1] ) == "-v" ) )
    {
        moris::git_info tGitInfo;
        std::cout << "MORIS " << tGitInfo.get_git_hash() << std::endl;
        std::cout << "Branch: " << tGitInfo.get_git_branch() << std::endl;
        return 0;
    }
    
    // report uncaught exceptions and exit with a meaningful exit code
    std::set_terminate( wrk::Run_Reporter::handle_termination );

    // print help or a problem with the arguments before any initialization
    const wrk::Command_Line tOptions = wrk::parse_command_line( argc, argv );
    if ( tOptions.mHelp || !tOptions.mError.empty() )
    {
        return fn_WRK_Workflow_Main_Interface( argc, argv );
    }

    // initialize MORIS global communication manager
    gMorisComm = moris::Comm_Manager( &argc, &argv );

    // delay start of execution for attaching debugger to process
    moris_pause( argc, argv );

    // Kokkos::initialize(argc, argv);

    // set severity level 0 - all outputs
    gLogger.initialize( argc, argv );

    // print banner
    moris::print_banner( argc, argv );

    fprintf( stdout, "par_rank() = %d \n", (int)par_rank() );

    int tRet = fn_WRK_Workflow_Main_Interface( argc, argv );

    // Kokkos::finalize_all();

    // emit the consolidated performance report (while MPI is still live for cross-rank reduction)
    gPerfReporter.finalize();

    // finalize MORIS global communication manager
    gMorisComm.finalize();

    return tRet;
}
