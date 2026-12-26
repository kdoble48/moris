/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Command_Line.cpp
 *
 */

#include "cl_WRK_Command_Line.hpp"

#include <cstdlib>

namespace moris::wrk
{
    //--------------------------------------------------------------------------------------------------------------

    static bool ends_with( const std::string& aString, const std::string& aEnding )
    {
        // the file needs to have a name in addition to its ending
        return aString.size() > aEnding.size()
           and aString.compare( aString.size() - aEnding.size(), aEnding.size(), aEnding ) == 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    static bool is_integer( const std::string& aString )
    {
        char* tEnd = nullptr;
        std::strtol( aString.c_str(), &tEnd, 10 );
        return !aString.empty() and *tEnd == '\0';
    }

    //--------------------------------------------------------------------------------------------------------------

    Command_Line parse_command_line( int aArgc, const char* const aArgv[] )
    {
        Command_Line tOptions;

        for ( int iArgument = 1; iArgument < aArgc; iArgument++ )
        {
            const std::string tArgument = aArgv[ iArgument ];

            // Flags without a value
            if ( tArgument == "--help" or tArgument == "-h" )
            {
                // help is given regardless of the other arguments
                tOptions.mHelp = true;
                tOptions.mError.clear();
                return tOptions;
            }
            else if ( tArgument == "--meshgen" or tArgument == "-mg" )
            {
                tOptions.mMeshgen = true;
            }
            else if ( tArgument == "--check" )
            {
                tOptions.mCheck = true;
            }
            else if ( tArgument == "--check-geometry" )
            {
                tOptions.mCheckGeometry = true;
            }
            else if ( tArgument == "--pause" or tArgument == "-p" or tArgument == "--verbose" or tArgument == "-v" )
            {
                // evaluated in main() and by the logger
            }

            // Flags with a value
            else if ( tArgument == "--schema" or tArgument == "--status"
                      or tArgument == "--perf-level" or tArgument == "--perf-report"
                      or tArgument == "--outputlog" or tArgument == "-ol"
                      or tArgument == "--severity" or tArgument == "-sl"
                      or tArgument == "--directoutput" or tArgument == "-do" )
            {
                if ( iArgument + 1 >= aArgc )
                {
                    tOptions.mError = "Option " + tArgument + " requires a value.";
                    return tOptions;
                }
                const std::string tValue = aArgv[ ++iArgument ];

                if ( tArgument == "--schema" or tArgument == "--status" )
                {
                    // a flag in place of the file means that the file name has been forgotten
                    if ( tValue.empty() or tValue[ 0 ] == '-' )
                    {
                        tOptions.mError = "Option " + tArgument + " requires a file name, but is followed by \"" + tValue + "\".";
                        return tOptions;
                    }
                    ( tArgument == "--schema" ? tOptions.mSchemaFile : tOptions.mStatusFile ) = tValue;
                }
                else if ( tArgument == "--perf-report" )
                {
                    tOptions.mPerfFile = tValue;
                }
                else if ( tArgument != "--outputlog" and tArgument != "-ol" )
                {
                    if ( !is_integer( tValue ) )
                    {
                        tOptions.mError = "Option " + tArgument + " requires an integer, but is followed by \"" + tValue + "\".";
                        return tOptions;
                    }
                    if ( tArgument == "--perf-level" )
                    {
                        tOptions.mPerfLevelSet = true;
                        tOptions.mPerfLevel    = std::atoi( tValue.c_str() );
                    }
                }
            }

            // Input files
            else if ( ends_with( tArgument, ".so" ) or ends_with( tArgument, ".xml" ) or ends_with( tArgument, ".XML" ) )
            {
                std::string& tFile = ends_with( tArgument, ".so" ) ? tOptions.mSoFile : tOptions.mXmlFile;
                if ( !tFile.empty() )
                {
                    tOptions.mError = "Both " + tFile + " and " + tArgument + " are given. Give at most one .so and one .xml file.";
                    return tOptions;
                }
                tFile = tArgument;
            }

            // Everything else
            else if ( !tArgument.empty() and tArgument[ 0 ] == '-' )
            {
                tOptions.mError = "Unknown option " + tArgument + ".";
                return tOptions;
            }
            else
            {
                tOptions.mIgnoredArguments.push_back( tArgument );
            }
        }

        // Check that the arguments make sense together
        bool tHasInput = !tOptions.mSoFile.empty() or !tOptions.mXmlFile.empty();
        if ( !tOptions.mSchemaFile.empty() )
        {
            if ( tHasInput or tOptions.mCheck or tOptions.mCheckGeometry or tOptions.mMeshgen or !tOptions.mStatusFile.empty() )
            {
                tOptions.mError = "Option --schema does not run MORIS and cannot be combined with an input file, --check, --check-geometry, --meshgen, or --status.";
            }
        }
        else if ( tOptions.mCheckGeometry and ( tOptions.mCheck or tOptions.mMeshgen ) )
        {
            tOptions.mError = "Option --check-geometry cannot be combined with --check or --meshgen.";
        }
        else if ( !tHasInput )
        {
            tOptions.mError = "An input file is required. Provide an .so or an .xml file.";
        }

        return tOptions;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string get_command_line_help()
    {
        return "Usage: moris [options] <input>.so and/or <input>.xml\n"
               "\n"
               "Input:\n"
               "  <filename>.so             shared object file with MORIS input\n"
               "  <filename>.xml            xml file with MORIS input\n"
               "\n"
               "Options:\n"
               "  --help, -h                print this text\n"
               "  --version                 print the version; must be the only argument\n"
               "  --meshgen, -mg            only generate foreground and background meshes (for EXHUME project)\n"
               "  --check                   load and validate the input without running it\n"
               "  --check-geometry          cut the mesh of the first design, measure it, and stop\n"
               "  --schema <file>           write all input parameters as JSON; takes no input\n"
               "  --status <file>           append the progress of the run as JSON lines\n"
               "  --pause, -p               report process IDs and pause until user input (for debugging)\n"
               "  --perf-level <n>          performance report granularity (0 = run total .. 3 = full tree, < 0 off)\n"
               "  --perf-report <file>      path of the JSON performance report\n"
               "  --outputlog, -ol <file>   write a log file for every processor\n"
               "  --severity, -sl <n>       severity level of the console output (0 = everything)\n"
               "  --verbose, -v             same as --severity 0\n"
               "  --directoutput, -do <n>   format of the console output (1, 2, or 3)\n"
               "\n"
               "Every run writes its result to run.json in the working directory.\n"
               "\n"
               "Exit codes:\n"
               "  0  success\n"
               "  1  internal error\n"
               "  2  invalid command line\n"
               "  3  input could not be loaded or is invalid\n"
               "  4  error during the run\n";
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
