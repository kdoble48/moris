/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Command_Line.hpp
 *
 */

#pragma once

#include <string>

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

namespace moris::wrk
{
    /**
     * Exit codes of the MORIS executable. Tools rely on these numbers, so do not renumber them.
     */
    enum class Exit_Code
    {
        SUCCESS        = 0,
        INTERNAL_ERROR = 1,    // error outside of the stages below
        USAGE_ERROR    = 2,    // invalid command line
        INPUT_ERROR    = 3,    // input files could not be loaded or are invalid
        RUN_ERROR      = 4     // error while setting up or performing the workflow
    };

    /**
     * Options given on the command line of the MORIS executable.
     */
    struct Command_Line
    {
        bool mHelp    = false;
        bool mMeshgen = false;
        bool mCheck   = false;
        bool mCheckGeometry = false;

        // Files, empty if not given
        std::string mSoFile;
        std::string mXmlFile;
        std::string mSchemaFile;
        std::string mStatusFile;

        // Performance report settings, overriding the input file if given
        bool        mPerfLevelSet = false;
        sint        mPerfLevel    = 0;
        std::string mPerfFile;

        // Arguments that have no meaning to MORIS
        Vector< std::string > mIgnoredArguments;

        // Description of what is wrong with the command line, empty if it is valid
        std::string mError;
    };

    /**
     * Interprets the command line. Does not print, log, or throw; problems are described in the returned struct.
     *
     * @param aArgc Number of arguments, including the name of the executable
     * @param aArgv Arguments
     * @return Options
     */
    Command_Line parse_command_line( int aArgc, const char* const aArgv[] );

    /**
     * Gets the description of the command line options.
     *
     * @return Help text
     */
    std::string get_command_line_help();
}    // namespace moris::wrk
