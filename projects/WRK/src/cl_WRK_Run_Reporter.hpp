/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Run_Reporter.hpp
 *
 */

#pragma once

#include <chrono>
#include <fstream>
#include <map>
#include <string>
#include <utility>

#include "cl_Logger.hpp"
#include "cl_Vector.hpp"
#include "cl_WRK_Command_Line.hpp"
#include "fn_WRK_Geometry_Check.hpp"
#include "fn_WRK_Narrowest_Neck.hpp"
#include "fn_WRK_Wall_Thickness.hpp"
#include "moris_typedefs.hpp"

namespace moris::wrk
{
    /**
     * A file written by a run.
     */
    struct Run_Output
    {
        std::string mKind;             // "exodus", "hdf5", or "vtk"
        std::string mPath;             // relative to the directory of run.json if inside of it, otherwise absolute
        uint        mIteration = 0;    // optimization iteration
    };

    /**
     * Reports the progress and the result of a run in a machine-readable form.
     *
     * Progress is appended to the status file with one JSON object per line. The result is written to the run
     * file once the run has ended. See projects/WRK/doc/Machine_Readable_Output.md for both formats.
     */
    class Run_Reporter
    {
      private:
        // modification time and size of a file
        using File_State = std::pair< long long, unsigned long long >;

        // Reporter used by handle_termination()
        static Run_Reporter* mActiveReporter;

        bool          mIsWriter;
        std::ofstream mStatusStream;
        std::string   mRunFile;

        std::chrono::steady_clock::time_point mStartTime;

        // Logger that reports stages to this object
        Logger* mObservedLogger = nullptr;

        // Exit code if the run fails now
        Exit_Code mFailureCode = Exit_Code::INPUT_ERROR;
        bool      mFinished    = false;

        // Last reported values
        std::string           mLastStage;
        bool                  mHasIteration   = false;
        uint                  mLastIteration  = 0;
        uint                  mNumEvaluations = 0;
        Vector< std::string > mCriteriaNames;
        Vector< real >        mCriteria;
        Vector< std::string > mDesignVariableNames;
        Vector< real >        mDesignVariables;
        bool                  mHasGeometry = false;
        Geometry_Summary      mGeometry;
        Vector< Thin_Walls >  mWalls;
        uint                  mNumberOfDimensions = 0;
        real                  mMinimumWallCells   = 0.0;
        real                  mThinWallShare      = 0.0;

        Vector< Narrowest_Neck > mNecks;
        real                     mMinimumNeckCells = 0.0;

        // Directories searched for output files, and what they contained before the run
        Vector< std::string >               mOutputDirectories;
        std::map< std::string, File_State > mInitialFiles;

      public:
        /**
         * Constructor. Removes the run file of a previous run, so that an old result cannot be mistaken for the
         * result of this run.
         *
         * @param aStatusFile File to append the status to, empty for no status
         * @param aRunFile File to write the result to, empty for no result
         * @param aIsWriter Whether this processor writes the files
         */
        Run_Reporter(
                const std::string& aStatusFile,
                const std::string& aRunFile,
                bool               aIsWriter );

        /**
         * Destructor. Reports a failure if the run has not been finished, i.e. if an exception is passing through.
         */
        ~Run_Reporter();

        Run_Reporter( const Run_Reporter& )            = delete;
        Run_Reporter& operator=( const Run_Reporter& ) = delete;

        /**
         * Reports the start of the run.
         *
         * @param aMode "run", "meshgen", "check", or "check-geometry"
         * @param aInputFiles Input files
         * @param aNumberOfProcessors Number of processors
         */
        void start(
                const std::string&           aMode,
                const Vector< std::string >& aInputFiles,
                uint                         aNumberOfProcessors );

        /**
         * Reports that a part of MORIS has started working, unless it is the same part as last reported.
         *
         * @param aStage Name of the stage, e.g. the module
         * @param aType Entity performing the stage
         * @param aAction What the entity does
         */
        void stage(
                const std::string& aStage,
                const std::string& aType,
                const std::string& aAction );

        /**
         * Reports a stage every time an entity signs in to the logger, until this reporter is destroyed.
         *
         * @param aLogger Logger to observe
         */
        void observe_logger( Logger& aLogger );

        /**
         * Reports something that is likely a mistake in the input, but does not prevent the run.
         *
         * @param aMessage Description
         */
        void warning( const std::string& aMessage );

        /**
         * Reports evaluated criteria, preceded by the iteration if it is a new one.
         *
         * @param aIteration Optimization iteration, 0 for a forward analysis
         * @param aCriteria Criteria values
         */
        void criteria( uint aIteration, const Vector< real >& aCriteria );

        /**
         * Sets the names of the criteria. They are only reported if there is one for each criterion.
         *
         * @param aNames Criteria names
         */
        void set_criteria_names( const Vector< std::string >& aNames );

        /**
         * Sets the design variables the next criteria are for. Only the ones with a name are reported.
         *
         * @param aNames Names, empty for design variables without a name
         * @param aValues Values, may have more entries than there are names
         */
        void set_design_variables(
                const Vector< std::string >& aNames,
                const Vector< real >&        aValues );

        /**
         * Sets the measures of the cut mesh, to be written to the run file.
         *
         * @param aGeometry Measures and findings
         */
        void set_geometry( const Geometry_Summary& aGeometry );

        /**
         * Sets the thin walls of the current design.
         *
         * @param aWalls Thin walls of each phase with material
         * @param aNumberOfDimensions 2 or 3
         * @param aMinimumCells Number of cells that a wall needs
         * @param aThinWallShare Share of the surface that may have thinner walls
         */
        void set_walls( const Vector< Thin_Walls >& aWalls, uint aNumberOfDimensions, real aMinimumCells, real aThinWallShare );

        /**
         * Sets the narrowest necks of the current design.
         *
         * @param aNecks Narrowest neck of each phase with material
         * @param aNumberOfDimensions 2 or 3
         * @param aMinimumCells Number of cells that a neck needs
         */
        void set_necks( const Vector< Narrowest_Neck >& aNecks, uint aNumberOfDimensions, real aMinimumCells );

        /**
         * Adds directories to search for output files. This has to be done before the output files are written.
         *
         * @param aDirectories Directories, where empty is the working directory
         */
        void add_output_directories( const Vector< std::string >& aDirectories );

        /**
         * Sets the exit code to be used if the run fails from here on.
         *
         * @param aFailureCode Exit code
         */
        void set_failure_code( Exit_Code aFailureCode );

        /**
         * Reports the end of the run and writes the run file. Only the first call has an effect.
         *
         * @param aExitCode Exit code
         * @param aError Description of the error, empty if there is none
         */
        void finish( Exit_Code aExitCode, const std::string& aError = "" );

        /**
         * Gets all output files that have been written since their directories were added.
         *
         * @return Output files, sorted by path
         */
        Vector< Run_Output > get_outputs() const;

        /**
         * Handles an uncaught exception: reports the failure and exits with the appropriate exit code. To be
         * registered with std::set_terminate() by the executable.
         *
         * This is used instead of catching exceptions in main(). Catching unwinds the stack, which signs out
         * all active tracers. Signing out is a collective MPI operation, so MORIS would hang if only some of the
         * processors encounter an error. Furthermore, some errors in MORIS terminate without an exception.
         */
        [[noreturn]] static void handle_termination();

      private:
        /**
         * Gets the time since the start of the run.
         *
         * @return Time in seconds
         */
        real get_elapsed_time() const;

        /**
         * Appends one line to the status file.
         *
         * @param aLine Line without line break
         */
        void write_status( const std::string& aLine );
    };

    /**
     * Identifies the kind and optimization iteration of an output file based on its name.
     *
     * @param aFileName File name
     * @param aDefaultIteration Iteration to use if the file name does not contain it
     * @param aOutput Output to set the kind and iteration of
     * @return If this is the name of an output file
     */
    bool identify_output( const std::string& aFileName, uint aDefaultIteration, Run_Output& aOutput );
}    // namespace moris::wrk
