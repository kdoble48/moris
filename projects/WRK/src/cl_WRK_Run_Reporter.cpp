/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Run_Reporter.cpp
 *
 */

#include "cl_WRK_Run_Reporter.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <filesystem>
#include <iostream>
#include <regex>
#include <set>
#include <sstream>
#include <unistd.h>

#include <mpi.h>

#include "assert.hpp"
#include "cl_WRK_Json_Writer.hpp"

namespace moris::wrk
{
    Run_Reporter* Run_Reporter::mActiveReporter = nullptr;

    //--------------------------------------------------------------------------------------------------------------

    static void write_outputs( Json_Writer& aWriter, const Vector< Run_Output >& aOutputs )
    {
        aWriter.key( "outputs" ).begin_list();
        for ( const Run_Output& iOutput : aOutputs )
        {
            aWriter.begin_object();
            aWriter.entry( "kind", iOutput.mKind );
            aWriter.entry( "path", iOutput.mPath );
            aWriter.entry( "iteration", iOutput.mIteration );
            aWriter.end_object();
        }
        aWriter.end_list();
    }

    //--------------------------------------------------------------------------------------------------------------

    Run_Reporter::Run_Reporter(
            const std::string& aStatusFile,
            const std::string& aRunFile,
            bool               aIsWriter )
            : mIsWriter( aIsWriter )
            , mStartTime( std::chrono::steady_clock::now() )
    {
        if ( mIsWriter )
        {
            if ( !aStatusFile.empty() )
            {
                mStatusStream.open( aStatusFile, std::ios::app );
                MORIS_ERROR( mStatusStream.good(), "Status file %s cannot be written.", aStatusFile.c_str() );
            }

            if ( !aRunFile.empty() )
            {
                // absolute, as the working directory may be changed during the run
                mRunFile = std::filesystem::absolute( aRunFile ).lexically_normal().string();
                std::error_code tIgnoredError;
                std::filesystem::remove( mRunFile, tIgnoredError );
            }
        }

        mActiveReporter = this;
    }

    //--------------------------------------------------------------------------------------------------------------

    Run_Reporter::~Run_Reporter()
    {
        if ( mObservedLogger )
        {
            mObservedLogger->set_sign_in_observer( nullptr );
        }

        if ( !mFinished )
        {
            this->finish( mFailureCode, "The run has been stopped by an exception." );
        }

        if ( mActiveReporter == this )
        {
            mActiveReporter = nullptr;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::start(
            const std::string&           aMode,
            const Vector< std::string >& aInputFiles,
            uint                         aNumberOfProcessors )
    {
        // current time in UTC
        std::time_t tTime = std::time( nullptr );
        char        tTimeString[ 32 ];
        std::strftime( tTimeString, sizeof( tTimeString ), "%Y-%m-%dT%H:%M:%SZ", std::gmtime( &tTime ) );

        std::ostringstream tLine;
        Json_Writer( tLine )
                .begin_object()
                .entry( "event", "start" )
                .entry( "elapsed", this->get_elapsed_time() )
                .entry( "schema", "moris-status/1" )
                .entry( "time", std::string( tTimeString ) )
                .entry( "mode", aMode )
                .entry( "inputs", aInputFiles )
                .entry( "processors", aNumberOfProcessors )
                .entry( "pid", static_cast< sint >( getpid() ) )
                .end_object();
        this->write_status( tLine.str() );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::stage(
            const std::string& aStage,
            const std::string& aType,
            const std::string& aAction )
    {
        if ( aStage == mLastStage )
        {
            return;
        }
        mLastStage = aStage;

        std::ostringstream tLine;
        Json_Writer( tLine )
                .begin_object()
                .entry( "event", "stage" )
                .entry( "elapsed", this->get_elapsed_time() )
                .entry( "stage", aStage )
                .entry( "type", aType )
                .entry( "action", aAction )
                .end_object();
        this->write_status( tLine.str() );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::observe_logger( Logger& aLogger )
    {
        if ( mIsWriter )
        {
            mObservedLogger = &aLogger;
            aLogger.set_sign_in_observer( [ this ]( uint, const std::string& aBase, const std::string& aType, const std::string& aAction ) {
                // Steps within the time solver repeat for every time step and Newton iteration, so leave them out
                static const std::set< std::string > tSolverSteps = {
                    "TimeSolverAlgorithm", "Time Solver Algorithm", "NonLinearSolver", "NonLinearAlgorithm", "NonLinearProblem", "LinearSolver", "LinearAlgorithm", "LinearProblem"
                };
                if ( tSolverSteps.count( aBase ) == 0 )
                {
                    this->stage( aBase, aType, aAction );
                }
            } );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::warning( const std::string& aMessage )
    {
        std::ostringstream tLine;
        Json_Writer( tLine )
                .begin_object()
                .entry( "event", "warning" )
                .entry( "elapsed", this->get_elapsed_time() )
                .entry( "message", aMessage )
                .end_object();
        this->write_status( tLine.str() );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::criteria( uint aIteration, const Vector< real >& aCriteria )
    {
        // Report new iteration
        if ( !mHasIteration or aIteration != mLastIteration )
        {
            mHasIteration  = true;
            mLastIteration = aIteration;

            std::ostringstream tLine;
            Json_Writer( tLine )
                    .begin_object()
                    .entry( "event", "iteration" )
                    .entry( "elapsed", this->get_elapsed_time() )
                    .entry( "iteration", aIteration )
                    .end_object();
            this->write_status( tLine.str() );
        }

        // Report criteria
        mCriteria = aCriteria;
        mNumEvaluations++;

        std::ostringstream tLine;
        Json_Writer        tWriter( tLine );
        tWriter.begin_object();
        tWriter.entry( "event", "criteria" );
        tWriter.entry( "elapsed", this->get_elapsed_time() );
        tWriter.entry( "iteration", aIteration );
        tWriter.entry( "evaluation", mNumEvaluations );
        if ( !mCriteriaNames.empty() and mCriteriaNames.size() == mCriteria.size() )
        {
            tWriter.entry( "names", mCriteriaNames );
        }
        tWriter.entry( "values", mCriteria );
        if ( !mDesignVariables.empty() )
        {
            tWriter.entry( "design_variable_names", mDesignVariableNames );
            tWriter.entry( "design_variables", mDesignVariables );
        }
        tWriter.end_object();
        this->write_status( tLine.str() );

        // The next stage is reported again, even if it is the one that produced the criteria
        mLastStage.clear();
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::set_criteria_names( const Vector< std::string >& aNames )
    {
        mCriteriaNames = aNames;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::set_design_variables(
            const Vector< std::string >& aNames,
            const Vector< real >&        aValues )
    {
        mDesignVariableNames.clear();
        mDesignVariables.clear();
        for ( uint iVariable = 0; iVariable < std::min( aNames.size(), aValues.size() ); iVariable++ )
        {
            if ( !aNames( iVariable ).empty() )
            {
                mDesignVariableNames.push_back( aNames( iVariable ) );
                mDesignVariables.push_back( aValues( iVariable ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::set_geometry( const Geometry_Summary& aGeometry )
    {
        mHasGeometry = true;
        mGeometry    = aGeometry;
    }

    //--------------------------------------------------------------------------------------------------------------

    static void write_geometry( Json_Writer& aWriter, const Geometry_Summary& aGeometry )
    {
        aWriter.key( "geometry" ).begin_object();
        aWriter.entry( "dimensions", aGeometry.mNumberOfDimensions );
        aWriter.key( "phases" ).begin_list();
        for ( const auto& [ iPhase, iMeasure ] : aGeometry.mPhases )
        {
            aWriter.begin_object().entry( "phase", iPhase ).entry( "measure", iMeasure ).end_object();
        }
        aWriter.end_list();
        aWriter.key( "sets" ).begin_list();
        for ( const Geometry_Summary::Set& iSet : aGeometry.mSets )
        {
            aWriter.begin_object()
                    .entry( "name", iSet.mName )
                    .entry( "kind", iSet.mIsBulk ? "bulk" : "surface" )
                    .entry( "measure", iSet.mMeasure )
                    .end_object();
        }
        aWriter.end_list();
        aWriter.entry( "findings", aGeometry.mFindings );
        aWriter.entry( "note", aGeometry.mNote );
        aWriter.end_object();
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::set_walls( const Vector< Thin_Walls >& aWalls, uint aNumberOfDimensions, real aMinimumCells, real aThinWallShare )
    {
        mThinWallShare      = aThinWallShare;
        mWalls              = aWalls;
        mNumberOfDimensions = aNumberOfDimensions;
        mMinimumWallCells   = aMinimumCells;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::set_necks( const Vector< Narrowest_Neck >& aNecks, uint aNumberOfDimensions, real aMinimumCells )
    {
        mNecks              = aNecks;
        mNumberOfDimensions = aNumberOfDimensions;
        mMinimumNeckCells   = aMinimumCells;
    }

    //--------------------------------------------------------------------------------------------------------------

    static Vector< real > get_position( const std::array< real, 3 >& aPosition, uint aNumberOfDimensions )
    {
        Vector< real > tPosition( aNumberOfDimensions );
        std::copy_n( aPosition.begin(), aNumberOfDimensions, tPosition.begin() );
        return tPosition;
    }

    //--------------------------------------------------------------------------------------------------------------

    static void write_necks( Json_Writer& aWriter, const Vector< Narrowest_Neck >& aNecks, uint aNumberOfDimensions, real aMinimumCells )
    {
        aWriter.key( "necks" ).begin_object();
        aWriter.entry( "minimum_cells", aMinimumCells );
        aWriter.key( "phases" ).begin_list();
        for ( const Narrowest_Neck& iNeck : aNecks )
        {
            const std::string tFinding = describe_neck( iNeck, aNumberOfDimensions, aMinimumCells );
            aWriter.begin_object().entry( "phase", iNeck.mPhase );
            if ( iNeck.mSamples == 0.0 )
            {
                aWriter.entry( "pieces", iNeck.mPieces );
            }
            if ( iNeck.mCells < aMinimumCells )
            {
                aWriter.entry( "narrowest_cells", iNeck.mCells )
                        .entry( "narrowest", iNeck.mWidth )
                        .entry( "position", get_position( iNeck.mPosition, aNumberOfDimensions ) );
            }
            if ( !tFinding.empty() )
            {
                aWriter.entry( "finding", tFinding );
            }
            aWriter.end_object();
        }
        aWriter.end_list();
        aWriter.end_object();
    }

    //--------------------------------------------------------------------------------------------------------------

    static void write_walls( Json_Writer& aWriter, const Vector< Thin_Walls >& aWalls, uint aNumberOfDimensions, real aMinimumCells, real aThinWallShare )
    {
        aWriter.key( "walls" ).begin_object();
        aWriter.entry( "minimum_cells", aMinimumCells );
        aWriter.key( "phases" ).begin_list();
        for ( const Thin_Walls& iWalls : aWalls )
        {
            aWriter.begin_object()
                    .entry( "phase", iWalls.mPhase )
                    .entry( "surface", iWalls.mSurface )
                    .entry( "thin_surface", iWalls.mThinSurface );
            if ( iWalls.mThinSurface > 0.0 )
            {
                aWriter.entry( "thinnest_cells", iWalls.mCells )
                        .entry( "thinnest", iWalls.mThickness )
                        .entry( "position", get_position( iWalls.mPosition, aNumberOfDimensions ) );
            }
            const std::string tFinding = describe_thin_walls( iWalls, aNumberOfDimensions, aMinimumCells, aThinWallShare );
            if ( !tFinding.empty() )
            {
                aWriter.entry( "finding", tFinding );
            }
            aWriter.end_object();
        }
        aWriter.end_list();
        aWriter.end_object();
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the output files in a directory, together with their state.
     */
    static std::map< std::string, std::pair< long long, unsigned long long > >
    list_output_files( const std::string& aDirectory )
    {
        std::map< std::string, std::pair< long long, unsigned long long > > tFiles;

        std::error_code                     tError;
        std::filesystem::directory_iterator tIterator( aDirectory, tError );
        for ( ; !tError and tIterator != std::filesystem::directory_iterator(); tIterator.increment( tError ) )
        {
            Run_Output      tOutput;
            std::error_code tFileError;
            if ( tIterator->is_regular_file( tFileError ) and identify_output( tIterator->path().filename().string(), 0, tOutput ) )
            {
                auto               tTime = tIterator->last_write_time( tFileError ).time_since_epoch().count();
                unsigned long long tSize = tIterator->file_size( tFileError );
                if ( !tFileError )
                {
                    tFiles[ tIterator->path().string() ] = { static_cast< long long >( tTime ), tSize };
                }
            }
        }

        return tFiles;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::add_output_directories( const Vector< std::string >& aDirectories )
    {
        if ( !mIsWriter )
        {
            return;
        }

        for ( const std::string& iDirectory : aDirectories )
        {
            // unique name of this directory
            std::filesystem::path tPath = std::filesystem::absolute( iDirectory.empty() ? "." : iDirectory ).lexically_normal();
            if ( !tPath.has_filename() )
            {
                tPath = tPath.parent_path();
            }

            if ( std::find( mOutputDirectories.begin(), mOutputDirectories.end(), tPath.string() ) == mOutputDirectories.end() )
            {
                mOutputDirectories.push_back( tPath.string() );
                mInitialFiles.merge( list_output_files( tPath.string() ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Run_Output > Run_Reporter::get_outputs() const
    {
        Vector< Run_Output > tOutputs;

        const std::filesystem::path tRunDirectory =
                mRunFile.empty() ? std::filesystem::current_path() : std::filesystem::path( mRunFile ).parent_path();

        for ( const std::string& iDirectory : mOutputDirectories )
        {
            for ( const auto& [ iPath, iState ] : list_output_files( iDirectory ) )
            {
                // Skip files that this run has not touched
                auto tInitialFile = mInitialFiles.find( iPath );
                if ( tInitialFile != mInitialFiles.end() and tInitialFile->second == iState )
                {
                    continue;
                }

                Run_Output tOutput;
                identify_output( std::filesystem::path( iPath ).filename().string(), mLastIteration, tOutput );

                // Use relative path if possible, so that it stays valid if the directory is moved or mounted elsewhere
                std::filesystem::path tRelativePath = std::filesystem::path( iPath ).lexically_relative( tRunDirectory );
                bool                  tIsInside     = !tRelativePath.empty() and *tRelativePath.begin() != "..";
                tOutput.mPath                       = tIsInside ? tRelativePath.string() : iPath;
                tOutputs.push_back( tOutput );
            }
        }

        std::sort( tOutputs.begin(), tOutputs.end(), []( const Run_Output& aLeft, const Run_Output& aRight ) {
            return aLeft.mPath < aRight.mPath;
        } );

        return tOutputs;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::set_failure_code( Exit_Code aFailureCode )
    {
        mFailureCode = aFailureCode;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::finish( Exit_Code aExitCode, const std::string& aError )
    {
        if ( mFinished )
        {
            return;
        }
        mFinished = true;

        if ( !mIsWriter )
        {
            return;
        }

        const std::string          tStatus  = aExitCode == Exit_Code::SUCCESS ? "ok" : "failed";
        const Vector< Run_Output > tOutputs = this->get_outputs();

        // Write run file, by renaming a finished file such that readers never see a part of it
        if ( !mRunFile.empty() )
        {
            const std::string tTemporaryFile = mRunFile + ".tmp";
            {
                std::ofstream tStream( tTemporaryFile );
                Json_Writer   tWriter( tStream, true );
                tWriter.begin_object();
                tWriter.entry( "status", tStatus );
                tWriter.entry( "exit_code", static_cast< sint >( aExitCode ) );
                if ( !aError.empty() )
                {
                    tWriter.entry( "error", aError );
                }
                write_outputs( tWriter, tOutputs );
                tWriter.entry( "criteria", mCriteria );
                if ( !mCriteriaNames.empty() and mCriteriaNames.size() == mCriteria.size() )
                {
                    tWriter.entry( "criteria_names", mCriteriaNames );
                }
                if ( !mDesignVariables.empty() )
                {
                    tWriter.entry( "design_variables", mDesignVariables );
                    tWriter.entry( "design_variable_names", mDesignVariableNames );
                }
                if ( mHasGeometry )
                {
                    write_geometry( tWriter, mGeometry );
                }
                if ( !mWalls.empty() )
                {
                    write_walls( tWriter, mWalls, mNumberOfDimensions, mMinimumWallCells, mThinWallShare );
                }
                if ( !mNecks.empty() )
                {
                    write_necks( tWriter, mNecks, mNumberOfDimensions, mMinimumNeckCells );
                }
                tWriter.end_object();
                tStream << '\n';
            }

            std::error_code tRenameError;
            std::filesystem::rename( tTemporaryFile, mRunFile, tRenameError );
            if ( tRenameError )
            {
                std::cerr << "Could not write " << mRunFile << ": " << tRenameError.message() << '\n';
            }
        }

        // Write last status, after the run file such that the run file can be read as soon as this line appears
        std::ostringstream tLine;
        Json_Writer        tWriter( tLine );
        tWriter.begin_object();
        tWriter.entry( "event", "finish" );
        tWriter.entry( "elapsed", this->get_elapsed_time() );
        tWriter.entry( "status", tStatus );
        tWriter.entry( "exit_code", static_cast< sint >( aExitCode ) );
        if ( !aError.empty() )
        {
            tWriter.entry( "error", aError );
        }
        write_outputs( tWriter, tOutputs );
        tWriter.end_object();
        this->write_status( tLine.str() );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::handle_termination()
    {
        // Get description of the error
        std::string tError = "MORIS has been terminated without an exception, see the log.";
        if ( std::exception_ptr tException = std::current_exception() )
        {
            try
            {
                std::rethrow_exception( tException );
            } catch ( const std::exception& tStandardException )
            {
                tError = tStandardException.what();
            } catch ( ... )
            {
                tError = "Unknown exception.";
            }
        }

        // Report it
        Exit_Code tExitCode = Exit_Code::INTERNAL_ERROR;
        if ( mActiveReporter )
        {
            tExitCode = mActiveReporter->mFailureCode;
            mActiveReporter->finish( tExitCode, tError );
        }
        std::cout << std::flush;
        std::cerr << "MORIS failed: " << tError << std::endl;
        std::fflush( nullptr );

        // Stop all processors
        int tMpiIsInitialized = 0;
        int tMpiIsFinalized   = 0;
        MPI_Initialized( &tMpiIsInitialized );
        MPI_Finalized( &tMpiIsFinalized );
        if ( tMpiIsInitialized and !tMpiIsFinalized )
        {
            int tNumberOfProcessors = 1;
            int tRank               = 0;
            MPI_Comm_size( MPI_COMM_WORLD, &tNumberOfProcessors );
            MPI_Comm_rank( MPI_COMM_WORLD, &tRank );
            if ( tNumberOfProcessors > 1 )
            {
                // Usually all processors encounter the same error. Aborting kills all of them, so give the
                // first one the time to report the failure.
                if ( tRank > 0 )
                {
                    sleep( 2 );
                }
                MPI_Abort( MPI_COMM_WORLD, static_cast< int >( tExitCode ) );
            }
            else
            {
                MPI_Finalize();
            }
        }
        std::_Exit( static_cast< int >( tExitCode ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Run_Reporter::get_elapsed_time() const
    {
        // milliseconds are sufficient
        return std::chrono::duration_cast< std::chrono::milliseconds >( std::chrono::steady_clock::now() - mStartTime ).count() / 1000.0;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Run_Reporter::write_status( const std::string& aLine )
    {
        if ( mStatusStream.is_open() )
        {
            mStatusStream << aLine << std::endl;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool identify_output( const std::string& aFileName, uint aDefaultIteration, Run_Output& aOutput )
    {
        // Exodus files end with .exo, or with .e-s.<iteration> if written for each optimization iteration.
        // In parallel, they are followed by the number of processors and the processor rank.
        static const std::regex tExodusFormat( R"(.+\.(?:exo|e-s\.(\d{1,9}))(?:\.\d+\.\d+)?)" );
        static const std::regex tHdf5Format( R"(.+\.(?:hdf5|h5))" );
        static const std::regex tVtkFormat( R"(.+\.(?:vtk|vtu))" );

        aOutput.mIteration = aDefaultIteration;

        std::smatch tMatch;
        if ( std::regex_match( aFileName, tMatch, tExodusFormat ) )
        {
            aOutput.mKind = "exodus";
            if ( tMatch[ 1 ].matched )
            {
                aOutput.mIteration = std::stoul( tMatch[ 1 ] );
            }
            return true;
        }
        if ( std::regex_match( aFileName, tHdf5Format ) )
        {
            aOutput.mKind = "hdf5";
            return true;
        }
        if ( std::regex_match( aFileName, tVtkFormat ) )
        {
            aOutput.mKind = "vtk";
            return true;
        }
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
