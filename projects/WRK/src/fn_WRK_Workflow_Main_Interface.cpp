/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Workflow_Main_Interface.cpp
 *
 */

#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
#include <fn_print.hpp>

#include <cstdio>    // nicer than streams in some respects
// C system files
#include <unistd.h>
// C++ system files
#include <cstddef>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <Kokkos_Core.hpp>

#include "cl_Stopwatch.hpp"
#include "cl_Communication_Manager.hpp"    // COM/src
#include "cl_Communication_Tools.hpp"      // COM/src
#include "moris_typedefs.hpp"              // COR/src
// other header files
// #include <catch.hpp>
// #include "fn_equal_to.hpp" //ALG
#include "cl_Tracer.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "op_move.hpp"

#include "cl_Logger.hpp"                  // MRS/IOS/src
#include "cl_Performance_Reporter.hpp"    // MRS/IOS/src
#include "cl_Profiler.hpp"                // MRS/CHR/src

#include <memory>

#include "cl_WRK_Workflow_Factory.hpp"
#include "cl_WRK_Performer_Manager.hpp"
#include "cl_WRK_Workflow.hpp"
#include "cl_WRK_Command_Line.hpp"
#include "cl_WRK_Run_Reporter.hpp"
#include "fn_WRK_Geometry_Check.hpp"
#include "fn_WRK_Narrowest_Neck.hpp"
#include "fn_WRK_Parameter_Schema.hpp"
#include "fn_WRK_Wall_Thickness.hpp"
#include "cl_OPT_Manager.hpp"

#include "cl_Library_Factory.hpp"
#include "fn_Library_Interlink_Checks.hpp"

#include "fn_stringify_matrix.hpp"

using namespace moris;

//--------------------------------------------------------------------------------------------------------------

/**
 * Gets the absolute path of an input file. The library completes relative paths with the environment variable PWD,
 * which is not the working directory if MORIS has been started by another program.
 */
static std::string get_input_file_path( const std::string &aFileName )
{
    const std::string tPath = std::filesystem::absolute( aFileName ).lexically_normal().string();
    MORIS_ERROR( std::ifstream( tPath ).good(), "Input file cannot be read: %s", tPath.c_str() );
    return tPath;
}

//--------------------------------------------------------------------------------------------------------------

/**
 * Gets all directories that the input asks to write meshes to.
 */
static Vector< std::string > get_output_directories( const Library_IO &aLibrary )
{
    // working directory
    Vector< std::string > tDirectories = { "." };

    // gets the first parameter list of a module, if the module is used
    auto tGetParameters = [ &aLibrary ]( Module_Type aModule ) {
        Module_Parameter_Lists tModule = aLibrary.get_parameters_for_module( aModule );
        return tModule.size() > 0 && tModule( 0 ).size() > 0 ? tModule( 0 )( 0 ) : Parameter_List( "" );
    };

    Parameter_List tVIS = tGetParameters( Module_Type::VIS );
    if ( tVIS.exists( "File_Name" ) )
    {
        tDirectories.push_back( tVIS.get< std::pair< std::string, std::string > >( "File_Name" ).first );
    }

    Parameter_List tXTK = tGetParameters( Module_Type::XTK );
    if ( tXTK.exists( "output_path" ) )
    {
        tDirectories.push_back( tXTK.get< std::string >( "output_path" ) );
    }

    Parameter_List tGEN = tGetParameters( Module_Type::GEN );
    if ( tGEN.exists( "output_mesh_file" ) )
    {
        tDirectories.push_back( std::filesystem::path( tGEN.get< std::string >( "output_mesh_file" ) ).parent_path().string() );
    }

    return tDirectories;
}

//--------------------------------------------------------------------------------------------------------------

/**
 * Gets the highest order of all B-spline meshes.
 */
static uint get_highest_spline_order( const Library_IO &aLibrary )
{
    uint                   tHighestOrder = 1;
    Module_Parameter_Lists tHMR          = aLibrary.get_parameters_for_module( Module_Type::HMR );
    if ( tHMR.size() > 0 )
    {
        for ( const Parameter_List &iMesh : tHMR( HMR_Submodule::BSPLINE_MESHES ) )
        {
            for ( uint iOrder : iMesh.get< Vector< uint > >( "orders" ) )
            {
                tHighestOrder = std::max( tHighestOrder, iOrder );
            }
        }
    }
    return tHighestOrder;
}

//--------------------------------------------------------------------------------------------------------------

int fn_WRK_Workflow_Main_Interface( int argc, char *argv[] )
{
    // --------------------------------------------- //
    // check arguments provided. As main() does this before MPI and the logger are initialized, use neither for errors.

    const wrk::Command_Line tOptions = wrk::parse_command_line( argc, argv );

    if ( tOptions.mHelp )
    {
        std::cout << wrk::get_command_line_help();
        return static_cast< int >( wrk::Exit_Code::SUCCESS );
    }
    if ( !tOptions.mError.empty() )
    {
        std::cerr << "MORIS failed: " << tOptions.mError << " See --help for all options.\n";
        return static_cast< int >( wrk::Exit_Code::USAGE_ERROR );
    }

    for ( const std::string &iArgument : tOptions.mIgnoredArguments )
    {
        MORIS_LOG( "Argument is neither an input file nor an option and will be ignored: %s", iArgument.c_str() );
    }

    // write the parameter schema, nothing is run
    if ( !tOptions.mSchemaFile.empty() )
    {
        if ( par_rank() == 0 )
        {
            std::ofstream tSchemaStream( tOptions.mSchemaFile );
            wrk::write_parameter_schema( tSchemaStream );
            tSchemaStream.close();
            MORIS_ERROR( tSchemaStream.good(), "Schema file %s cannot be written.", tOptions.mSchemaFile.c_str() );
        }
        barrier();
        return static_cast< int >( wrk::Exit_Code::SUCCESS );
    }

    // --------------------------------------------- //
    // start reporting, where a check does not have a result like a run

    wrk::Run_Reporter tReporter( tOptions.mStatusFile, tOptions.mCheck ? "" : "run.json", par_rank() == 0 );

    Vector< std::string > tInputFiles;
    for ( const std::string &iFile : { tOptions.mSoFile, tOptions.mXmlFile } )
    {
        if ( !iFile.empty() )
        {
            tInputFiles.push_back( iFile );
        }
    }
    tReporter.start( tOptions.mCheck ? "check" : tOptions.mCheckGeometry ? "check-geometry" : tOptions.mMeshgen ? "meshgen" : "run", tInputFiles, par_size() );

    // --------------------------------------------- //
    // create library according to inputs

    // prepare library to be generated
    moris::Library_Factory        tLibraryFactory;
    std::shared_ptr< Library_IO > tLibrary = nullptr;

    {
        // log & trace this set of operations
        Tracer tTracer( "WRK", "Main Interface", "Load Parameters" );

        // create the library based on the kind of workflow requested
        if ( tOptions.mMeshgen )
        {
            MORIS_LOG( "Only mesh generation and output requested." );
            tLibrary = tLibraryFactory.create_Library( Library_Type::MESHGEN );
        }
        else    // no meshing workflow
        {
            tLibrary = tLibraryFactory.create_Library( Library_Type::STANDARD );
        }

        // load input parameters specified
        if ( !tOptions.mSoFile.empty() )
        {
            MORIS_LOG( "Reading dynamically linked input file: %s", tOptions.mSoFile.c_str() );
            tLibrary->load_parameter_list( get_input_file_path( tOptions.mSoFile ), File_Type::SO_FILE );
        }
        if ( !tOptions.mXmlFile.empty() )
        {
            MORIS_LOG( "Reading parameters from static input file: %s", tOptions.mXmlFile.c_str() );
            tLibrary->load_parameter_list( get_input_file_path( tOptions.mXmlFile ), File_Type::XML_FILE );
        }

        // finish initializing the library and lock it from modification
        tLibrary->finalize( tOptions.mCheck ? "" : "./Parameter_Receipt.xml" );
    }

    // report likely mistakes, where the library already logs its own findings
    for ( const std::string &iFinding : collect_deck_interlink_findings( tLibrary->get_parameter_lists() ) )
    {
        tReporter.warning( iFinding );
    }
    // an entry that is not read is most likely a mistake, which would give a result for other parameters than intended
    if ( !tOptions.mXmlFile.empty() && !tOptions.mMeshgen )
    {
        std::string tIgnoredEntries;
        for ( const std::string &iFinding : wrk::find_ignored_xml_entries( tOptions.mXmlFile, tLibrary->get_parameter_lists() ) )
        {
            tIgnoredEntries += "\n  " + iFinding;
        }
        MORIS_ERROR( tIgnoredEntries.empty(),
                "%s has entries that are not read:%s\nCorrect or remove them. The option --schema writes a file with all parameters.",
                tOptions.mXmlFile.c_str(),
                tIgnoredEntries.c_str() );
    }

    // load the OPT parameter list
    Module_Parameter_Lists tOPTParameterList = tLibrary->get_parameters_for_module( Module_Type::OPT );

    MORIS_ERROR( tOPTParameterList.size() > 0,
            "fn_WRK_Workflow_Main_Interface: the OPT parameter list is empty. The input deck "
            "must export an OPTParameterList symbol: a deck that omits (or misspells) the "
            "symbol DISABLES the module, while a present-but-empty OPTParameterList function "
            "keeps the module's defaults. Check the loader log for 'module is disabled' lines." );

    // the input is valid, which is all that has been asked for
    if ( tOptions.mCheck )
    {
        MORIS_LOG( "Input check completed without errors." );
        tReporter.finish( wrk::Exit_Code::SUCCESS );
        return static_cast< int >( wrk::Exit_Code::SUCCESS );
    }

    // only one workflow can stop before it solves
    const std::string tWorkflowName = tOPTParameterList( 0 )( 0 ).get< std::string >( "workflow" );
    MORIS_ERROR( !tOptions.mCheckGeometry || tWorkflowName == "HMR_XTK",
            "Option --check-geometry cannot be used with the workflow %s, only with HMR_XTK.",
            tWorkflowName.c_str() );

    // --------------------------------------------- //
    // start workflow

    tReporter.set_failure_code( wrk::Exit_Code::RUN_ERROR );
    tReporter.add_output_directories( get_output_directories( *tLibrary ) );
    tReporter.observe_logger( gLogger );

    {

#ifdef MORIS_HAVE_ARBORX
        // initialize Kokkos for the use in the spatial tree library ArborX
        std::unique_ptr< Kokkos::ScopeGuard > guard = !Kokkos::is_initialized() && !Kokkos::is_finalized() ? std::make_unique< Kokkos::ScopeGuard >() : nullptr;
#endif

        // resolve the performance-report configuration: OPT parameter list, overridden
        // by the MORIS_PERF_LEVEL environment variable, overridden by the --perf-level CLI flag.
        // Guard with exists() so decks predating these parameters still run (get() would error).
        sint        tPerfLevel = 1;
        std::string tPerfFile  = "perf_report.json";

        if ( tOPTParameterList( 0 )( 0 ).exists( "performance_report_level" ) )
        {
            tPerfLevel = tOPTParameterList( 0 )( 0 ).get< sint >( "performance_report_level" );
        }
        if ( tOPTParameterList( 0 )( 0 ).exists( "performance_report_file" ) )
        {
            tPerfFile = tOPTParameterList( 0 )( 0 ).get< std::string >( "performance_report_file" );
        }

        if ( const char* tEnvLevel = std::getenv( "MORIS_PERF_LEVEL" ) )
        {
            tPerfLevel = std::atoi( tEnvLevel );
        }
        if ( tOptions.mPerfLevelSet )
        {
            tPerfLevel = tOptions.mPerfLevel;
        }
        if ( !tOptions.mPerfFile.empty() )
        {
            tPerfFile = tOptions.mPerfFile;
        }

        // a negative level disables the report entirely
        if ( tPerfLevel >= 0 )
        {
            gPerfReporter.initialize( tPerfLevel, tPerfFile );
        }

        // at the deepest granularity, also capture a gperftools CPU profile (callgrind)
        // of the whole run; a no-op unless MORIS is built with gperftools
#ifdef WITHGPERFTOOLS
        std::unique_ptr< moris::Profiler > tProfiler =
                tPerfLevel >= 3 ? std::make_unique< moris::Profiler >( "/tmp/gprofmoris.log" ) : nullptr;
#endif

        // Create performer manager
        wrk::Performer_Manager tPerformerManager( tLibrary );

        // FIXME: get this from parameter list "workflow"
        // get which workflow is to be used
        std::string tWRKFlowStr = tOPTParameterList( 0 )( 0 ).get< std::string >( "workflow" );

        // number of cells that a wall and a neck need, 0 if it is not set
        Module_Parameter_Lists tWallGENParameterList = tLibrary->get_parameters_for_module( Module_Type::GEN );
        real                   tMinimumWallCells     = 0.0;
        real                   tThinWallShare        = 0.0;
        real                   tMinimumNeckCells     = 0.0;
        if ( tWallGENParameterList.size() > 0 && tWallGENParameterList( 0 ).size() > 0 )
        {
            tMinimumWallCells = tWallGENParameterList( 0 )( 0 ).get< real >( "minimum_wall_cells" );
            tThinWallShare    = tWallGENParameterList( 0 )( 0 ).get< real >( "thin_wall_share" );
            tMinimumNeckCells = tWallGENParameterList( 0 )( 0 ).get< real >( "minimum_neck_cells" );
        }

        // measure the thin walls and the narrowest necks of a design, as far as a number of cells is given, and describe those that are too thin
        auto tFindThinPlaces = [ &tReporter, &tLibrary, tThinWallShare, tMinimumNeckCells ]( const mtk::Integration_Mesh& aMesh, const wrk::Geometry_Summary& aSummary, real aMinimumCells ) {
            Module_Parameter_Lists tFEMParameterList = tLibrary->get_parameters_for_module( Module_Type::FEM );
            const Vector< uint >   tPhases           = wrk::get_material_phases( aSummary, tFEMParameterList );
            const uint             tDimensions       = aSummary.mNumberOfDimensions;

            const Vector< wrk::Wall_Facet > tFacets = wrk::get_wall_facets( aMesh, tPhases );
            Vector< std::string >           tDescriptions;
            if ( aMinimumCells > 0.0 )
            {
                const Vector< wrk::Thin_Walls > tWalls = wrk::find_thin_walls( tFacets, tPhases, tDimensions, aMinimumCells );
                tReporter.set_walls( tWalls, tDimensions, aMinimumCells, tThinWallShare );
                for ( const wrk::Thin_Walls& iWalls : tWalls )
                {
                    tDescriptions.push_back( wrk::describe_thin_walls( iWalls, tDimensions, aMinimumCells, tThinWallShare ) );
                }
            }
            if ( tMinimumNeckCells > 0.0 )
            {
                const Vector< wrk::Narrowest_Neck > tNecks = wrk::find_narrowest_necks( tFacets, wrk::get_material_cells( aMesh, tPhases ), tPhases, tDimensions, tMinimumNeckCells );
                tReporter.set_necks( tNecks, tDimensions, tMinimumNeckCells );
                for ( const wrk::Narrowest_Neck& iNeck : tNecks )
                {
                    tDescriptions.push_back( wrk::describe_neck( iNeck, tDimensions, tMinimumNeckCells ) );
                }
            }
            tDescriptions.remove( "" );
            return tDescriptions;
        };

        // measure the cut mesh and stop
        bool tIsGeometryChecked = false;
        if ( tOptions.mCheckGeometry )
        {
            tPerformerManager.set_geometry_check( [ &tReporter, &tLibrary, &tIsGeometryChecked, &tFindThinPlaces, &tPerformerManager, tMinimumWallCells ]( const mtk::Integration_Mesh& aMesh ) {
                Module_Parameter_Lists tFEMParameterList = tLibrary->get_parameters_for_module( Module_Type::FEM );

                wrk::Geometry_Summary tSummary = wrk::summarize_geometry( aMesh );
                tSummary.mFindings             = wrk::find_empty_regions( tSummary, tFEMParameterList );
                tSummary.mFindings.append( tFindThinPlaces(
                        aMesh,
                        tSummary,
                        tMinimumWallCells > 0.0 ? tMinimumWallCells : wrk::get_default_minimum_wall_cells( get_highest_spline_order( *tLibrary ) ) ) );
                tSummary.mFindings.append( wrk::describe_lost_features( tPerformerManager.get_lost_features() ) );
                tSummary.mNote = wrk::describe_blind_spots( tPerformerManager.get_lost_features() );
                for ( const std::string& iFinding : tSummary.mFindings )
                {
                    tReporter.warning( iFinding );
                }
                tReporter.set_geometry( tSummary );
                if ( par_rank() == 0 )
                {
                    std::cout << wrk::print_geometry_summary( tSummary ) << std::flush;
                }
                tIsGeometryChecked = true;
            } );
        }
        else if ( tMinimumWallCells > 0.0 or tMinimumNeckCells > 0.0 )
        {
            tPerformerManager.set_cut_mesh_observer( [ &tFindThinPlaces, tMinimumWallCells ]( const mtk::Integration_Mesh& aMesh ) {
                for ( const std::string& iDescription : tFindThinPlaces( aMesh, wrk::summarize_geometry( aMesh ), tMinimumWallCells ) )
                {
                    MORIS_LOG_INFO( "%s", iDescription.c_str() );
                }
            } );
        }

        // create and initialize (this includes running HMR) an instance of this workflow
        Vector< std::shared_ptr< moris::opt::Criteria_Interface > > tWorkflows = { wrk::create_workflow( tWRKFlowStr, &tPerformerManager ) };

        // report criteria after every evaluation, where mesh generation has none
        const bool tIsOptimization = tOPTParameterList( 0 )( 0 ).get< bool >( "is_optimization_problem" );
        if ( !tOptions.mMeshgen && !tOptions.mCheckGeometry )
        {
            Module_Parameter_Lists tGENParameterList = tLibrary->get_parameters_for_module( Module_Type::GEN );
            if ( tGENParameterList.size() > 0 && tGENParameterList( 0 ).size() > 0 )
            {
                tReporter.set_criteria_names( tGENParameterList( 0 )( 0 ).get< Vector< std::string > >( "IQI_types" ) );
            }
            opt::Criteria_Interface* tWorkflow = tWorkflows( 0 ).get();
            tWorkflow->set_criteria_observer( [ &tReporter, tIsOptimization, tWorkflow ]( const Vector< real >& aCriteria, const Vector< real >& aADVs ) {
                tReporter.set_design_variables( tWorkflow->get_adv_names(), aADVs );
                tReporter.criteria( tIsOptimization ? gLogger.get_opt_iteration() : 0, aCriteria );
            } );
        }

        if ( tIsOptimization && !tOptions.mCheckGeometry )
        {
            // hand the already-loaded library to OPT so user-defined problems resolve
            // their callbacks from it instead of re-opening the deck .so
            moris::opt::Manager tManager( tOPTParameterList, tWorkflows, tLibrary );
            tManager.perform();
        }
        else
        {
            Vector< real >  tADVs( 0, 0 );
            Vector< real >  tDummyBounds;
            Matrix< IdMat > tDummy1( 1, 1, 0.0 );
            tWorkflows( 0 )->initialize( tADVs, tDummyBounds, tDummyBounds, tDummy1 );
            Vector< real > tIQIVal = tWorkflows( 0 )->get_criteria( tADVs );

            MORIS_ERROR( tIsGeometryChecked == tOptions.mCheckGeometry,
                    "Option --check-geometry has not measured anything, because this input stops before the mesh is complete." );

            // print out matrix of IQI values
            MORIS_LOG_SPEC( "IQI values", ios::stringify_log( tIQIVal ) );
        }

        // finalize the gperftools CPU profile (writes the callgrind file)
#ifdef WITHGPERFTOOLS
        if ( tProfiler )
        {
            tProfiler->stop();
        }
#endif
    }

    // report success
    tReporter.finish( wrk::Exit_Code::SUCCESS );
    return static_cast< int >( wrk::Exit_Code::SUCCESS );
}
