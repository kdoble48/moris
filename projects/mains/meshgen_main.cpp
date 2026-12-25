/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * meshgen_main.cpp
 *
 */

// Geometry-only entry point: background mesh (HMR), geometry (GEN), cut and
// enrichment (XTK), mesh output. It does what `moris --meshgen file.xml` does,
// but drives the three modules directly instead of going through the workflow,
// the performer manager, the FEM model and the optimizer.
//
// RULE: this file may only include headers from the layers up to "cut" in
// tools/arch/layers.json, plus the three WRK helpers named below.
// `python3 tools/arch/moris_deps.py check` enforces that the set of includes
// which still lead from here into the solver and FEM layers does not grow.

#include <iostream>
#include <memory>
#include <string>
#include <unistd.h>

#include "cl_Communication_Manager.hpp"     // COM/src
#include "cl_Communication_Tools.hpp"       // COM/src
#include "cl_Logger.hpp"                    // MRS/IOS/src
#include "cl_Tracer.hpp"                    // MRS/IOS/src
#include "cl_Performance_Reporter.hpp"      // MRS/IOS/src
#include "cl_Git_info.hpp"                  // MRS/IOS/src
#include "cl_Library_Factory.hpp"           // MRS/IOS/src
#include "cl_Library_IO.hpp"                // MRS/IOS/src
#include "cl_Module_Parameter_Lists.hpp"    // MRS/IOS/src
#include "banner.hpp"                       // MRS/COR/src

#include "cl_MTK_Mesh_Manager.hpp"          // MTK/src
#include "cl_MTK_Mesh_Pair.hpp"             // MTK/src
#include "cl_MTK_Integration_Mesh.hpp"      // MTK/src
#include "cl_MTK_Interpolation_Mesh.hpp"    // MTK/src
#include "cl_HMR.hpp"                       // HMR/src
#include "cl_GEN_Geometry_Engine.hpp"       // GEN/src
#include "cl_XTK_Model.hpp"                 // XTK/src

// WRK helpers that only depend on HMR, GEN, MTK and MIG. They are the
// candidates to move below WRK (see share/doc/architecture).
#include "cl_WRK_perform_refinement.hpp"    // WRK/src
#include "cl_WRK_GEN_Performer.hpp"         // WRK/src
#include "cl_WRK_DataBase_Performer.hpp"    // WRK/src

#ifdef MORIS_HAVE_ARBORX
#include <Kokkos_Core.hpp>
#endif

moris::Comm_Manager gMorisComm;
moris::Logger       gLogger;

using namespace moris;

//------------------------------------------------------------------------------

namespace
{
    // exit codes
    const int gExitOk        = 0;
    const int gExitUsage     = 2;
    const int gExitCutFailed = 3;

    void print_usage()
    {
        std::cout << "Usage: moris_meshgen [--help] [--version] <input>.xml\n"
                  << "\n"
                  << "Generates the background and the cut (foreground) mesh described by a\n"
                  << "mesh generation XML file, as `moris --meshgen <input>.xml` does, without\n"
                  << "the finite element, solver and optimization modules.\n"
                  << "\n"
                  << "Exit codes: 0 success, 2 wrong arguments, 3 decomposition failed.\n";
    }

    bool ends_with( const std::string& aString, const std::string& aEnd )
    {
        return aString.size() >= aEnd.size()
           and aString.compare( aString.size() - aEnd.size(), aEnd.size(), aEnd ) == 0;
    }

    //--------------------------------------------------------------------------

    int generate_mesh( const std::string& aXmlFileName )
    {
        // ---------------------------------------------------------------------
        // parameters
        std::shared_ptr< Library_IO > tLibrary;
        {
            Tracer tTracer( "MESHGEN", "Main", "Load Parameters" );

            Library_Factory tLibraryFactory;
            tLibrary = tLibraryFactory.create_Library( Library_Type::MESHGEN );
            tLibrary->load_parameter_list( aXmlFileName, File_Type::XML_FILE );
            tLibrary->finalize( "./Parameter_Receipt.xml" );
        }

#ifdef MORIS_HAVE_ARBORX
        // Kokkos is used by the spatial tree library ArborX
        std::unique_ptr< Kokkos::ScopeGuard > tGuard =
                !Kokkos::is_initialized() && !Kokkos::is_finalized() ? std::make_unique< Kokkos::ScopeGuard >() : nullptr;
#endif

        Module_Parameter_Lists tHMRParameterList = tLibrary->get_parameters_for_module( Module_Type::HMR );
        Module_Parameter_Lists tGENParameterList = tLibrary->get_parameters_for_module( Module_Type::GEN );
        Module_Parameter_Lists tXTKParameterList = tLibrary->get_parameters_for_module( Module_Type::XTK );

        // ---------------------------------------------------------------------
        // performers
        std::shared_ptr< hmr::HMR >             tHMR           = std::make_shared< hmr::HMR >( tHMRParameterList, tLibrary );
        std::shared_ptr< mtk::Mesh_Manager >    tBackgroundMTK = std::make_shared< mtk::Mesh_Manager >();
        std::shared_ptr< gen::Geometry_Engine > tGeometryEngine =
                std::make_shared< gen::Geometry_Engine >( tGENParameterList, tLibrary );

        tHMR->set_performer( tBackgroundMTK );

        // ---------------------------------------------------------------------
        // step 1: background mesh, refined towards the geometry
        {
            Tracer tTracer( "MESHGEN", "Main", "Background Mesh" );

            if ( not tHMR->get_restarted_from_file() )
            {
                // uniform initial refinement
                tHMR->perform_initial_refinement();

                // refinement requested by the geometries
                wrk::Refinement_Mini_Performer    tRefinementPerformer;
                std::shared_ptr< wrk::Performer > tGenInterfacePerformer =
                        std::make_shared< wrk::Gen_Performer >( tGeometryEngine );

                tRefinementPerformer.perform_refinement_old( tHMR, { tGenInterfacePerformer } );
            }

            // finalize the background mesh
            tHMR->perform();
        }

        // ---------------------------------------------------------------------
        // step 2: evaluate the geometry on the background mesh
        {
            Tracer tTracer( "MESHGEN", "Main", "Geometry" );

            tGeometryEngine->distribute_advs( tBackgroundMTK->get_mesh_pair( 0 ) );

            tGeometryEngine->reset_mesh_information( tBackgroundMTK->get_interpolation_mesh( 0 ) );

            // output geometry fields, if requested
            tGeometryEngine->output_fields( tBackgroundMTK->get_interpolation_mesh( 0 ) );
        }

        // ---------------------------------------------------------------------
        // step 3: cut and enrich
        Tracer tTracer( "MESHGEN", "Main", "Foreground Mesh" );

        std::unique_ptr< moris::xtk::Model > tXTK           = std::make_unique< moris::xtk::Model >( tXTKParameterList( 0 )( 0 ) );
        std::shared_ptr< mtk::Mesh_Manager > tForegroundMTK = std::make_shared< mtk::Mesh_Manager >();

        tXTK->set_geometry_engine( tGeometryEngine.get() );
        tXTK->set_input_performer( tBackgroundMTK );
        tXTK->set_output_performer( tForegroundMTK );

        if ( not tXTK->perform_decomposition() )
        {
            MORIS_LOG_ERROR( "moris_meshgen: the decomposition failed; the interface probably crosses refinement levels." );
            return gExitCutFailed;
        }

        tXTK->perform_enrichment();

        // ---------------------------------------------------------------------
        // step 4: mesh data base, as the HMR-XTK workflow builds it
        std::unique_ptr< wrk::DataBase_Performer > tDataBasePerformer;
        std::shared_ptr< mtk::Mesh_Manager >       tDataBaseMTK = std::make_shared< mtk::Mesh_Manager >();

        if ( tXTK->delete_xtk_after_generation() )
        {
            tDataBasePerformer = std::make_unique< wrk::DataBase_Performer >( tForegroundMTK );
            tDataBasePerformer->set_output_performer( tDataBaseMTK );

            // the mesh check is only needed if a FEM model were built on the mesh
            tDataBasePerformer->set_mesh_check( !tXTK->kill_workflow_flag() );
            tDataBasePerformer->perform();
        }

        // ---------------------------------------------------------------------
        // step 5: T-matrices and multi-point constraints, if requested
        if ( not tXTK->only_generate_xtk_temp() and tDataBasePerformer )
        {
            const mtk::Mesh_Pair& tMeshPair = tDataBaseMTK->get_mesh_pair( 0 );

            std::string tTmatrixFileName          = tXTK->get_global_T_matrix_output_file_name();
            std::string tElementalTmatrixFileName = tXTK->get_elemental_T_matrix_output_file_name();
            std::string tMpcFileName              = tXTK->get_MPC_output_file_name();

            if ( tTmatrixFileName != "" )
            {
                tMeshPair.get_integration_mesh()->save_IG_global_T_matrix_to_file( tTmatrixFileName );
            }
            else if ( tElementalTmatrixFileName != "" )
            {
                uint tNumBsplineMeshes = tMeshPair.get_interpolation_mesh()->get_num_interpolations();
                tMeshPair.get_integration_mesh()->save_elemental_T_matrices_to_file( tElementalTmatrixFileName, tNumBsplineMeshes );
            }
            else if ( tMpcFileName != "" )
            {
                tMeshPair.get_integration_mesh()->save_MPC_to_hdf5( tMpcFileName );
            }
        }

        // release the XTK model before the data base, as the workflow does
        tXTK.reset();
        if ( tDataBasePerformer )
        {
            tDataBasePerformer->free_memory();
        }

        return gExitOk;
    }
}    // namespace

//------------------------------------------------------------------------------

int main( int argc, char* argv[] )
{
    // arguments that need no initialization
    std::string tXmlFileName;
    for ( int k = 1; k < argc; ++k )
    {
        std::string tArg( argv[ k ] );

        if ( tArg == "--help" or tArg == "-h" )
        {
            print_usage();
            return gExitOk;
        }
        if ( tArg == "--version" or tArg == "-v" )
        {
            moris::git_info tGitInfo;
            std::cout << "MORIS meshgen " << tGitInfo.get_git_hash() << std::endl;
            std::cout << "Branch: " << tGitInfo.get_git_branch() << std::endl;
            return gExitOk;
        }
        if ( ends_with( tArg, ".xml" ) or ends_with( tArg, ".XML" ) )
        {
            if ( not tXmlFileName.empty() )
            {
                std::cerr << "Error: more than one .xml file given.\n";
                return gExitUsage;
            }
            tXmlFileName = tArg;
        }
        else if ( ends_with( tArg, ".so" ) )
        {
            std::cerr << "Error: moris_meshgen reads .xml input only; use moris for .so input files.\n";
            return gExitUsage;
        }
        // any other flag is left for the logger (severity, output format)
    }

    if ( tXmlFileName.empty() )
    {
        std::cerr << "Error: an .xml input file is required.\n\n";
        print_usage();
        return gExitUsage;
    }

    // initialize MORIS global communication manager
    gMorisComm = moris::Comm_Manager( &argc, &argv );

    // set severity level and output
    gLogger.initialize( argc, argv );

    // print banner
    moris::print_banner( argc, argv );

    int tRet = generate_mesh( tXmlFileName );

    // emit the consolidated performance report while MPI is still live
    gPerfReporter.finalize();

    // finalize MORIS global communication manager
    gMorisComm.finalize();

    return tRet;
}
