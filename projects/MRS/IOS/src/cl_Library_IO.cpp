/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Library_IO.cpp
 *
 */

#include "cl_Library_IO.hpp"
#include "cl_Library_Enums.hpp"
#include "cl_Input_Deck.hpp"
#include "fn_Library_Interlink_Checks.hpp"
#include "fn_Parameter_List_From_Text.hpp"
#include "cl_XML_Parser.hpp"
#include <algorithm>
#include <cstdlib>
#include <cctype>
#include <cstddef>
#include <filesystem>
#include <iterator>

namespace moris
{
    //------------------------------------------------------------------------------------------------------------------

    // Declare helper function for reading a module's parameter lists
    Module_Parameter_Lists read_module( uint aRoot );

    //------------------------------------------------------------------------------------------------------------------

    Library_IO::Library_IO()
            : mSoFilePath( "" )
            , mLibraryHandle( nullptr )
            , mSoLibIsInitialized( false )
            , mXmlFilePath( "" )
            , mXmlReader( std::make_unique< XML_Parser >() )
            , mXmlParserIsInitialized( false )
            , mLibraryIsFinalized( false )
            , mXmlWriter( std::make_unique< XML_Parser >() )
    {
        for ( uint iTypeIndex = 0; iTypeIndex < static_cast< uint >( Module_Type::END_ENUM ); iTypeIndex++ )
        {
            mParameterLists.push_back( Module_Parameter_Lists( static_cast< Module_Type >( iTypeIndex ) ) );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    Library_IO::~Library_IO()
    {
        // drop registered callbacks BEFORE unmapping the deck .so: functionals may
        // capture objects whose deleters live in deck code (see Function_Registry::clear)
        mRegistry.clear();

        // close handle to shared object library if it has been opened
        if ( mSoLibIsInitialized )
        {
            dlclose( mLibraryHandle );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void*
    Library_IO::get_shared_object_library_handle()
    {
        MORIS_ASSERT( mSoLibIsInitialized,
                "Library_IO::get_shared_object_library_handle() - "
                "A shared object library has not been initialized." );
        return mLibraryHandle;
    }

    //------------------------------------------------------------------------------------------------------------------

    std::string
    Library_IO::convert_to_absolute_file_path( const std::string& aFilePath )
    {
        // check the first letter of file path
        if ( aFilePath.at( 0 ) == '/' )    // this is already an absolute path
        {
            // just return the same file path
            return aFilePath;
        }
        else    // this is a relative path
        {
            // get the current absolute working directory path
            // (not from the environment: PWD is not set when moris is started without a shell, e.g. by Docker)
            std::string tCurrentDir = std::filesystem::current_path().string();

            // add the directory to the file path
            return tCurrentDir + "/" + aFilePath;
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    bool
    Library_IO::check_if_parameter_list_function_name( const std::string& aFunctionName )
    {
        std::string tParamListEnding  = "ParameterList";
        size_t      tNumCharsInEnding = tParamListEnding.length();

        bool tIsParameterFunction = false;

        if ( aFunctionName.length() > tNumCharsInEnding )
        {
            size_t tPos          = aFunctionName.length() - tNumCharsInEnding;
            int    tCompare      = aFunctionName.compare( tPos, tNumCharsInEnding, tParamListEnding );
            tIsParameterFunction = ( tCompare == 0 );
        }

        return tIsParameterFunction;
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::overwrite_and_add_parameters(
            Module_Parameter_Lists& aParamListToModify,
            Module_Parameter_Lists& aParamListToAdd )
    {
        // get the sizes of the different parameter lists
        uint tOuterSizeToMod = aParamListToModify.size();
        uint tOuterSizeToAdd = aParamListToAdd.size();

        // resize the outer cell, if the parameter list to add is longer
        if ( tOuterSizeToAdd > tOuterSizeToMod )
        {
            // TODO if we want to handle this again, give to the module parameter list for copying
            MORIS_ERROR( false, "Parameter lists are not the same size" );
            //aParamListToModify.resize( tOuterSizeToAdd );
        }

        // resize the inner cells, if the parameter lists to add are longer than the original ones
        for ( uint iOuterCell = 0; iOuterCell < tOuterSizeToAdd; iOuterCell++ )
        {
            uint tInnerSizeToMod = aParamListToModify( iOuterCell ).size();
            uint tInnerSizeToAdd = aParamListToAdd( iOuterCell ).size();

            // Modify existing parameters
            for ( uint iInnerCell = 0; iInnerCell < tInnerSizeToMod; iInnerCell++ )
            {
                // get access to the current parameter lists
                Parameter_List& tParamsToMod = aParamListToModify( iOuterCell )( iInnerCell );
                Parameter_List& tParamsToAdd = aParamListToAdd( iOuterCell )( iInnerCell );

                tParamsToMod.copy_parameters( tParamsToAdd );
            }

            // Add parameters that don't exist yet
            for ( uint iInnerIndex = tInnerSizeToMod; iInnerIndex < tInnerSizeToAdd; iInnerIndex++ )
            {
                aParamListToModify( iOuterCell ).add_parameter_list( aParamListToAdd( iOuterCell )( iInnerIndex ) );
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    std::string
    Library_IO::get_path( File_Type aFileType ) const
    {
        // switch between the file types that could be requested
        switch ( aFileType )
        {
            // shared object library file
            case File_Type::SO_FILE:

                MORIS_ASSERT( mSoLibIsInitialized,
                        "Library_IO::get_path() - "
                        "Trying to get the path to the .so file used, but no shared object library has been initialized." );
                return mSoFilePath;

            // xml input file
            case File_Type::XML_FILE:

                MORIS_ASSERT( mXmlParserIsInitialized,
                        "Library_IO::get_path() - "
                        "Trying to get the path to the .xml file used, but no XML parser has been initialized." );
                return mXmlFilePath;

            // unknown file type to the base class
            default:
                MORIS_ERROR( false, "Library_IO_MeshGen::get_path() - File type unknown." );
                return "";
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    bool
    Library_IO::uses_shared_object_file( const std::string& aFilePath )
    {
        return mSoLibIsInitialized
            && !aFilePath.empty()
            && this->convert_to_absolute_file_path( aFilePath ) == mSoFilePath;
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::load_parameter_list(
            const std::string& aFileName,
            File_Type          aFileType )
    {
        // check that this library has not been fully initialized yet and isn't locked
        MORIS_ERROR( !mLibraryIsFinalized,
                "Library_IO::load_parameter_list() - "
                "This Library has already been finalized and cannot load any additional parameters." );

        // initialization procedure for various input file types
        switch ( aFileType )
        {
            /* -------------------------- */
            case File_Type::SO_FILE:

                // check that no shared object library has been initialized yet
                MORIS_ASSERT( !mSoLibIsInitialized,
                        "Library_IO::load_parameter_list() - "
                        "Trying to initialize a shared object library, but one has already been initialized." );

                // get and store the absolute file path to the .so input file
                mSoFilePath = this->convert_to_absolute_file_path( aFileName );

                // try to open library file
                mLibraryHandle = dlopen( mSoFilePath.c_str(), RTLD_NOW );

                // test if loading succeeded
                if ( !mLibraryHandle )
                {
                    // get error string
                    std::string tError = dlerror();

                    // throw error
                    MORIS_ERROR( mLibraryHandle, "%s", tError.c_str() );
                }

                // if loading succeeded set the shared object library to initialized
                mSoLibIsInitialized = true;

                // stop switch case here
                break;

            /* -------------------------- */
            case File_Type::XML_FILE:

                // check that no other xml file has been initialized yet
                MORIS_ASSERT( !mXmlParserIsInitialized,
                        "Library_IO::load_parameter_list() - "
                        "An XML file has already been initialized. Only one xml file accepted as an input argument." );

                // get and store the absolute file path to the .xml input file
                mXmlFilePath = this->convert_to_absolute_file_path( aFileName );

                // load the xml file in the parser
                mXmlReader->initialize_read( mXmlFilePath );

                // mark the xml-parser as initialized
                mXmlParserIsInitialized = true;

                // stop switch case here
                break;

            /* -------------------------- */
            default:
                MORIS_ERROR( false, "Library_IO::load_parameter_list() - File type unknown." );
                break;

        }    // end: switch( aFileType )
    }

    //------------------------------------------------------------------------------------------------------------------

    void Library_IO::finalize( const std::string& aFilePath )
    {
        // check that an .xml input file has been specified
        MORIS_ERROR( mSoLibIsInitialized || mXmlParserIsInitialized,
                "Library_IO_Standard::finalize() - Neither an .xml nor a .so input file has been specified. "
                "At least one input file is required." );

        // if an .so file has been parsed, first use its parameters (if any were defined in it) to overwrite or add to the standard parameters
        if ( mSoLibIsInitialized )
        {
            this->load_parameters_from_shared_object_library();
        }

        // load parameters from xml, overwrites parameters specified in either the standard parameters or an .so file if parsed
        if ( mXmlParserIsInitialized )
        {
            this->load_parameters_from_xml();
        }

        // the receipt has the parameters as they were given
        this->print_parameter_receipt( aFilePath );

        // turn formulas for the objective and constraints into functions
        this->load_expressions();

        // check the parameters for validity
        this->check_parameters();

        // cross-module deck-consistency findings: warnings by default, promoted to an
        // error when MORIS_STRICT_INPUT=1 is set in the environment
        Vector< std::string > tFindings = collect_deck_interlink_findings( mParameterLists );
        if ( tFindings.size() > 0 )
        {
            for ( const std::string& iFinding : tFindings )
            {
                MORIS_LOG( "Deck consistency: %s", iFinding.c_str() );
            }

            const char* tStrictInput = std::getenv( "MORIS_STRICT_INPUT" );
            MORIS_ERROR( tStrictInput == nullptr || std::string( tStrictInput ) != "1",
                    "Library_IO::finalize() - %u deck-consistency finding(s) (listed above); "
                    "MORIS_STRICT_INPUT=1 promotes them to this error.",
                    (unsigned int)tFindings.size() );
        }

        // a criterion that does not exist cannot be computed, so the run would crash
        std::string tUnknownCriteria;
        for ( const std::string& iFinding : find_unknown_criteria( mParameterLists ) )
        {
            tUnknownCriteria += "\n  " + iFinding;
        }
        MORIS_ERROR( tUnknownCriteria.empty(), "The objective and constraints need IQIs that do not exist:%s", tUnknownCriteria.c_str() );

        // mark this library as finalized and lock it from modification
        mLibraryIsFinalized = true;
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::load_parameters_from_shared_object_library()
    {
        // check that an .so file has been initialized
        MORIS_ERROR( mSoLibIsInitialized, "Library_IO::load_parameters_from_shared_object_library() - No .so file has been loaded." );

        // single-entry-point deck API (see doc/internal/DECK_API_RFC.md): if the deck
        // exports "MORISInputDeck", use it instead of the legacy per-module symbols
        Input_Deck_Function tInputDeckFunc = reinterpret_cast< Input_Deck_Function >( dlsym( mLibraryHandle, "MORISInputDeck" ) );

        if ( tInputDeckFunc != nullptr )
        {
            // mixing the two deck styles in one .so is a hard error: the legacy symbols
            // would silently be ignored, so fail loudly instead
            for ( uint iParamListType = 0; iParamListType < (uint)( Module_Type::END_ENUM ); iParamListType++ )
            {
                std::string tLegacyName = get_name_for_parameter_list_type( (Module_Type)iParamListType );

                MORIS_ERROR( dlsym( mLibraryHandle, tLegacyName.c_str() ) == nullptr,
                        "Library_IO - the input deck exports both 'MORISInputDeck' and the legacy "
                        "'%s' symbol. A deck must use exactly one input style.",
                        tLegacyName.c_str() );
            }

            MORIS_LOG( "Single-entry-point deck detected (MORISInputDeck)." );

            // build the deck object over this library's parameter lists and registry,
            // and let the deck configure itself
            Input_Deck tInputDeck( mParameterLists, mRegistry );
            tInputDeckFunc( tInputDeck );

            // materialize any declared objective/constraint expressions (writes GEN
            // IQI_types + OPT constraint_types and registers the evaluation callbacks)
            tInputDeck.finalize_expressions();

            // OPT is mandatory for workflow selection; activate it even if untouched
            tInputDeck.touch( Module_Type::OPT );

            // untouched modules are disabled — the explicit equivalent of a missing
            // legacy symbol (touch = enable with defaults, untouched = disabled)
            for ( uint iParamListType = 0; iParamListType < (uint)( Module_Type::END_ENUM ); iParamListType++ )
            {
                Module_Type tParamListType = (Module_Type)iParamListType;

                if ( !tInputDeck.is_touched( tParamListType ) )
                {
                    MORIS_LOG( "Module %s not configured by MORISInputDeck; the module is disabled.",
                            convert_parameter_list_enum_to_string( tParamListType ).c_str() );

                    mParameterLists( iParamListType ).clear();
                }
                else if ( !is_module_supported( tParamListType ) )
                {
                    MORIS_LOG( "Parameters for %s are irrelevant for the chosen workflow and will be ignored.",
                            convert_parameter_list_enum_to_string( tParamListType ).c_str() );
                }
            }

            return;
        }

        // legacy path: go through the various parameter list names and see if they exist in the provided .so file
        for ( uint iParamListType = 0; iParamListType < (uint)( Module_Type::END_ENUM ); iParamListType++ )
        {
            // get the current enum
            Module_Type tParamListType = (Module_Type)( iParamListType );

            // get the name of the parameter list function
            std::string tParamListFuncName = get_name_for_parameter_list_type( tParamListType );

            // see if a function for this parameter list function exists in the provide input file
            Parameter_Function tUserDefinedParamListFunc = reinterpret_cast< Parameter_Function >( dlsym( mLibraryHandle, tParamListFuncName.c_str() ) );
            bool               tParamListFuncExists     = ( tUserDefinedParamListFunc != nullptr );

            // if the parameter list function exists, use it to overwrite and add to the standard parameters
            if ( tParamListFuncExists )
            {
                // log that the parameter list has been recognized
                MORIS_LOG( "Parameters for %s provided in .so file.", convert_parameter_list_enum_to_string( tParamListType ).c_str() );

                // if parameter list is supported, overwrite and add parameters to standard parameters
                if ( is_module_supported( tParamListType ) )
                {
                    tUserDefinedParamListFunc( mParameterLists( iParamListType ) );
                }
                else    // otherwise, throw out a warning if unknown parameter list types are used
                {
                    MORIS_LOG( "These parameters are irrelevant for chosen workflow and will be ignored." );
                }
            }
            else
            {
                // NOTE: a missing <MODULE>ParameterList symbol DISABLES the module (its
                // parameter lists are cleared), while a present-but-empty function keeps
                // the module enabled with its defaults. Log this so a misspelled symbol
                // name does not silently disable a module.
                MORIS_LOG( "No %s symbol in .so file; the %s module is disabled.",
                        tParamListFuncName.c_str(),
                        convert_parameter_list_enum_to_string( tParamListType ).c_str() );

                mParameterLists( iParamListType ).clear();
            }
        }    // end for: parameter list types that could be specified
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::load_parameters_from_xml()
    {
        // check that an XML file has been initialized
        MORIS_ERROR( mXmlParserIsInitialized, "Library_IO::load_parameters_from_xml() - No XML file has been loaded." );

        // go through the modules and see if they exist in the provided xml file
        for ( uint iModule = 0; iModule < static_cast< uint >( Module_Type::END_ENUM ); iModule++ )
        {
            const Module_Type     tModule      = static_cast< Module_Type >( iModule );
            const std::string     tModuleName  = convert_parameter_list_enum_to_string( tModule );
            const std::string     tModulePath  = XML_PARAMETER_FILE_ROOT + "." + tModuleName;
            const size_t          tModuleCount = mXmlReader->count_keys_in_subtree( XML_PARAMETER_FILE_ROOT, tModuleName );
            Module_Parameter_Lists& tLists     = mParameterLists( iModule );

            MORIS_ERROR( tModuleCount < 2,
                    "Module %s is given %lu times in %s. Put all of its parameters into one element.",
                    tModuleName.c_str(),
                    static_cast< unsigned long >( tModuleCount ),
                    mXmlFilePath.c_str() );

            // a module that is not in the file stays as it is in the .so file. Without a .so file it is disabled, the same as if
            // its function was missing there. OPT is always needed, because it selects the workflow.
            if ( tModuleCount == 0 )
            {
                if ( !mSoLibIsInitialized and tModule != Module_Type::OPT )
                {
                    MORIS_LOG( "Module %s is not in the XML file; the module is disabled.", tModuleName.c_str() );
                    tLists.clear();
                }
                continue;
            }

            // a module that the .so file does not have starts with its default parameters
            const bool tIsNew = !mSoLibIsInitialized or tLists.size() == 0;
            if ( tIsNew )
            {
                tLists = Module_Parameter_Lists( tModule );
            }

            // read the submodules
            const Vector< std::string > tSubmoduleNames = get_submodule_names( tModule );
            for ( uint iSubmodule = 0; iSubmodule < tLists.size(); iSubmodule++ )
            {
                this->load_submodule_from_xml( tModule, iSubmodule, tModulePath, tSubmoduleNames( iSubmodule ) );
            }

            // without phases, FEM uses mesh set names, and it tells these apart by the number of submodules
            if ( tIsNew and tModule == Module_Type::FEM
                    and tLists( FEM_Submodule::PHASES ).size() == 0
                    and tLists( FEM_Submodule::MATERIAL_MODELS ).size() == 0 )
            {
                tLists.hack_for_legacy_fem();
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::load_submodule_from_xml(
            Module_Type        aModule,
            uint               aSubmodule,
            const std::string& aModulePath,
            const std::string& aSubmoduleName )
    {
        const size_t tSubmoduleCount = mXmlReader->count_keys_in_subtree( aModulePath, aSubmoduleName );
        if ( tSubmoduleCount == 0 )
        {
            return;
        }

        // the parameters are either directly in the submodule or in elements for each parameter list
        std::string       tPath        = aModulePath;
        std::string       tElementName = get_inner_sub_parameter_list_name( aModule, aSubmodule );
        size_t            tListCount   = tSubmoduleCount;
        if ( tElementName.empty() )
        {
            tElementName = aSubmoduleName;
        }
        else
        {
            MORIS_ERROR( tSubmoduleCount == 1,
                    "%s.%s is given %lu times in %s. Put all of its parameter lists into one element.",
                    aModulePath.c_str(),
                    aSubmoduleName.c_str(),
                    static_cast< unsigned long >( tSubmoduleCount ),
                    mXmlFilePath.c_str() );
            tPath += "." + aSubmoduleName;
            tListCount = mXmlReader->count_keys_in_subtree( tPath, tElementName );
        }

        // one list can be all there is, as for general parameters. Then the file changes the values that it has. Otherwise its
        // lists take the place of all lists there are.
        Submodule_Parameter_Lists& tLists       = mParameterLists( static_cast< uint >( aModule ) )( aSubmodule );
        const bool                 tHasOnlyOne  = Module_Parameter_Lists( aModule )( aSubmodule ).size() == 1 and tLists.size() == 1 and tListCount == 1;
        if ( !tHasOnlyOne )
        {
            while ( !tLists.empty() )
            {
                tLists.erase( tLists.size() - 1 );
            }
        }

        for ( uint iList = 0; iList < tListCount; iList++ )
        {
            Vector< std::string > tNames;
            Vector< std::string > tValues;
            mXmlReader->get_keys_from_subtree( tPath, tElementName, iList, tNames, tValues );

            const std::string tLocation = tPath + "." + tElementName + "[" + std::to_string( iList ) + "]";
            for ( uint iName = 0; iName < tNames.size(); iName++ )
            {
                MORIS_ERROR( std::count( tNames.begin(), tNames.end(), tNames( iName ) ) == 1,
                        "Parameter %s is given more than once in %s of %s.",
                        tNames( iName ).c_str(),
                        tLocation.c_str(),
                        mXmlFilePath.c_str() );
            }

            // tell where the parameters are, as the errors that can follow only have their names
            MORIS_LOG( "Reading %s", tLocation.c_str() );
            const Parameter_List tDefaults = create_default_parameter_list( aModule, aSubmodule, tNames, tValues );
            if ( !tHasOnlyOne )
            {
                tLists.add_parameter_list( tDefaults );
            }
            set_parameters_from_text( tLists( iList ), tDefaults, tNames, tValues );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::load_expressions()
    {
        // the objective and constraints can be formulas in the parameters of the optimization problem
        Module_Parameter_Lists& tOPTLists = mParameterLists( static_cast< uint >( Module_Type::OPT ) );
        if ( tOPTLists.size() == 0 or tOPTLists( OPT_Submodule::OPTIMIZATION_PROBLEMS ).size() == 0 )
        {
            return;
        }
        const Parameter_List& tProblem     = tOPTLists( OPT_Submodule::OPTIMIZATION_PROBLEMS )( 0 );
        const std::string     tObjective   = tProblem.get< std::string >( "objective" );
        const std::string     tConstraints = tProblem.get< std::string >( "constraints" );
        if ( tObjective.empty() and tConstraints.empty() )
        {
            return;
        }
        MORIS_ERROR( !tObjective.empty(), "The OPT parameter constraints also needs the parameter objective." );

        Input_Deck tInputDeck( mParameterLists, mRegistry );
        tInputDeck.objective( deck::read_expression( tObjective ) );
        for ( const deck::Constraint& iConstraint : deck::read_constraints( tConstraints ) )
        {
            tInputDeck.constraint( iConstraint );
        }
        tInputDeck.finalize_expressions();
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::create_new_module_parameterlist() {
        Vector< Module_Parameter_Lists > tParameterList;
        for ( uint iParamListType = 0; iParamListType < (uint)( Module_Type::END_ENUM ); iParamListType++ )
        {
            mParameterLists( iParamListType ) = read_module( iParamListType );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::print_parameter_receipt( const std::string& aOutputFileName )
    {
        if ( not aOutputFileName.empty() )
        {
            // initialize the xml writer by defining the root
            mXmlWriter->initialize_write( aOutputFileName );

            // a design variable that is used in several places needs a name, or it would be several variables in the file
            std::map< sint, uint > tUses;
            for ( Module_Parameter_Lists& iModuleLists : mParameterLists )
            {
                for ( Submodule_Parameter_Lists& iSubmoduleLists : iModuleLists )
                {
                    for ( const Parameter_List& iParameterList : iSubmoduleLists )
                    {
                        for ( const auto& iParameter : iParameterList )
                        {
                            if ( iParameter.get_parameter().index() == variant_index< Design_Variable >() )
                            {
                                tUses[ iParameter.get_parameter().get_value< Design_Variable >().get_id() ]++;
                            }
                        }
                    }
                }
            }
            mSharedDesignVariables.clear();
            for ( const auto& [ iID, iNumberOfUses ] : tUses )
            {
                if ( iNumberOfUses > 1 )
                {
                    mSharedDesignVariables[ iID ] = "shared_" + std::to_string( mSharedDesignVariables.size() + 1 );
                }
            }

            // go through the modules and print their parameters to file
            for ( uint iModule = 0; iModule < (uint)( Module_Type::END_ENUM ); iModule++ )
            {
                // get the enum and name of the current module
                Module_Type tModule = (Module_Type)( iModule );

                // write this module to the xml tree
                this->write_module_parameter_list_to_xml_tree( tModule );
            }

            // write the xml file
            mXmlWriter->save();
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    Library_IO::write_module_parameter_list_to_xml_tree( const Module_Type aModule )
    {
        // get the location of the current
        uint tModuleIndex = (uint)( aModule );

        // get this module's parameter list
        Module_Parameter_Lists& tModuleParamList    = mParameterLists( tModuleIndex );
        uint                 tOuterParamListSize = tModuleParamList.size();

        // go through the individual sub-parameter lists and write them to the file
        for ( uint iOuterSubParamList = 0; iOuterSubParamList < tOuterParamListSize; iOuterSubParamList++ )
        {
            // get the number of inner parameter sub lists
            uint tInnerParamListSize = tModuleParamList( iOuterSubParamList ).size();

            for ( uint iInnerSubParamList = 0; iInnerSubParamList < tInnerParamListSize; iInnerSubParamList++ )
            {
                // add an index if there are multiple
                if ( tInnerParamListSize > 1 )
                {
                    mXmlWriter->set_attribute_in_buffer( "ind", iInnerSubParamList );
                }

                // store the current parameter list in xml writer buffer
                this->write_parameter_list_to_xml_buffer( tModuleParamList( iOuterSubParamList )( iInnerSubParamList ) );

                // get the path where the buffered parameter list should be stored
                std::string tParamListLocation = this->get_sub_parameter_list_location_in_xml_tree( aModule, iOuterSubParamList, true );

                // store the parameter list to the xml tree
                mXmlWriter->flush_buffer_to_tree( tParamListLocation );
            }
        }
    }

    // -----------------------------------------------------------------------------

    void
    Library_IO::write_parameter_list_to_xml_buffer( Parameter_List& aParameterList )
    {
        // go over the entries of the parameter list ...
        for ( const auto& iParamToAdd : aParameterList )
        {
            // ... and add or modify them
            const Parameter& tParameter = iParamToAdd.get_parameter();
            std::string      tText      = tParameter.get_string();
            if ( tParameter.index() == variant_index< Design_Variable >() )
            {
                const Design_Variable& tVariable = tParameter.get_value< Design_Variable >();
                auto                   tShared   = mSharedDesignVariables.find( tVariable.get_id() );
                if ( !tVariable.is_constant() and tVariable.get_name().empty() and tShared != mSharedDesignVariables.end() )
                {
                    tText.insert( tText.size() - 1, ", " + tShared->second );
                }
            }
            mXmlWriter->add_parameter_to_buffer( iParamToAdd.get_name(), tText );
        }
    }

    // -----------------------------------------------------------------------------

    std::string
    Library_IO::get_sub_parameter_list_location_in_xml_tree(
            const Module_Type aModule,
            const uint                aSubParamListIndex,
            const bool                aIsInnerParamList )
    {
        // initialize the location with the root of the xml tree
        std::string tLocation = XML_PARAMETER_FILE_ROOT;

        // get the name of the module and add it to the location
        std::string tModuleName = convert_parameter_list_enum_to_string( aModule );
        tLocation               = tLocation + "." + tModuleName;

        // if a sub-parameter list index has been provided
        if ( aSubParamListIndex < MORIS_UINT_MAX )
        {
            // get the name of the sub-parameter list
            std::string tSubParamListName = get_submodule_names( aModule )( aSubParamListIndex );

            // add it to the location if not empty, otherwise don't add anything
            if ( tSubParamListName != "" )
            {
                tLocation = tLocation + "." + tSubParamListName;
            }
        }

        if ( aIsInnerParamList )
        {
            // get the name of the sub-parameter list
            std::string tInnerSubParamListName = get_inner_sub_parameter_list_name( aModule, aSubParamListIndex );

            // add it to the location if not empty, otherwise don't add anything
            if ( tInnerSubParamListName != "" )
            {
                tLocation = tLocation + "." + tInnerSubParamListName;
            }
        }

        // return the location path
        return tLocation;
    }

    //------------------------------------------------------------------------------------------------------------------

    Module_Parameter_Lists
    Library_IO::get_parameters_for_module( Module_Type aParamListType ) const
    {
        // check that the parameter lists are complete
        MORIS_ERROR( mLibraryIsFinalized,
                "Library_IO::get_parameters_for_module() - "
                "Library has not been fully initialized. "
                "The Library needs to be finalized before parameters can be loaded." );

        // get the parameter list for the module and return it
        uint tParamListIndex = (uint)( aParamListType );
        return mParameterLists( tParamListIndex );
    }

    //------------------------------------------------------------------------------------------------------------------
    void Library_IO::check_parameters()
    {
        // Loop over all modules
        for ( uint iModuleIndex = 0; iModuleIndex < mParameterLists.size(); iModuleIndex++ )
        {
            // Loop over module sub-vectors
            for ( uint iOuterIndex = 0; iOuterIndex < mParameterLists( iModuleIndex ).size(); iOuterIndex++ )
            {
                // Loop over parameter lists in sub-vector
                for ( uint iInnerIndex = 0; iInnerIndex < mParameterLists( iModuleIndex )( iOuterIndex ).size(); iInnerIndex++ )
                {
                    // Get parameter list
                    const Parameter_List& tParameterList = mParameterLists( iModuleIndex )( iOuterIndex )( iInnerIndex );

                    // Loop over mapped parameters
                    for ( auto iParameterPair : tParameterList )
                    {
                        // Get external validator
                        const External_Validator& tExternalValidator = iParameterPair.get_parameter().get_external_validator();

                        // Check if parameter needs linking (has not been cross-validated yet)
                        if ( iParameterPair.get_parameter().needs_linking() )
                        {
                            // Go through entry types
                            switch ( iParameterPair.get_parameter().get_entry_type() )
                            {
                                case Entry_Type::FREE:
                                {
                                    // Do nothing
                                    break;
                                }
                                case Entry_Type::SELECTION:
                                {
                                    // Build internal variants that need to be checked
                                    Vector< Variant > iInternalVariants = split_variant( iParameterPair.get_parameter().get_value() );

                                    // Get valid external variants
                                    Vector< Variant > tExternalVariants = this->get_external_variants( tExternalValidator, tParameterList );

                                    // Loop over all internal variants
                                    bool        tAllMatchesFound = true;
                                    std::string tInternalVariantNotFound;
                                    for ( const Variant& iInternalOption : iInternalVariants )
                                    {
                                        // Check options for a match
                                        bool tMatchFound = false;
                                        for ( const Variant& iExternalOption : tExternalVariants )
                                        {
                                            if ( iInternalOption == iExternalOption )
                                            {
                                                tMatchFound = true;
                                                break;
                                            }
                                        }

                                        // If match not found, exit
                                        if ( not tMatchFound )
                                        {
                                            tInternalVariantNotFound = convert_variant_to_string( iInternalOption );
                                            tAllMatchesFound         = false;
                                            break;
                                        }
                                    }

                                    // Error if no match was found
                                    if ( not tAllMatchesFound )
                                    {
                                        // Comma-separated list of options
                                        std::string tExternalOptionList;
                                        std::string tDelimiter;
                                        for ( const Variant& iExternalOption : tExternalVariants )
                                        {
                                            tExternalOptionList += tDelimiter + convert_variant_to_string( iExternalOption );
                                            tDelimiter = ", ";
                                        }

                                        // Additional info about where the checked options came from
                                        std::string tExternalValidatorString =
                                                "These selections are taken from parameter " + tExternalValidator.mParameterName + ", located in the ";
                                        if ( tExternalValidator.mParameterListType == Module_Type::END_ENUM )
                                        {
                                            tExternalValidatorString +=
                                                    convert_parameter_list_enum_to_string( (Module_Type)iModuleIndex )
                                                    + " parameters with outer vector index " + std::to_string( iOuterIndex ) + " and inner vector index " + std::to_string( iInnerIndex );
                                        }
                                        else
                                        {
                                            tExternalValidatorString +=
                                                    convert_parameter_list_enum_to_string( tExternalValidator.mParameterListType )
                                                    + " parameters with outer vector index " + std::to_string( tExternalValidator.mParameterListIndex );
                                        }

                                        // Execute error
                                        MORIS_ERROR( tAllMatchesFound,
                                                "Parameter %s was set with an invalid value, %s. It requires one of the following selections:\n\t%s\n(%s)",
                                                iParameterPair.get_name().c_str(),
                                                tInternalVariantNotFound.c_str(),
                                                tExternalOptionList.c_str(),
                                                tExternalValidatorString.c_str() );
                                    }
                                    break;
                                }
                                case Entry_Type::LINKED_SIZE_VECTOR:
                                {
                                    // Get valid external variants
                                    Vector< Variant > tExternalVariants = this->get_external_variants( tExternalValidator, tParameterList );

                                    // Check that we have single external variant (for now, this can be changed in the future)
                                    MORIS_ERROR( tExternalVariants.size() == 1,
                                            "%lu variants were found for the external size validation of parameter %s.",
                                            tExternalVariants.size(),
                                            iParameterPair.get_name().c_str() );

                                    bool tSizeMatch = get_size( iParameterPair.get_parameter().get_value() ) == get_size( tExternalVariants( 0 ) );
                                    if ( not tSizeMatch )
                                    {
                                        // Additional info about where the checked options came from
                                        std::string tExternalValidatorString =
                                                "This size is based on parameter " + tExternalValidator.mParameterName + ", located in the ";
                                        if ( tExternalValidator.mParameterListType == Module_Type::END_ENUM )
                                        {
                                            tExternalValidatorString +=
                                                    convert_parameter_list_enum_to_string( (Module_Type)iModuleIndex )
                                                    + " parameters with outer vector index " + std::to_string( iOuterIndex ) + " and inner vector index " + std::to_string( iInnerIndex );
                                        }
                                        else
                                        {
                                            tExternalValidatorString +=
                                                    convert_parameter_list_enum_to_string( tExternalValidator.mParameterListType )
                                                    + " parameters with outer vector index " + std::to_string( tExternalValidator.mParameterListIndex );
                                        }

                                        // Execute error
                                        MORIS_ERROR( tSizeMatch,
                                                "Parameter %s was set with an invalid value, %s. It requires a size of %u.\n(%s)",
                                                iParameterPair.get_name().c_str(),
                                                iParameterPair.get_parameter().get_string().c_str(),
                                                get_size( tExternalVariants( 0 ) ),
                                                tExternalValidatorString.c_str() );
                                    }
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    Vector< Variant > Library_IO::get_external_variants(
            const External_Validator& aExternalValidator,
            const Parameter_List&     aContainingParameterList )
    {
        // Start with empty vector
        Vector< Variant > tExternalOptions;

        // Check if external validation is required
        if ( aExternalValidator.mParameterListType == Module_Type::END_ENUM )
        {
            // Return single parameter
            tExternalOptions = { aContainingParameterList.get_variant( aExternalValidator.mParameterName ) };
        }
        else
        {
            // Check if parameter list exists
            if ( mParameterLists( (uint)aExternalValidator.mParameterListType ).size() > 0 )
            {
                // Loop over parameter lists in external module sub-vector
                for ( const auto& iExternalParameterList : mParameterLists( (uint)aExternalValidator.mParameterListType )( aExternalValidator.mParameterListIndex ) )
                {
                    // Check if external parameter exists here
                    if ( iExternalParameterList.exists( aExternalValidator.mParameterName ) )
                    {
                        tExternalOptions.push_back( iExternalParameterList.get_variant( aExternalValidator.mParameterName ) );
                    }
                }
            }
        }

        // Return options
        return tExternalOptions;
    }

    //------------------------------------------------------------------------------------------------------------------
    // FREE FUNCTIONS

    bool string_ends_with(
            const std::string& aString,
            const std::string& aEnding )
    {
        return aString.substr( aString.length() - aEnding.length() ) == aEnding;
    }

    //------------------------------------------------------------------------------------------------------------------

    /**
     * @brief create_parameter_list - This function creates a parameter list for a given module, child, and sub-child
     * @param aModule - The project index
     * @param aChild - The sub-module index
     * @param aSubChild - Should be 0 unless a sub-module has inner types (for instance GEN/Geometries, OPT/Algorithms and SOL/LinearAlgorithms)
     * @return Parameter_List
     */
    Parameter_List create_parameter_list( Module_Type aModule, uint aChild, uint aSubChild )
    {
        /*
        function name: create_parameter_list
        parameters:
          Parameter_List_Type aModule (ENUM) -> this gives the project name
          uint aChild -> gives the child index
          uint aSubChild -> gives the Sub-Child (inner sub-module) index
        returns:
            QList <QStringList>
                the create_function returns a ParameterList object that is a type of map
                The 0th index of the QList gives the "keys" of the map
                The 1st index of the QList gives the default "values" of the map
        */
        switch ( aModule )
        {
            case Module_Type::OPT:
                switch ( aChild )
                {
                    case 0:
                        return prm::create_opt_problem_parameter_list();

                    case 1:
                        return prm::create_opt_interface_parameter_list();

                        // Commented out the Interface manager for now

                        // switch ( aSubChild )
                        // {
                        //     case 0:
                        //         return prm::create_opt_interface_parameter_list();

                        //         break;

                        //     case 1:
                        //         return prm::create_opt_interface_manager_parameter_list();

                        //         break;

                        //     default:
                        //         break;
                        // }

                        break;

                    case 2:
                        switch ( aSubChild )
                        {

                            // Eventually create an enum to check this
                            case 0:
                                return prm::create_gcmma_parameter_list();

                            case 1:
                                return prm::create_lbfgs_parameter_list();

                            case 2:
                                return prm::create_sqp_parameter_list();

                            case 3:
                                return prm::create_sweep_parameter_list();
                            default:
                                break;
                        }
                        break;

                    default:
                        break;
                }
                // Free
                break;

            case Module_Type::HMR:
                return prm::create_hmr_parameter_list();

            case Module_Type::STK:
                return prm::create_stk_parameter_list();

            case Module_Type::XTK:
                return prm::create_xtk_parameter_list();

            case Module_Type::GEN:
                switch ( aChild )
                {
                    case 0:
                    {
                        return prm::create_gen_parameter_list();
                    }

                    case 1:
                    {
                        if ( aSubChild == (uint)gen::Field_Type::SURFACE_MESH )
                        {
                            return prm::create_surface_mesh_geometry_parameter_list();
                        }
                        else if ( aSubChild == (uint)gen::Field_Type::VOXEL || aSubChild > (uint)gen::Field_Type::STRUT )
                        {
                            return prm::create_voxel_geometry_parameter_list();
                        }
                        else
                        {
                            return prm::create_level_set_geometry_parameter_list( (gen::Field_Type)aSubChild );
                        }
                        break;
                    }
                    case 2:
                    {
                        return prm::create_gen_property_parameter_list( gen::Field_Type::CONSTANT );
                    }
                    default:
                    {
                        break;
                    }
                }
                break;

            case Module_Type::FEM:
                /*
                 * Set of Dropdowns for tParameterList[0] (property_name in FEM)
                 * //Dropdown
                 * PropDensity, PropYoungs, PropPoisson,
                 * PropCTE, PropRefTemp, PropConductivity,
                 * PropCapacity, PropDirichlet, PropSelectX,
                 * PropSelectY, PropSelectZ, PropInnerPressureLoad,
                 * Pro#include <QApplication>
                 * pOuterPressureLoad, PropOuterTemperature
                 */
                switch ( aChild )
                {
                    case 0:
                        return prm::create_property_parameter_list();

                    case 1:
                        return prm::create_constitutive_model_parameter_list();

                    case 2:
                        return prm::create_stabilization_parameter_parameter_list();

                    case 3:
                        return prm::create_IWG_parameter_list();

                    case 4:
                        return prm::create_IQI_parameter_list();

                    case 5:
                        return prm::create_computation_parameter_list();

                    case 6:
                        return prm::create_fem_field_parameter_list();

                    case 7:
                        return prm::create_phase_parameter_list();

                    case 8:
                        return prm::create_material_model_parameter_list();

                    default:
                        break;
                }


                break;

            case Module_Type::SOL:
                //
                switch ( aChild )
                {
                    case 0:

                        switch ( aSubChild )
                        {
                            case 0:
                                return prm::create_linear_algorithm_parameter_list_aztec();

                            case 1:
                                return prm::create_linear_algorithm_parameter_list_amesos();

                            case 2:
                                return prm::create_linear_algorithm_parameter_list_belos();

                            case 3:
                                return prm::create_linear_algorithm_parameter_list_petsc();

                            case 4:
                                return prm::create_eigen_algorithm_parameter_list();

                            case 5:
                                // Need to add ML here
                                return prm::create_linear_algorithm_parameter_list_belos();

                            case 6:
                                return prm::create_slepc_algorithm_parameter_list();

                            default:
                                break;
                        }
                        break;

                    case 1:
                        return prm::create_linear_solver_parameter_list();

                    case 2:
                        return prm::create_nonlinear_algorithm_parameter_list();

                    case 3:
                        return prm::create_nonlinear_solver_parameter_list();

                    case 4:
                        return prm::create_time_solver_algorithm_parameter_list();

                    case 5:
                        return prm::create_time_solver_parameter_list();

                    case 6:
                        return prm::create_solver_warehouse_parameterlist();

                    case 7:
                        // Need to add Preconditioners
                        return prm::create_material_model_parameter_list();

                    default:
                        break;
                }

                break;

            case Module_Type::MSI:
                return prm::create_msi_parameter_list();

            case Module_Type::VIS:
                return prm::create_vis_parameter_list();    //

            case Module_Type::MIG:
                return prm::create_mig_parameter_list();

            case Module_Type::WRK:
                return prm::create_wrk_parameter_list();

            case Module_Type::MORISGENERAL:
                switch ( aChild )
                {
                    case 0:
                    {
                        return prm::create_moris_general_parameter_list();
                    }
                    break;

                    case 1:
                    {
                        return prm::create_moris_general_parameter_list();
                    }
                    break;

                    case 2:
                    {
                        return prm::create_moris_general_parameter_list();
                    }
                    break;

                    case 3:
                    {
                        // TD_OPERATOR: an empty list like the other MORISGENERAL children; a deck fills it with
                        // prm::create_td_operator_parameter_list(), and the workflow builds the operator only then
                        return prm::create_moris_general_parameter_list();
                    }
                    break;

                    default:
                        break;
                }
                break;

            default:
                break;
        }

        MORIS_ERROR( false, "Library_Enums::get_number_of_sub_parameter_lists_in_module() - Parameter list type enum unknown." );
        return Parameter_List( "" );
    }

    Module_Parameter_Lists read_module( uint aRoot )
    {
        // Create the 3d vector
        Module_Parameter_Lists tParameterList( static_cast< Module_Type >( aRoot ) );
        for ( uint iChild = 0; iChild < get_number_of_sub_parameter_lists_in_module( (Module_Type)aRoot ); iChild++ )
        {
            if ( ( aRoot == (uint)( Module_Type::OPT ) && iChild == (uint)( OPT_Submodule::ALGORITHMS ) )
                    || ( aRoot == (uint)( Module_Type::GEN ) && iChild == (uint)( GEN_Submodule::GEOMETRIES ) )
                    || ( aRoot == (uint)( Module_Type::SOL ) && iChild == (uint)( SOL_Submodule::LINEAR_ALGORITHMS ) ) )
            {
            }
            else
            {
                tParameterList( iChild ).add_parameter_list( create_parameter_list( (Module_Type)aRoot, iChild, 0 ) );
            }
        }

        // Resize based on the projects/sub-projects
        // Populate based on the parameter_list
        return tParameterList;
    }

}    // namespace moris
