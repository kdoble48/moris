/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Parameter_Schema.cpp
 *
 */

#include "fn_WRK_Parameter_Schema.hpp"

#include <algorithm>
#include <map>
#include <set>

#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/xml_parser.hpp>

#include "cl_Library_IO.hpp"
#include "fn_Parameter_List_From_Text.hpp"
#include "cl_WRK_Json_Writer.hpp"
#include "parameters.hpp"

namespace moris::wrk
{
    //--------------------------------------------------------------------------------------------------------------

    // One kind of parameter list that can be added to a submodule
    struct Schema_Variant
    {
        std::string    mName;
        Parameter_List mParameters;

        // Parameter that selects this variant in an XML file, if there are several
        std::string mXmlSelector;
        std::string mXmlSelectorValue;
    };

    //--------------------------------------------------------------------------------------------------------------

    static Vector< Schema_Variant > get_opt_variants( uint aSubmodule )
    {
        switch ( static_cast< OPT >( aSubmodule ) )
        {
            case OPT::OPTIMIZATION_PROBLEMS:
                return { { "PROBLEM", prm::create_opt_problem_parameter_list(), "", "" } };
            case OPT::INTERFACE:
                return { { "INTERFACE", prm::create_opt_interface_parameter_list(), "", "" },
                    { "INTERFACE_MANAGER", prm::create_opt_interface_manager_parameter_list(), "", "" } };
            case OPT::ALGORITHMS:
            {
                Vector< Schema_Variant > tVariants;
                for ( auto iType : { opt::Optimization_Algorithm_Type::GCMMA,
                              opt::Optimization_Algorithm_Type::MMA,
                              opt::Optimization_Algorithm_Type::LBFGS,
                              opt::Optimization_Algorithm_Type::SQP,
                              opt::Optimization_Algorithm_Type::SWEEP,
                              opt::Optimization_Algorithm_Type::ROL,
                              opt::Optimization_Algorithm_Type::ADAM_PROJ,
                              opt::Optimization_Algorithm_Type::TD_SLERP } )
                {
                    Parameter_List tParameters = prm::create_optimization_algorithm_parameter_list( iType );
                    std::string    tAlgorithm  = tParameters.get< std::string >( "algorithm" );
                    std::string    tName       = tAlgorithm;
                    std::transform( tName.begin(), tName.end(), tName.begin(), ::toupper );
                    tVariants.push_back( { tName, tParameters, "algorithm", tAlgorithm } );
                }
                return tVariants;
            }
        }
        return {};
    }

    //--------------------------------------------------------------------------------------------------------------

    static Vector< Schema_Variant > get_gen_variants( uint aSubmodule )
    {
        const uint tFirstType = static_cast< uint >( gen::Field_Type::CONSTANT );
        const uint tLastType  = static_cast< uint >( gen::Field_Type::TORUS );

        // These two entries only hold the XML numbers of other geometry types, they are not fields
        const uint tSurfaceMesh = static_cast< uint >( gen::Field_Type::SURFACE_MESH );
        const uint tVoxel       = static_cast< uint >( gen::Field_Type::VOXEL );

        Vector< Schema_Variant > tVariants;
        switch ( static_cast< GEN >( aSubmodule ) )
        {
            case GEN::GENERAL:
            {
                tVariants.push_back( { "GENERAL", prm::create_gen_parameter_list(), "", "" } );
                break;
            }
            case GEN::GEOMETRIES:
            {
                // Level sets of each field type
                for ( uint iType = tFirstType; iType <= tLastType; iType++ )
                {
                    if ( iType == tSurfaceMesh || iType == tVoxel )
                    {
                        continue;
                    }
                    tVariants.push_back( { "LEVEL_SET_" + gen::Field_Type_String::values( iType ),
                            prm::create_level_set_geometry_parameter_list( static_cast< gen::Field_Type >( iType ) ),
                            "field_type",
                            std::to_string( iType ) } );
                }

                // Geometry types without a field
                tVariants.push_back( { "SURFACE_MESH", prm::create_surface_mesh_geometry_parameter_list(), "field_type", std::to_string( tSurfaceMesh ) } );
                tVariants.push_back( { "VOXEL", prm::create_voxel_geometry_parameter_list(), "field_type", std::to_string( tVoxel ) } );

                // Arrays of the primitive shapes
                for ( uint iType = static_cast< uint >( gen::Field_Type::LINE ); iType <= static_cast< uint >( gen::Field_Type::SUPERELLIPSOID ); iType++ )
                {
                    tVariants.push_back( { "FIELD_ARRAY_" + gen::Field_Type_String::values( iType ),
                            prm::create_field_array_parameter_list( static_cast< gen::Field_Type >( iType ) ),
                            "field_type",
                            std::to_string( iType ) } );
                }
                break;
            }
            case GEN::PROPERTIES:
            {
                for ( uint iType = tFirstType; iType <= tLastType; iType++ )
                {
                    if ( iType == tSurfaceMesh || iType == tVoxel )
                    {
                        continue;
                    }
                    tVariants.push_back( { gen::Field_Type_String::values( iType ),
                            prm::create_gen_property_parameter_list( static_cast< gen::Field_Type >( iType ) ),
                            "field_type",
                            std::to_string( iType ) } );
                }
                break;
            }
        }
        return tVariants;
    }

    //--------------------------------------------------------------------------------------------------------------

    static Vector< Schema_Variant > get_sol_variants( uint aSubmodule )
    {
        Vector< Schema_Variant > tVariants;
        switch ( static_cast< SOL >( aSubmodule ) )
        {
            case SOL::LINEAR_ALGORITHMS:
            {
                for ( uint iType = 0; iType < static_cast< uint >( sol::SolverType::END_ENUM ); iType++ )
                {
                    tVariants.push_back( { sol::SolverType_String::values( iType ),
                            prm::create_linear_algorithm_parameter_list( static_cast< sol::SolverType >( iType ) ),
                            "Solver_Implementation",
                            std::to_string( iType ) } );
                }
                break;
            }
            case SOL::SOLVER_WAREHOUSE:
            {
                tVariants.push_back( { "SOLVER_WAREHOUSE", prm::create_solver_warehouse_parameterlist(), "", "" } );
                break;
            }
            case SOL::PRECONDITIONERS:
            {
                for ( uint iType = 0; iType < static_cast< uint >( sol::PreconditionerType::END_ENUM ); iType++ )
                {
                    tVariants.push_back( { sol::PreconditionerType_String::values( iType ),
                            prm::create_preconditioner_parameter_list( static_cast< sol::PreconditionerType >( iType ) ),
                            "Preconditioner_Implementation",
                            std::to_string( iType ) } );
                }
                break;
            }
            default:
                break;
        }
        return tVariants;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets every kind of parameter list that can be added to a submodule.
     */
    static Vector< Schema_Variant > get_variants( Module_Type aModule, uint aSubmodule )
    {
        const std::string tSubmoduleName = get_submodule_names( aModule )( aSubmodule );

        // Submodules with several kinds of parameter lists, or without a default
        Vector< Schema_Variant > tVariants;
        switch ( aModule )
        {
            case Module_Type::OPT:
                tVariants = get_opt_variants( aSubmodule );
                break;
            case Module_Type::GEN:
                tVariants = get_gen_variants( aSubmodule );
                break;
            case Module_Type::SOL:
                tVariants = get_sol_variants( aSubmodule );
                break;
            case Module_Type::MORISGENERAL:
            {
                Parameter_List tParameters( tSubmoduleName );
                switch ( static_cast< MORISGENERAL_Submodule >( aSubmodule ) )
                {
                    case MORISGENERAL_Submodule::REMESHING:
                        prm::create_remeshing_parameterlist( tParameters );
                        break;
                    case MORISGENERAL_Submodule::REFINEMENT:
                        prm::create_refinement_parameterlist( tParameters );
                        break;
                    case MORISGENERAL_Submodule::MAPPING:
                        prm::create_mapping_parameterlist( tParameters );
                        break;
                    case MORISGENERAL_Submodule::TD_OPERATOR:
                        tParameters = prm::create_td_operator_parameter_list();
                        break;
                }
                tVariants.push_back( { tSubmoduleName, tParameters, "", "" } );
                break;
            }
            default:
                break;
        }

        // All others have one kind of parameter list, which is either there from the beginning or can be added
        if ( tVariants.empty() )
        {
            Module_Parameter_Lists     tModule( aModule );
            Submodule_Parameter_Lists& tSubmodule = tModule( aSubmodule );
            if ( tSubmodule.size() == 0 )
            {
                tSubmodule.add_parameter_list();
            }
            tVariants.push_back( { tSubmoduleName, tSubmodule( 0 ), "", "" } );
        }

        return tVariants;
    }

    //--------------------------------------------------------------------------------------------------------------

    static std::set< std::string > get_parameter_names( const Parameter_List& aParameters )
    {
        std::set< std::string > tNames;
        for ( const auto& iParameter : aParameters )
        {
            tNames.insert( iParameter.get_name() );
        }
        return tNames;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks if reading this variant from an XML file results in a parameter list with the same parameters.
     */
    static bool is_xml_supported( Module_Type aModule, uint aSubmodule, const Schema_Variant& aVariant )
    {
        // Write all parameters as text, as the parameter receipt does, and read them back
        Vector< std::string > tNames;
        Vector< std::string > tValues;
        for ( const auto& iParameter : aVariant.mParameters )
        {
            tNames.push_back( iParameter.get_name() );
            tValues.push_back( iParameter.get_parameter().get_string() );
        }
        Parameter_List tXmlParameters = create_default_parameter_list( aModule, aSubmodule, tNames, tValues );
        set_parameters_from_text( tXmlParameters, tXmlParameters, tNames, tValues );

        for ( const auto& iParameter : aVariant.mParameters )
        {
            if ( !tXmlParameters.exists( iParameter.get_name() )
                    or convert_variant_to_string( tXmlParameters.get_variant( iParameter.get_name() ) ) != iParameter.get_parameter().get_string() )
            {
                return false;
            }
        }

        return get_parameter_names( tXmlParameters ) == get_parameter_names( aVariant.mParameters );
    }

    //--------------------------------------------------------------------------------------------------------------

    static std::string get_json_type( const Parameter& aParameter )
    {
        static const std::map< uint, std::string > tTypes = {
            { variant_index< bool >(), "bool" },
            { variant_index< uint >(), "uint" },
            { variant_index< sint >(), "int" },
            { variant_index< real >(), "real" },
            { variant_index< std::string >(), "string" },
            { variant_index< std::pair< std::string, std::string > >(), "string_pair" },
            { variant_index< Vector< uint > >(), "uint_list" },
            { variant_index< Vector< sint > >(), "int_list" },
            { variant_index< Vector< real > >(), "real_list" },
            { variant_index< Vector< std::string > >(), "string_list" },
            { variant_index< Design_Variable >(), "design_variable" }
        };
        return tTypes.at( aParameter.index() );
    }

    //--------------------------------------------------------------------------------------------------------------

    static void write_value( Json_Writer& aWriter, const Variant& aValue )
    {
        std::visit(
                [ &aWriter ]( const auto& aStoredValue ) {
                    using Stored_Type = std::decay_t< decltype( aStoredValue ) >;
                    if constexpr ( std::is_same_v< Stored_Type, std::pair< std::string, std::string > > )
                    {
                        aWriter.begin_list().value( aStoredValue.first ).value( aStoredValue.second ).end_list();
                    }
                    else if constexpr ( std::is_same_v< Stored_Type, Design_Variable > )
                    {
                        if ( aStoredValue.is_constant() )
                        {
                            aWriter.value( aStoredValue.get_value() );
                        }
                        else
                        {
                            aWriter.begin_list()
                                    .value( aStoredValue.get_lower_bound() )
                                    .value( aStoredValue.get_value() )
                                    .value( aStoredValue.get_upper_bound() )
                                    .end_list();
                        }
                    }
                    else
                    {
                        aWriter.value( aStoredValue );
                    }
                },
                aValue );
    }

    //--------------------------------------------------------------------------------------------------------------

    static void write_parameter(
            Json_Writer&       aWriter,
            Module_Type        aModule,
            const std::string& aName,
            const Parameter&   aParameter )
    {
        // Locked parameters no longer have a validator
        const bool                  tIsLocked   = aParameter.is_locked();
        const Vector< std::string > tSelections = tIsLocked ? Vector< std::string >() : aParameter.get_selection_names();
        const Vector< Variant >     tRange      = tIsLocked ? Vector< Variant >() : aParameter.get_range();

        // An enum is stored as the index of its name
        const bool tIsEnum = tSelections.size() > 0 and aParameter.index() == variant_index< uint >();

        aWriter.begin_object();
        aWriter.entry( "name", aName );
        aWriter.entry( "type", tIsEnum ? std::string( "enum" ) : get_json_type( aParameter ) );
        aWriter.key( "default" );
        write_value( aWriter, aParameter.get_value() );

        if ( tIsEnum )
        {
            aWriter.entry( "default_name", tSelections( aParameter.get_value< uint >() ) );
        }
        if ( tIsLocked )
        {
            aWriter.entry( "locked", true );
        }
        if ( tSelections.size() > 0 )
        {
            aWriter.entry( "allowed", tSelections );
        }
        if ( tRange.size() == 2 )
        {
            // the bounds of a design variable cannot be used themselves
            const bool tIsExclusive = aParameter.index() == variant_index< Design_Variable >();
            aWriter.key( tIsExclusive ? "exclusive_minimum" : "minimum" );
            write_value( aWriter, tRange( 0 ) );
            aWriter.key( tIsExclusive ? "exclusive_maximum" : "maximum" );
            write_value( aWriter, tRange( 1 ) );
        }

        // Relation to another parameter
        const External_Validator& tExternal = aParameter.get_external_validator();
        if ( !tExternal.mParameterName.empty() )
        {
            aWriter.key( aParameter.get_entry_type() == Entry_Type::LINKED_SIZE_VECTOR ? "same_size_as" : "allowed_from" );
            aWriter.begin_object();
            if ( tExternal.mParameterListType != Module_Type::END_ENUM )
            {
                aWriter.entry( "module", convert_parameter_list_enum_to_string( tExternal.mParameterListType ) );
                aWriter.entry( "submodule", get_submodule_names( tExternal.mParameterListType )( tExternal.mParameterListIndex ) );
            }
            aWriter.entry( "parameter", tExternal.mParameterName );
            aWriter.end_object();
        }
        aWriter.end_object();
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Module_Type > get_all_modules()
    {
        Vector< Module_Type > tModules;
        for ( uint iModule = 0; iModule < static_cast< uint >( Module_Type::END_ENUM ); iModule++ )
        {
            tModules.push_back( static_cast< Module_Type >( iModule ) );
        }
        return tModules;
    }

    //--------------------------------------------------------------------------------------------------------------

    void write_parameter_schema(
            std::ostream&                aStream,
            const Vector< Module_Type >& aModules )
    {
        Json_Writer tWriter( aStream, true );
        tWriter.begin_object();
        tWriter.entry( "schema", "moris-parameters/1" );
        tWriter.key( "modules" ).begin_list();
        for ( Module_Type iModule : aModules )
        {
            const std::string           tModuleName     = convert_parameter_list_enum_to_string( iModule );
            const Vector< std::string > tSubmoduleNames = get_submodule_names( iModule );

            tWriter.begin_object();
            tWriter.entry( "name", tModuleName );
            tWriter.entry( "function", get_name_for_parameter_list_type( iModule ) );
            tWriter.key( "submodules" ).begin_list();
            for ( uint iSubmodule = 0; iSubmodule < tSubmoduleNames.size(); iSubmodule++ )
            {
                const std::string tXmlElement = get_inner_sub_parameter_list_name( iModule, iSubmodule );

                tWriter.begin_object();
                tWriter.entry( "name", tSubmoduleNames( iSubmodule ) );
                tWriter.entry( "index", iSubmodule );
                tWriter.entry( "xml_path",
                        XML_PARAMETER_FILE_ROOT + "." + tModuleName + "." + tSubmoduleNames( iSubmodule )
                                + ( tXmlElement.empty() ? "" : "." + tXmlElement ) );
                tWriter.key( "variants" ).begin_list();
                for ( const Schema_Variant& iVariant : get_variants( iModule, iSubmodule ) )
                {
                    const bool tIsXmlSupported = is_xml_supported( iModule, iSubmodule, iVariant );

                    tWriter.begin_object();
                    tWriter.entry( "name", iVariant.mName );
                    tWriter.entry( "xml_supported", tIsXmlSupported );
                    if ( tIsXmlSupported and !iVariant.mXmlSelector.empty() )
                    {
                        tWriter.key( "xml_selector" ).begin_object().entry( iVariant.mXmlSelector, iVariant.mXmlSelectorValue ).end_object();
                    }
                    tWriter.key( "parameters" ).begin_list();
                    std::set< std::string > tWrittenNames;
                    for ( const auto& iParameter : iVariant.mParameters )
                    {
                        // some parameters are inserted twice, where the second one has no effect
                        if ( tWrittenNames.insert( iParameter.get_name() ).second )
                        {
                            write_parameter( tWriter, iModule, iParameter.get_name(), iParameter.get_parameter() );
                        }
                    }
                    tWriter.end_list();
                    tWriter.end_object();
                }
                tWriter.end_list();
                tWriter.end_object();
            }
            tWriter.end_list();
            tWriter.end_object();
        }
        tWriter.end_list();
        tWriter.end_object();
        aStream << '\n';
    }

    //--------------------------------------------------------------------------------------------------------------

    static bool is_xml_element( const std::string& aKey )
    {
        return aKey != "<xmlattr>" and aKey != "<xmlcomment>" and aKey != "<xmltext>";
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::string > find_ignored_xml_entries(
            const std::string&                      aXmlFile,
            const Vector< Module_Parameter_Lists >& aParameterLists )
    {
        boost::property_tree::ptree tTree;
        boost::property_tree::read_xml( aXmlFile, tTree );

        Vector< std::string > tFindings;

        // Checks the parameters in an element against the parameter list which has been created from it
        auto tCheckParameters = [ &tFindings ]( const std::string& aPath, const boost::property_tree::ptree& aElement, const Submodule_Parameter_Lists& aLists, uint aListIndex ) {
            if ( aListIndex >= aLists.size() )
            {
                tFindings.push_back( aPath + ": not used" );
                return;
            }
            const Parameter_List& tParameters = aLists( aListIndex );
            for ( const auto& [ iElementName, iValue ] : aElement )
            {
                const std::string tName = iValue.get< std::string >( "<xmlattr>.name", iElementName );
                if ( is_xml_element( iElementName ) and !tParameters.exists( tName ) )
                {
                    tFindings.push_back( aPath + ": unknown parameter " + tName );
                }
            }
        };

        // Module names
        std::map< std::string, Module_Type > tModules;
        for ( Module_Type iModule : get_all_modules() )
        {
            tModules[ convert_parameter_list_enum_to_string( iModule ) ] = iModule;
        }

        // Loop over modules
        std::set< std::string > tReadModules;
        for ( const auto& [ iModuleName, iModuleElement ] : tTree.get_child( XML_PARAMETER_FILE_ROOT ) )
        {
            if ( !is_xml_element( iModuleName ) )
            {
                continue;
            }
            if ( tModules.count( iModuleName ) == 0 )
            {
                tFindings.push_back( XML_PARAMETER_FILE_ROOT + ": unknown module " + iModuleName );
                continue;
            }
            if ( !tReadModules.insert( iModuleName ).second )
            {
                tFindings.push_back( XML_PARAMETER_FILE_ROOT + ": module " + iModuleName + " is given more than once" );
                continue;
            }

            // Loop over submodules
            const Module_Type             tModule         = tModules[ iModuleName ];
            const Module_Parameter_Lists& tModuleLists    = aParameterLists( static_cast< uint >( tModule ) );
            const Vector< std::string >   tSubmoduleNames = get_submodule_names( tModule );
            std::set< std::string >       tReadSubmodules;
            if ( tModuleLists.size() == 0 )
            {
                tFindings.push_back( iModuleName + ": module is disabled" );
                continue;
            }
            for ( const auto& [ iSubmoduleName, iSubmoduleElement ] : iModuleElement )
            {
                if ( !is_xml_element( iSubmoduleName ) )
                {
                    continue;
                }
                const uint tSubmodule = std::distance( tSubmoduleNames.begin(), std::find( tSubmoduleNames.begin(), tSubmoduleNames.end(), iSubmoduleName ) );
                if ( tSubmodule == tSubmoduleNames.size() )
                {
                    tFindings.push_back( iModuleName + ": unknown submodule " + iSubmoduleName );
                    continue;
                }
                const std::string tSubmodulePath = iModuleName + "." + iSubmoduleName;
                if ( tSubmodule >= tModuleLists.size() )
                {
                    tFindings.push_back( tSubmodulePath + ": not used" );
                    continue;
                }
                if ( !tReadSubmodules.insert( iSubmoduleName ).second )
                {
                    tFindings.push_back( iModuleName + ": submodule " + iSubmoduleName + " is given more than once" );
                    continue;
                }

                // Parameters are either given directly or in a list of inner elements
                const Submodule_Parameter_Lists& tLists      = tModuleLists( tSubmodule );
                const std::string                tXmlElement = get_inner_sub_parameter_list_name( tModule, tSubmodule );
                if ( tXmlElement.empty() )
                {
                    tCheckParameters( tSubmodulePath, iSubmoduleElement, tLists, 0 );
                    continue;
                }
                uint tListIndex = 0;
                for ( const auto& [ iListName, iListElement ] : iSubmoduleElement )
                {
                    if ( iListName == tXmlElement )
                    {
                        tCheckParameters( tSubmodulePath + "." + tXmlElement + "[" + std::to_string( tListIndex ) + "]", iListElement, tLists, tListIndex );
                        tListIndex++;
                    }
                    else if ( is_xml_element( iListName ) )
                    {
                        tFindings.push_back( tSubmodulePath + ": unknown element " + iListName + ", expected " + tXmlElement );
                    }
                }
            }
        }

        return tFindings;
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
