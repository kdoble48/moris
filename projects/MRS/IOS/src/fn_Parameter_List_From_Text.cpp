/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_Parameter_List_From_Text.cpp
 *
 */

#include "fn_Parameter_List_From_Text.hpp"

#include <algorithm>
#include <cctype>

#include "cl_Module_Parameter_Lists.hpp"
#include "parameters.hpp"

namespace moris
{
    namespace
    {
        /**
         * Gets a value by the name of its parameter, without quotes, or an empty text if the parameter is not given.
         */
        std::string
        find_value(
                const Vector< std::string >& aNames,
                const Vector< std::string >& aValues,
                const std::string&           aName )
        {
            auto tFound = std::find( aNames.begin(), aNames.end(), aName );
            if ( tFound == aNames.end() )
            {
                return "";
            }
            Variant tValue = std::string();
            convert_string_to_variant( aValues( std::distance( aNames.begin(), tFound ) ), tValue );
            return std::get< std::string >( tValue );
        }

        //--------------------------------------------------------------------------------------------------------------

        bool
        has_any( const Vector< std::string >& aNames, const Vector< std::string >& aCandidates )
        {
            return std::any_of( aCandidates.begin(), aCandidates.end(), [ &aNames ]( const std::string& aCandidate ) {
                return std::find( aNames.begin(), aNames.end(), aCandidate ) != aNames.end();
            } );
        }

        //--------------------------------------------------------------------------------------------------------------

        /**
         * Gets the number of an enum value from its name or from its number.
         */
        uint
        find_enum(
                const std::string&           aParameterName,
                const std::string&           aText,
                const Vector< std::string >& aEnumNames )
        {
            for ( uint iEnum = 0; iEnum < aEnumNames.size(); iEnum++ )
            {
                if ( aText == aEnumNames( iEnum ) or aText == std::to_string( iEnum ) )
                {
                    return iEnum;
                }
            }

            std::string tOptions;
            for ( uint iEnum = 0; iEnum < aEnumNames.size(); iEnum++ )
            {
                tOptions += ( iEnum > 0 ? ", " : "" ) + aEnumNames( iEnum );
            }
            MORIS_ERROR( false, "Parameter %s cannot be \"%s\". Valid values are: %s.", aParameterName.c_str(), aText.c_str(), tOptions.c_str() );
            return 0;
        }

        //--------------------------------------------------------------------------------------------------------------

        Parameter_List
        create_geometry( const Vector< std::string >& aNames, const Vector< std::string >& aValues )
        {
            const std::string tFieldType    = find_value( aNames, aValues, "field_type" );
            std::string       tGeometryType = find_value( aNames, aValues, "geometry_type" );

            MORIS_ERROR( !tFieldType.empty() or !tGeometryType.empty(),
                    "A geometry needs a field_type, such as SPHERE, or a geometry_type of surface_mesh or voxel." );

            // The field type also has numbers for the geometries without a field
            const uint tField = tFieldType.empty() ? 0 : find_enum( "field_type", tFieldType, gen::Field_Type_String::values );
            if ( tGeometryType.empty() )
            {
                tGeometryType = tField == static_cast< uint >( gen::Field_Type::SURFACE_MESH ) ? "surface_mesh"
                              : tField == static_cast< uint >( gen::Field_Type::VOXEL )        ? "voxel"
                                                                                               : "level_set";
            }

            if ( tGeometryType == "surface_mesh" )
            {
                return prm::create_surface_mesh_geometry_parameter_list();
            }
            if ( tGeometryType == "voxel" )
            {
                return prm::create_voxel_geometry_parameter_list();
            }
            MORIS_ERROR( tGeometryType == "level_set",
                    "Parameter geometry_type cannot be \"%s\". Valid values are: level_set, surface_mesh, voxel.",
                    tGeometryType.c_str() );

            // Any parameter of the pattern makes it an array of fields
            if ( has_any( aNames, { "number_of_fields_x", "number_of_fields_y", "number_of_fields_z", "minimum_spacing_x", "minimum_spacing_y", "minimum_spacing_z" } ) )
            {
                return prm::create_field_array_parameter_list( static_cast< gen::Field_Type >( tField ) );
            }
            return prm::create_level_set_geometry_parameter_list( static_cast< gen::Field_Type >( tField ) );
        }

        //--------------------------------------------------------------------------------------------------------------

        Parameter_List
        create_property_or_field( const Vector< std::string >& aNames, const Vector< std::string >& aValues )
        {
            const std::string tFieldType = find_value( aNames, aValues, "field_type" );
            const uint        tField     = tFieldType.empty() ? static_cast< uint >( gen::Field_Type::CONSTANT )
                                                              : find_enum( "field_type", tFieldType, gen::Field_Type_String::values );

            // A property sets a design-dependent value on the mesh. All others are fields that geometries are made from.
            Parameter_List tProperty = prm::create_gen_property_parameter_list( static_cast< gen::Field_Type >( tField ) );
            if ( has_any( aNames, { "design_type", "pdv_type" } ) )
            {
                return tProperty;
            }
            return prm::create_field_parameter_list( static_cast< gen::Field_Type >( tField ) );
        }

        //--------------------------------------------------------------------------------------------------------------

        Parameter_List
        create_algorithm( const Vector< std::string >& aNames, const Vector< std::string >& aValues )
        {
            const std::string tAlgorithm = find_value( aNames, aValues, "algorithm" );
            std::string       tOptions;
            for ( auto iType : { opt::Optimization_Algorithm_Type::GCMMA,
                          opt::Optimization_Algorithm_Type::MMA,
                          opt::Optimization_Algorithm_Type::LBFGS,
                          opt::Optimization_Algorithm_Type::SQP,
                          opt::Optimization_Algorithm_Type::SWEEP,
                          opt::Optimization_Algorithm_Type::ROL,
                          opt::Optimization_Algorithm_Type::ADAM_PROJ,
                          opt::Optimization_Algorithm_Type::TD_SLERP } )
            {
                Parameter_List    tParameterList = prm::create_optimization_algorithm_parameter_list( iType );
                const std::string tName          = tParameterList.get< std::string >( "algorithm" );
                if ( tName == tAlgorithm )
                {
                    return tParameterList;
                }
                tOptions += ( tOptions.empty() ? "" : ", " ) + tName;
            }
            MORIS_ERROR( false, "Parameter algorithm cannot be \"%s\". Valid values are: %s.", tAlgorithm.c_str(), tOptions.c_str() );
            return Parameter_List( "" );
        }
    }    // namespace

    //------------------------------------------------------------------------------------------------------------------

    Parameter_List
    create_default_parameter_list(
            Module_Type                  aModule,
            uint                         aSubmodule,
            const Vector< std::string >& aNames,
            const Vector< std::string >& aValues )
    {
        // Submodules with different kinds of parameter lists
        if ( aModule == Module_Type::OPT and aSubmodule == static_cast< uint >( OPT::ALGORITHMS ) )
        {
            return create_algorithm( aNames, aValues );
        }
        if ( aModule == Module_Type::OPT and aSubmodule == static_cast< uint >( OPT::INTERFACE ) )
        {
            return has_any( aNames, { "shared_advs", "parallel", "num_processors_per_interface" } )
                         ? prm::create_opt_interface_manager_parameter_list()
                         : prm::create_opt_interface_parameter_list();
        }
        if ( aModule == Module_Type::GEN and aSubmodule == static_cast< uint >( GEN::GEOMETRIES ) )
        {
            return create_geometry( aNames, aValues );
        }
        if ( aModule == Module_Type::GEN and aSubmodule == static_cast< uint >( GEN::PROPERTIES ) )
        {
            return create_property_or_field( aNames, aValues );
        }
        if ( aModule == Module_Type::SOL and aSubmodule == static_cast< uint >( SOL::LINEAR_ALGORITHMS ) )
        {
            return prm::create_linear_algorithm_parameter_list( static_cast< sol::SolverType >(
                    find_enum( "Solver_Implementation", find_value( aNames, aValues, "Solver_Implementation" ), sol::SolverType_String::values ) ) );
        }
        if ( aModule == Module_Type::SOL and aSubmodule == static_cast< uint >( SOL::PRECONDITIONERS ) )
        {
            return prm::create_preconditioner_parameter_list( static_cast< sol::PreconditionerType >(
                    find_enum( "Preconditioner_Implementation", find_value( aNames, aValues, "Preconditioner_Implementation" ), sol::PreconditionerType_String::values ) ) );
        }
        if ( aModule == Module_Type::MORISGENERAL )
        {
            Parameter_List tParameterList( get_submodule_names( aModule )( aSubmodule ) );
            switch ( static_cast< MORISGENERAL_Submodule >( aSubmodule ) )
            {
                case MORISGENERAL_Submodule::REMESHING:
                    prm::create_remeshing_parameterlist( tParameterList );
                    break;
                case MORISGENERAL_Submodule::REFINEMENT:
                    prm::create_refinement_parameterlist( tParameterList );
                    break;
                case MORISGENERAL_Submodule::MAPPING:
                    prm::create_mapping_parameterlist( tParameterList );
                    break;
                case MORISGENERAL_Submodule::TD_OPERATOR:
                    tParameterList = prm::create_td_operator_parameter_list();
                    break;
            }
            return tParameterList;
        }

        // All others have one kind of parameter list, which is either there from the beginning or can be added
        Module_Parameter_Lists     tModule( aModule );
        Submodule_Parameter_Lists& tSubmodule = tModule( aSubmodule );
        if ( tSubmodule.size() == 0 )
        {
            tSubmodule.add_parameter_list();
        }
        return tSubmodule( 0 );
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    set_parameters_from_text(
            Parameter_List&              aParameterList,
            const Parameter_List&        aDefaults,
            const Vector< std::string >& aNames,
            const Vector< std::string >& aValues )
    {
        // Only a user-defined field can have any number of variables
        const bool tHasVariables = aParameterList.exists( "field_function_name" );
        for ( uint iName = 0; iName < aNames.size(); iName++ )
        {
            const std::string& tName = aNames( iName );
            if ( tHasVariables and !aParameterList.exists( tName ) and tName.rfind( "variable_", 0 ) == 0 )
            {
                aParameterList.insert( tName, Design_Variable( 0.0 ) );
            }
        }

        for ( auto iParameter : aParameterList )
        {
            const std::string& tName  = iParameter.get_name();
            auto               tFound = std::find( aNames.begin(), aNames.end(), tName );
            if ( tFound == aNames.end() )
            {
                continue;
            }
            std::string tText = aValues( std::distance( aNames.begin(), tFound ) );

            // The type of a field has a range instead of a list of names
            if ( tName == "field_type" and iParameter.get_parameter().index() == variant_index< uint >() )
            {
                tText = std::to_string( find_enum( tName, find_value( aNames, aValues, tName ), gen::Field_Type_String::values ) );
            }

            // A value that is set already is locked, so start again from the default
            if ( iParameter.get_parameter().is_locked() )
            {
                bool tHasDefault = false;
                for ( const auto& iDefault : aDefaults )
                {
                    if ( iDefault.get_name() == tName )
                    {
                        iParameter.get_parameter() = iDefault.get_parameter();
                        tHasDefault                = !iDefault.get_parameter().is_locked();
                        break;
                    }
                }

                // The default is locked where it selects the kind of list, and then the value already is the right one
                if ( !tHasDefault )
                {
                    continue;
                }
            }
            // not locked, as formulas for the objective and constraints still fill in some parameters
            iParameter.get_parameter().set_value_from_text( tName, tText, false );
        }
    }

    //------------------------------------------------------------------------------------------------------------------
}    // namespace moris
