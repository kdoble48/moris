/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_IOS_Library_IO_Geometry_Numbers.cpp
 *
 */

#include <catch.hpp>

#include <string>

#include "cl_Library_IO.hpp"
#include "fn_Parameter_List_From_Text.hpp"
#include "parameters.hpp"

namespace moris
{
    /**
     * Creates a geometry the way an XML input file does, from the number in its 'field_type' tag.
     */
    static Parameter_List
    create_geometry( uint aNumber )
    {
        Vector< std::string > tKeys   = { "field_type" };
        Vector< std::string > tValues = { std::to_string( aNumber ) };
        Parameter_List        tDefaults  = create_default_parameter_list( Module_Type::GEN, static_cast< uint >( GEN::GEOMETRIES ), tKeys, tValues );
        Parameter_List        tGeometry  = tDefaults;
        set_parameters_from_text( tGeometry, tDefaults, tKeys, tValues );
        return tGeometry;
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Library_IO geometry numbers in XML files", "[moris],[ios],[Library_IO],[geometry numbers]" )
    {
        // Existing files rely on 1 to 15, so these must never change
        Vector< std::pair< uint, gen::Field_Type > > tLevelSets = {
            { 1, gen::Field_Type::CONSTANT },
            { 2, gen::Field_Type::LINE },
            { 3, gen::Field_Type::CIRCLE },
            { 4, gen::Field_Type::SUPERELLIPSE },
            { 5, gen::Field_Type::PLANE },
            { 6, gen::Field_Type::SPHERE },
            { 7, gen::Field_Type::SUPERELLIPSOID },
            { 8, gen::Field_Type::SCALED_FIELD },
            { 9, gen::Field_Type::COMBINED_FIELDS },
            { 10, gen::Field_Type::NODAL_FROM_FILE },
            { 11, gen::Field_Type::SIGNED_DISTANCE_OBJECT },
            { 12, gen::Field_Type::SIGNED_DISTANCE_IMAGE },
            { 13, gen::Field_Type::USER_DEFINED },
            { 16, gen::Field_Type::BOX },
            { 17, gen::Field_Type::CYLINDER },
            { 18, gen::Field_Type::CAPSULE },
            { 19, gen::Field_Type::CONE },
            { 20, gen::Field_Type::TORUS },
            { 21, gen::Field_Type::STRUT }
        };

        for ( const auto& [ tNumber, tType ] : tLevelSets )
        {
            Parameter_List tGeometry = create_geometry( tNumber );
            CAPTURE( tNumber );
            CHECK( tGeometry.get< gen::Field_Type >( "field_type" ) == tType );

            // The parameters belong to the same type
            CHECK( tGeometry.size() == prm::create_level_set_geometry_parameter_list( tType ).size() );
        }

        CHECK( create_geometry( 17 ).exists( "radius" ) );
        CHECK( create_geometry( 20 ).exists( "major_radius" ) );

        // Surface meshes and voxels
        CHECK( create_geometry( 14 ).get< std::string >( "geometry_type" ) == "surface_mesh" );
        CHECK( create_geometry( 15 ).get< std::string >( "geometry_type" ) == "voxel" );
    }
}    // namespace moris
