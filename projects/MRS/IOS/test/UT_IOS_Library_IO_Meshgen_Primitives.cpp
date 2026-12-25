/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_IOS_Library_IO_Meshgen_Primitives.cpp
 *
 */

#include <catch.hpp>

#include <filesystem>
#include <fstream>
#include <string>

#include "cl_Library_IO_Meshgen.hpp"
#include "cl_Communication_Tools.hpp"
#include "parameters.hpp"

namespace moris
{
    //------------------------------------------------------------------------------------------------------------------

    /**
     * Reads the pre-defined geometries of a mesh generation input file.
     *
     * @param aGeometries Content of the 'Geometries' tag
     * @return GEN parameter lists
     */
    static Module_Parameter_Lists
    load_geometries( const std::string& aGeometries )
    {
        std::string tPath = ( std::filesystem::temp_directory_path() / ( "moris_meshgen_primitives_" + std::to_string( par_rank() ) + ".xml" ) ).string();
        std::ofstream( tPath )
                << "<MeshGenerationParameterList><Geometries>" << aGeometries << "</Geometries>"
                << "<BackgroundMeshes>"
                << "<BaseGrid><Size>2,2,2</Size><Dimensions>2.0,2.0,2.0</Dimensions><Origin>0.0,0.0,0.0</Origin></BaseGrid>"
                << "<MeshGrids><MeshGrid ind=\"0\"/></MeshGrids>"
                << "<BsplineMeshes><BsplineMesh ind=\"0\"><MeshGridIndex>0</MeshGridIndex><PolynomialOrder>1</PolynomialOrder></BsplineMesh></BsplineMeshes>"
                << "</BackgroundMeshes>"
                << "<ForegroundMesh><DecompositionGrid>0</DecompositionGrid></ForegroundMesh>"
                << "</MeshGenerationParameterList>";

        Library_IO_Meshgen tLibrary;
        tLibrary.load_parameter_list( tPath, File_Type::XML_FILE );
        tLibrary.load_parameters_from_xml();
        std::filesystem::remove( tPath );
        return tLibrary.get_parameter_lists()( static_cast< uint >( Module_Type::GEN ) );
    }

    //------------------------------------------------------------------------------------------------------------------

    /**
     * Gets the value of a design variable of a geometry.
     */
    static real
    get_value( Module_Parameter_Lists& aParameterLists, uint aGeometry, const std::string& aName )
    {
        return aParameterLists( GEN::GEOMETRIES )( aGeometry ).get< Design_Variable >( aName ).get_value();
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Mesh generation ellipsoid semi-diameters", "[IOS],[Library_IO],[meshgen]" )
    {
        Module_Parameter_Lists tParameterLists = load_geometries(
                "<Geometry field_type=\"pre_defined\" geom=\"ellipsoid\"><Point>1.0,2.0,3.0</Point><SemiDiameters>0.4,0.5,0.6</SemiDiameters></Geometry>" );

        CHECK( get_value( tParameterLists, 0, "center_x" ) == 1.0 );
        CHECK( get_value( tParameterLists, 0, "center_y" ) == 2.0 );
        CHECK( get_value( tParameterLists, 0, "center_z" ) == 3.0 );
        CHECK( get_value( tParameterLists, 0, "semidiameter_x" ) == 0.4 );
        CHECK( get_value( tParameterLists, 0, "semidiameter_y" ) == 0.5 );
        CHECK( get_value( tParameterLists, 0, "semidiameter_z" ) == 0.6 );
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Mesh generation CAD primitives", "[IOS],[Library_IO],[meshgen]" )
    {
        Module_Parameter_Lists tParameterLists = load_geometries(
                "<Geometry field_type=\"pre_defined\" geom=\"box\"><Point>1.0,2.0,3.0</Point><Axis>0.0,1.0,0.0</Axis><Rotation>0.5</Rotation><Size>4.0,5.0,6.0</Size></Geometry>"
                "<Geometry field_type=\"pre_defined\" geom=\"cylinder\"><Point>1.0,2.0,3.0</Point><Radius>0.5</Radius><Height>2.5</Height></Geometry>"
                "<Geometry field_type=\"pre_defined\" geom=\"capsule\"><Point>1.0,2.0,3.0</Point><Radius>0.5</Radius><Height>2.5</Height></Geometry>"
                "<Geometry field_type=\"pre_defined\" geom=\"cone\"><Point>1.0,2.0,3.0</Point><Radius>0.5</Radius><Height>2.5</Height><TopRadius>0.25</TopRadius></Geometry>"
                "<Geometry field_type=\"pre_defined\" geom=\"torus\"><Point>1.0,2.0,3.0</Point><MajorRadius>1.5</MajorRadius><MinorRadius>0.5</MinorRadius></Geometry>" );

        REQUIRE( tParameterLists( GEN::GEOMETRIES ).size() == 5 );

        // Box
        CHECK( tParameterLists( GEN::GEOMETRIES )( 0 ).get< gen::Field_Type >( "field_type" ) == gen::Field_Type::BOX );
        CHECK( get_value( tParameterLists, 0, "center_z" ) == 3.0 );
        CHECK( get_value( tParameterLists, 0, "axis_y" ) == 1.0 );
        CHECK( get_value( tParameterLists, 0, "axis_z" ) == 0.0 );
        CHECK( get_value( tParameterLists, 0, "rotation" ) == 0.5 );
        CHECK( get_value( tParameterLists, 0, "size_x" ) == 4.0 );
        CHECK( get_value( tParameterLists, 0, "size_y" ) == 5.0 );
        CHECK( get_value( tParameterLists, 0, "size_z" ) == 6.0 );

        // Cylinder, capsule, and cone, with the axis along z by default
        for ( uint iGeometry : { 1, 2, 3 } )
        {
            CHECK( get_value( tParameterLists, iGeometry, "axis_z" ) == 1.0 );
            CHECK( get_value( tParameterLists, iGeometry, "radius" ) == 0.5 );
            CHECK( get_value( tParameterLists, iGeometry, "height" ) == 2.5 );
        }
        CHECK( tParameterLists( GEN::GEOMETRIES )( 1 ).get< gen::Field_Type >( "field_type" ) == gen::Field_Type::CYLINDER );
        CHECK( tParameterLists( GEN::GEOMETRIES )( 2 ).get< gen::Field_Type >( "field_type" ) == gen::Field_Type::CAPSULE );
        CHECK( tParameterLists( GEN::GEOMETRIES )( 3 ).get< gen::Field_Type >( "field_type" ) == gen::Field_Type::CONE );
        CHECK( get_value( tParameterLists, 3, "top_radius" ) == 0.25 );

        // Torus
        CHECK( tParameterLists( GEN::GEOMETRIES )( 4 ).get< gen::Field_Type >( "field_type" ) == gen::Field_Type::TORUS );
        CHECK( get_value( tParameterLists, 4, "major_radius" ) == 1.5 );
        CHECK( get_value( tParameterLists, 4, "minor_radius" ) == 0.5 );

        // A cone without a top radius is pointed
        tParameterLists = load_geometries( "<Geometry field_type=\"pre_defined\" geom=\"cone\"><Point>1.0,2.0,3.0</Point><Radius>0.5</Radius><Height>2.5</Height></Geometry>" );
        CHECK( get_value( tParameterLists, 0, "top_radius" ) == 0.0 );

        // Missing dimensions are reported
        REQUIRE_THROWS( load_geometries( "<Geometry field_type=\"pre_defined\" geom=\"cylinder\"><Point>1.0,2.0,3.0</Point><Radius>0.5</Radius></Geometry>" ) );
    }

    //------------------------------------------------------------------------------------------------------------------

}    // namespace moris
