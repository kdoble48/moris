/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_IOS_Library_IO_XML_Input.cpp
 *
 * An XML file as the only input, and the parameter receipt, which is an XML file that gives the same parameters again.
 */

#include <catch.hpp>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

#include "cl_Communication_Tools.hpp"
#include "cl_Library_IO_Standard.hpp"
#include "cl_Matrix.hpp"
#include "fn_Parameter_List_From_Text.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"

namespace moris
{
    namespace
    {
        typedef void ( *Property_Function )( Matrix< DDRMat >&, Vector< Matrix< DDRMat > >&, void* );
        typedef Matrix< DDRMat > Callback( const Vector< real >&, const Vector< real >& );

        // A file with one path per processor, removed at the end
        class Test_File
        {
          private:
            std::filesystem::path mPath;

          public:
            explicit Test_File( const std::string& aName, const std::string& aText = "" )
                    : mPath( std::filesystem::temp_directory_path() / ( aName + "_" + std::to_string( par_rank() ) + ".xml" ) )
            {
                std::ofstream( mPath ) << aText;
            }

            ~Test_File()
            {
                std::filesystem::remove( mPath );
            }

            std::string
            path() const
            {
                return mPath.string();
            }

            std::string
            read() const
            {
                std::ostringstream tText;
                tText << std::ifstream( mPath ).rdbuf();
                return tText.str();
            }
        };
    }    // namespace

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Library_IO with an XML file alone", "[IOS],[Library_IO],[xml_input]" )
    {
        Test_File tFile( "ios_xml_input",
                "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
                "<ParameterLists>\n"
                "  <OPT>\n"
                "    <OPTIMIZATION_PROBLEMS><OptimizationProblem>\n"
                "      <is_optimization_problem>true</is_optimization_problem>\n"
                "      <objective>IQIEnergy / initial( IQIEnergy )</objective>\n"
                "      <constraints>IQIVolume &lt;= 0.5</constraints>\n"
                "    </OptimizationProblem></OPTIMIZATION_PROBLEMS>\n"
                "    <ALGORITHMS><Algorithms><algorithm>mma</algorithm><step_size>0.08</step_size></Algorithms></ALGORITHMS>\n"
                "  </OPT>\n"
                "  <HMR>\n"
                "    <GENERAL><General><number_of_elements_per_dimension>4, 2</number_of_elements_per_dimension></General></GENERAL>\n"
                "    <LAGRANGE_MESHES>\n"
                "      <LagrangeMeshes><order>1</order></LagrangeMeshes>\n"
                "      <LagrangeMeshes><order>2</order></LagrangeMeshes>\n"
                "    </LAGRANGE_MESHES>\n"
                "  </HMR>\n"
                "  <GEN>\n"
                "    <GEOMETRIES>\n"
                "      <!-- by name and by number -->\n"
                "      <Geometry><field_type>CIRCLE</field_type><radius>{0.1, 0.25, 0.5, hole_radius}</radius></Geometry>\n"
                "      <Geometry><field_type>14</field_type><file_path>part.obj</file_path><lattice_basis>bernstein</lattice_basis></Geometry>\n"
                "    </GEOMETRIES>\n"
                "    <PROPERTIES>\n"
                "      <Field><field_type>USER_DEFINED</field_type><variable_1>0.5</variable_1></Field>\n"
                "    </PROPERTIES>\n"
                "  </GEN>\n"
                "  <FEM>\n"
                "    <PROPERTIES><Property><property_name>PropSelect</property_name><function_parameters>1.0;0.0</function_parameters>"
                "<value_function>Func_Diagonal</value_function></Property></PROPERTIES>\n"
                "    <IWG><IWG><IWG_type>STRUC_LINEAR_BULK</IWG_type><load_area_IQI>IQILoadedArea</load_area_IQI>"
                "<leader_dof_dependencies>UX,UY | </leader_dof_dependencies></IWG></IWG>\n"
                "    <IQI><IQI><IQI_name>IQIEnergy</IQI_name></IQI><IQI><IQI_name>IQIVolume</IQI_name></IQI>"
                "<IQI><IQI_name>IQILoadedArea</IQI_name></IQI></IQI>\n"
                "  </FEM>\n"
                "  <SOL>\n"
                "    <LINEAR_ALGORITHMS><LinearAlgorithm><Solver_Implementation>AMESOS_IMPL</Solver_Implementation></LinearAlgorithm></LINEAR_ALGORITHMS>\n"
                "    <PRECONDITIONERS><Preconditioner><Preconditioner_Implementation>IFPACK</Preconditioner_Implementation>"
                "<Parameter name=\"fact: level-of-fill\">3</Parameter></Preconditioner></PRECONDITIONERS>\n"
                "  </SOL>\n"
                "</ParameterLists>\n" );

        Test_File           tReceipt( "ios_xml_input_receipt" );
        Library_IO_Standard tLibrary;
        tLibrary.load_parameter_list( tFile.path(), File_Type::XML_FILE );
        tLibrary.finalize( tReceipt.path() );

        SECTION( "Every parameter is read" )
        {
            Module_Parameter_Lists tOPT = tLibrary.get_parameters_for_module( Module_Type::OPT );
            REQUIRE( tOPT( OPT::ALGORITHMS ).size() == 1 );
            CHECK( tOPT( OPT::ALGORITHMS )( 0 ).get< std::string >( "algorithm" ) == "mma" );
            CHECK( tOPT( OPT::ALGORITHMS )( 0 ).get< real >( "step_size" ) == 0.08 );

            Module_Parameter_Lists tHMR = tLibrary.get_parameters_for_module( Module_Type::HMR );
            REQUIRE( tHMR( HMR::GENERAL ).size() == 1 );
            CHECK( tHMR( HMR::GENERAL )( 0 ).get< Vector< uint > >( "number_of_elements_per_dimension" ) == Vector< uint >( { 4, 2 } ) );
            REQUIRE( tHMR( HMR::LAGRANGE_MESHES ).size() == 2 );
            CHECK( tHMR( HMR::LAGRANGE_MESHES )( 1 ).get< uint >( "order" ) == 2 );

            Module_Parameter_Lists tGEN = tLibrary.get_parameters_for_module( Module_Type::GEN );
            REQUIRE( tGEN( GEN::GEOMETRIES ).size() == 2 );
            const Design_Variable& tRadius = tGEN( GEN::GEOMETRIES )( 0 ).get< Design_Variable >( "radius" );
            CHECK( tRadius.get_value() == 0.25 );
            CHECK( tRadius.get_name() == "hole_radius" );
            CHECK( tGEN( GEN::GEOMETRIES )( 1 ).get< std::string >( "geometry_type" ) == "surface_mesh" );
            CHECK( tGEN( GEN::GEOMETRIES )( 1 ).get< std::string >( "lattice_basis" ) == "bernstein" );
            REQUIRE( tGEN( GEN::PROPERTIES ).size() == 1 );
            CHECK( tGEN( GEN::PROPERTIES )( 0 ).get< Design_Variable >( "variable_1" ).get_value() == 0.5 );

            // FEM has mesh set names instead of phases, and the enum has the value of its name
            Module_Parameter_Lists tFEM = tLibrary.get_parameters_for_module( Module_Type::FEM );
            CHECK( tFEM.size() == 8 );
            REQUIRE( tFEM( FEM::IWG ).size() == 1 );
            CHECK( tFEM( FEM::IWG )( 0 ).get< uint >( "IWG_type" ) == static_cast< uint >( fem::IWG_Type::STRUC_LINEAR_BULK ) );

            Module_Parameter_Lists tSOL = tLibrary.get_parameters_for_module( Module_Type::SOL );
            REQUIRE( tSOL( SOL::LINEAR_ALGORITHMS ).size() == 1 );
            CHECK( tSOL( SOL::LINEAR_ALGORITHMS )( 0 ).exists( "Solver_Type" ) );
            REQUIRE( tSOL( SOL::PRECONDITIONERS ).size() == 1 );
            CHECK( tSOL( SOL::PRECONDITIONERS )( 0 ).get< sint >( "fact: level-of-fill" ) == 3 );

            // Modules that are not in the file are disabled
            CHECK( tLibrary.get_parameters_for_module( Module_Type::VIS ).size() == 0 );
        }

        SECTION( "Formulas become functions" )
        {
            // The area of a total load is a criterion as well, for its derivative
            const Vector< std::string > tCriteria = { "IQIEnergy", "IQIVolume", "IQILoadedArea" };
            CHECK( tLibrary.get_parameters_for_module( Module_Type::GEN )( GEN::GENERAL )( 0 ).get< Vector< std::string > >( "IQI_types" ) == tCriteria );

            const Vector< real > tADVs = { 0.25 };
            CHECK( tLibrary.load_functional< Callback >( "compute_objectives" )( tADVs, { 4.0, 0.4, 0.1 } )( 0 ) == Approx( 1.0 ) );
            CHECK( tLibrary.load_functional< Callback >( "compute_objectives" )( tADVs, { 2.0, 0.4, 0.1 } )( 0 ) == Approx( 0.5 ) );
            CHECK( tLibrary.load_functional< Callback >( "compute_constraints" )( tADVs, { 4.0, 0.4, 0.1 } )( 0 ) == Approx( -0.1 ) );
        }

        SECTION( "Built-in functions are found, others are not" )
        {
            Property_Function tFunction = tLibrary.load_function< Property_Function >( "Func_Diagonal" );
            REQUIRE( tFunction != nullptr );
            Matrix< DDRMat >           tMatrix;
            Vector< Matrix< DDRMat > > tParameters = { { { 1.0 }, { 0.0 } } };
            tFunction( tMatrix, tParameters, nullptr );
            REQUIRE( tMatrix.n_rows() == 2 );
            REQUIRE( tMatrix.n_cols() == 2 );
            CHECK( tMatrix( 0, 0 ) == 1.0 );
            CHECK( tMatrix( 0, 1 ) == 0.0 );
            CHECK( tMatrix( 1, 1 ) == 0.0 );

            CHECK_THROWS( tLibrary.load_function< Property_Function >( "Func_Of_The_User" ) );
        }

        SECTION( "The receipt gives the same parameters" )
        {
            Test_File           tSecondReceipt( "ios_xml_input_receipt_2" );
            Library_IO_Standard tSecondLibrary;
            tSecondLibrary.load_parameter_list( tReceipt.path(), File_Type::XML_FILE );
            tSecondLibrary.finalize( tSecondReceipt.path() );
            CHECK( tSecondReceipt.read() == tReceipt.read() );
            CHECK( tReceipt.read().find( "hole_radius" ) != std::string::npos );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Library_IO errors in an XML file", "[IOS],[Library_IO],[xml_input]" )
    {
        auto tLoad = []( const std::string& aModules ) {
            Test_File           tFile( "ios_xml_input_errors", "<?xml version=\"1.0\"?>\n<ParameterLists>" + aModules + "</ParameterLists>\n" );
            Library_IO_Standard tLibrary;
            tLibrary.load_parameter_list( tFile.path(), File_Type::XML_FILE );
            tLibrary.finalize( "" );
        };

        CHECK_NOTHROW( tLoad( "<HMR/>" ) );
        CHECK_NOTHROW( tLoad( "<GEN><GENERAL><General><IQI_types>IQIEnergy</IQI_types></General></GENERAL></GEN>"
                              "<FEM><IQI><IQI><IQI_name>IQIEnergy</IQI_name></IQI></IQI></FEM>" ) );
        for ( const std::string iModules : {
                      "<HMR/><HMR/>",
                      "<HMR><GENERAL/><GENERAL/></HMR>",
                      "<HMR><GENERAL><General><refinement_buffer>two</refinement_buffer></General></GENERAL></HMR>",
                      "<HMR><GENERAL><General><refinement_buffer>1</refinement_buffer><refinement_buffer>2</refinement_buffer></General></GENERAL></HMR>",
                      "<GEN><GEOMETRIES><Geometry><radius>1</radius></Geometry></GEOMETRIES></GEN>",
                      "<GEN><GEOMETRIES><Geometry><field_type>BALL</field_type></Geometry></GEOMETRIES></GEN>",
                      "<GEN><GEOMETRIES><Geometry><field_type>SPHERE</field_type><radius>-1</radius></Geometry></GEOMETRIES></GEN>",
                      "<GEN><GEOMETRIES><Geometry><field_type>SPHERE</field_type><radius>0.3, 0.2, 0.4</radius></Geometry></GEOMETRIES></GEN>",
                      "<GEN><GEOMETRIES><Geometry><field_type>SPHERE</field_type><radius>0.1, 0.5, 0.4</radius></Geometry></GEOMETRIES></GEN>",
                      "<GEN><GENERAL><General><IQI_types>IQIEnergi</IQI_types></General></GENERAL></GEN>"
                      "<FEM><IQI><IQI><IQI_name>IQIEnergy</IQI_name></IQI></IQI></FEM>",
                      "<FEM><IWG><IWG><IWG_type>NO_SUCH_TYPE</IWG_type></IWG></IWG></FEM>",
                      "<OPT><ALGORITHMS><Algorithms><algorithm>newton</algorithm></Algorithms></ALGORITHMS></OPT>",
                      "<SOL><LINEAR_ALGORITHMS><LinearAlgorithm/></LINEAR_ALGORITHMS></SOL>" } )
        {
            CAPTURE( iModules );
            CHECK_THROWS( tLoad( iModules ) );
        }
    }

    //------------------------------------------------------------------------------------------------------------------
}    // namespace moris
