/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Crisp_Edges.cpp
 *
 */

#include <cmath>
#include <random>
#include <string>

#include "catch.hpp"
#include "cl_GEN_ADV_Manager.hpp"
#include "cl_GEN_Combined_Fields.hpp"
#include "cl_GEN_Crease_Field.hpp"
#include "cl_GEN_Scaled_Field.hpp"
#include "cl_GEN_Surface_Mesh_Crease_Field.hpp"
#include "fn_GEN_create_field.hpp"
#include "fn_PRM_GEN_Parameters.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    /**
     * Creates a field from its parameters, with all ADVs active.
     */
    static std::shared_ptr< Field >
    create_test_field(
            Field_Type                                      aFieldType,
            const Vector< std::pair< std::string, real > >& aValues,
            ADV_Manager&                                    aADVManager )
    {
        Parameter_List tParameterList = prm::create_field_parameter_list( aFieldType );
        for ( const auto& iValue : aValues )
        {
            tParameterList.set( iValue.first, iValue.second - 0.05, iValue.second, iValue.second + 0.05 );
        }
        return create_field( tParameterList, aADVManager );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks the faces and creases of a field at random points in the cube from -1 to 1:
     * - the active face has the same sign as the field, and is not further away than the surface (the field can be the distance to an
     *   edge or corner, where the faces are closer),
     * - the derivatives of the creases match finite differences.
     */
    static void
    check_faces_and_creases(
            const std::shared_ptr< Field >& aField,
            ADV_Manager&                    aADVManager )
    {
        REQUIRE( aField->has_exact_derived_node_values() );
        uint tNumFaces = aField->get_num_faces();
        REQUIRE( tNumFaces > 1 );

        std::mt19937                           tGenerator( 7 );
        std::uniform_real_distribution< real > tDistribution( -1.0, 1.0 );
        uint                                   tNumChecked = 0;
        for ( uint iPoint = 0; iPoint < 50; iPoint++ )
        {
            Matrix< DDRMat > tPoint = { { tDistribution( tGenerator ), tDistribution( tGenerator ), tDistribution( tGenerator ) } };

            uint tActiveFace = aField->get_active_face( tPoint );
            REQUIRE( tActiveFace < tNumFaces );
            real tFaceValue  = aField->get_face_value( tActiveFace, tPoint );
            real tFieldValue = aField->get_field_value( 0, tPoint );
            CHECK( tFaceValue * tFieldValue > 0.0 );
            CHECK( std::abs( tFaceValue ) <= std::abs( tFieldValue ) + 1.0e-12 );

            for ( uint iFirstFace = 0; iFirstFace < tNumFaces; iFirstFace++ )
            {
                for ( uint iSecondFace = iFirstFace + 1; iSecondFace < tNumFaces; iSecondFace++ )
                {
                    if ( not aField->has_crease( iFirstFace, iSecondFace ) )
                    {
                        continue;
                    }

                    Crease_Field tCrease( aField, aField.get(), iFirstFace, iSecondFace, "crease" );
                    CHECK( tCrease.has_exact_derived_node_values() );
                    CHECK( tCrease.get_field_value( 0, tPoint ) == tCrease.get_field_value_at_point( tPoint ) );

                    // Sum up the derivatives for each ADV, since IDs can repeat
                    Matrix< DDRMat > tSensitivities = tCrease.get_dfield_dadvs( 0, tPoint );
                    Vector< sint >   tADVIDs        = tCrease.get_determining_adv_ids( 0, tPoint );
                    REQUIRE( tSensitivities.numel() == tADVIDs.size() );
                    Vector< real > tDerivatives( aADVManager.mADVs.size(), 0.0 );
                    for ( uint iSensitivity = 0; iSensitivity < tADVIDs.size(); iSensitivity++ )
                    {
                        tDerivatives( tADVIDs( iSensitivity ) ) += tSensitivities( iSensitivity );
                    }

                    // Compare with finite differences
                    for ( uint iADV = 0; iADV < aADVManager.mADVs.size(); iADV++ )
                    {
                        const real tEpsilon  = 1.0e-6;
                        real       tOriginal = aADVManager.mADVs( iADV );
                        aADVManager.mADVs( iADV ) = tOriginal + tEpsilon;
                        real tPlus                = tCrease.get_field_value( 0, tPoint );
                        aADVManager.mADVs( iADV ) = tOriginal - tEpsilon;
                        real tMinus               = tCrease.get_field_value( 0, tPoint );
                        aADVManager.mADVs( iADV ) = tOriginal;
                        CHECK( tDerivatives( iADV ) == Approx( ( tPlus - tMinus ) / ( 2.0 * tEpsilon ) ).margin( 1.0e-6 ) );
                    }
                    tNumChecked++;
                }
            }
        }
        CHECK( tNumChecked > 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Faces and creases of fields", "[gen], [field], [crisp edges]" )
    {
        ADV_Manager                              tADVManager( 0 );
        Vector< std::pair< std::string, real > > tPosition = { { "center_x", 0.1 }, { "center_y", -0.05 }, { "center_z", 0.02 }, { "axis_x", 0.3 }, { "axis_y", 0.2 }, { "axis_z", 1.0 } };
        auto                                     tWith     = [ &tPosition ]( const Vector< std::pair< std::string, real > >& aValues ) {
            Vector< std::pair< std::string, real > > tValues = tPosition;
            tValues.append( aValues );
            return tValues;
        };

        std::shared_ptr< Field > tCylinder = create_test_field( Field_Type::CYLINDER, tWith( { { "radius", 0.4 }, { "height", 0.9 } } ), tADVManager );
        SECTION( "Cylinder" )
        {
            check_faces_and_creases( tCylinder, tADVManager );
        }
        SECTION( "Cone" )
        {
            check_faces_and_creases( create_test_field( Field_Type::CONE, tWith( { { "radius", 0.6 }, { "height", 1.1 }, { "top_radius", 0.2 } } ), tADVManager ), tADVManager );
        }
        SECTION( "Box" )
        {
            check_faces_and_creases( create_test_field( Field_Type::BOX, tWith( { { "rotation", 0.4 }, { "size_x", 0.9 }, { "size_y", 0.7 }, { "size_z", 0.8 } } ), tADVManager ), tADVManager );
        }
        SECTION( "Combined and scaled fields" )
        {
            std::shared_ptr< Field > tSphere   = create_test_field( Field_Type::SPHERE, { { "center_x", 0.3 }, { "center_y", 0.3 }, { "center_z", 0.1 }, { "radius", 0.5 } }, tADVManager );
            std::shared_ptr< Field > tNegative = std::make_shared< Scaled_Field >( tCylinder, ADV( -1.0 ), "negative" );
            std::shared_ptr< Field > tDrilled  = std::make_shared< Combined_Fields >( Vector< std::shared_ptr< Field > >{ tSphere, tNegative }, false, "drilled" );
            CHECK( tDrilled->get_num_faces() == tCylinder->get_num_faces() + 1 );
            check_faces_and_creases( tDrilled, tADVManager );

            // A blend has no sharp edges
            Combined_Fields tBlend( { tSphere, tNegative }, false, "blend", 0.1 );
            CHECK( tBlend.get_num_faces() == 1 );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Crease of surface mesh edges", "[gen], [field], [crisp edges]" )
    {
        // Two edges of a horizontal face which turns by 90 degrees, with vertical faces below
        Vector< Sharp_Edge > tEdges = {
            { { 0.0, 0.0, 0.0 }, { 1.0, 0.0, 0.0 }, { 0.0, 0.0, 1.0 }, { 0.0, -1.0, 0.0 } },
            { { 1.0, 0.0, 0.0 }, { 1.0, 1.0, 0.0 }, { 0.0, 0.0, 1.0 }, { 1.0, 0.0, 0.0 } }
        };
        Surface_Mesh_Crease_Field tCrease( tEdges, "crease" );
        CHECK_FALSE( tCrease.has_advs() );

        // Zero on both edges, also at the vertex in between, and different signs next to them
        for ( real iPosition : { 0.0, 0.3, 0.999, 1.0 } )
        {
            CHECK( tCrease.get_field_value( 0, { { iPosition, 0.0, 0.0 } } ) == Approx( 0.0 ).margin( 1.0e-14 ) );
            CHECK( tCrease.get_field_value( 0, { { 1.0, iPosition, 0.0 } } ) == Approx( 0.0 ).margin( 1.0e-14 ) );
        }
        CHECK( tCrease.get_field_value( 0, { { 0.5, 0.1, 0.0 } } ) > 0.0 );
        CHECK( tCrease.get_field_value( 0, { { 0.5, 0.0, -0.1 } } ) < 0.0 );

        // Continuous where the closest edge changes
        for ( real iOffset : { 0.05, 0.2, 0.4 } )
        {
            real tFirst  = tCrease.get_field_value( 0, { { 1.0 - iOffset, iOffset + 1.0e-9, -0.1 } } );
            real tSecond = tCrease.get_field_value( 0, { { 1.0 - iOffset, iOffset - 1.0e-9, -0.1 } } );
            CHECK( tFirst == Approx( tSecond ).margin( 1.0e-7 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
