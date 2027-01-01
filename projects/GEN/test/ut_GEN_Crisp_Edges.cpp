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
#include "cl_GEN_Level_Set_Geometry.hpp"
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
     * - the derivatives of the creases match finite differences, also if the faces are scaled to the same slope.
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

                    for ( real iSlopeRatio : { 1.0, 8.0, 0.25 } )
                    {
                        Crease_Field tCrease( aField, aField.get(), iFirstFace, iSecondFace, iSlopeRatio, 0.1, "crease" );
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
                            const real tEpsilon       = 1.0e-6;
                            real       tOriginal      = aADVManager.mADVs( iADV );
                            aADVManager.mADVs( iADV ) = tOriginal + tEpsilon;
                            real tPlus                = tCrease.get_field_value( 0, tPoint );
                            aADVManager.mADVs( iADV ) = tOriginal - tEpsilon;
                            real tMinus               = tCrease.get_field_value( 0, tPoint );
                            aADVManager.mADVs( iADV ) = tOriginal;
                            CHECK( tDerivatives( iADV ) == Approx( ( tPlus - tMinus ) / ( 2.0 * tEpsilon ) ).margin( 1.0e-6 ) );
                        }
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
            std::shared_ptr< Field > tNegative = std::make_shared< Scaled_Field >( tCylinder, tADVManager.create_adv( Design_Variable( -1.5, -1.0, -0.5 ) ), "negative" );
            std::shared_ptr< Field > tDrilled  = std::make_shared< Combined_Fields >( Vector< std::shared_ptr< Field > >{ tSphere, tNegative }, false, "drilled" );
            CHECK( tDrilled->get_num_faces() == tCylinder->get_num_faces() + 1 );
            check_faces_and_creases( tDrilled, tADVManager );

            // A blend has no sharp edges
            Combined_Fields tBlend( { tSphere, tNegative }, false, "blend", 0.1 );
            CHECK( tBlend.get_num_faces() == 1 );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Spatial gradient on a sharp edge", "[gen], [field], [crisp edges]" )
    {
        // Two sloped planes, solid below both. Every plane parameter is an ADV.
        ADV_Manager                        tADVManager( 0 );
        Vector< Vector< real > >           tNormals = { { 0.2, 1.0, 0.1 }, { -0.1, 0.3, 1.0 } };
        Vector< std::shared_ptr< Field > > tPlanes;
        for ( const auto& iNormal : tNormals )
        {
            tPlanes.push_back( create_test_field(
                    Field_Type::PLANE,
                    { { "center_x", 0.0 }, { "center_y", 0.0 }, { "center_z", 0.0 }, { "normal_x", iNormal( 0 ) }, { "normal_y", iNormal( 1 ) }, { "normal_z", iNormal( 2 ) } },
                    tADVManager ) );
        }
        auto                 tWedge = std::make_shared< Combined_Fields >( tPlanes, false, "wedge" );
        Level_Set_Parameters tParameters;
        tParameters.mUseAnalyticIntersection = true;
        Level_Set_Geometry tGeometry( tWedge, tParameters );

        // Direction of the edge
        const Vector< real >& tFirst     = tNormals( 0 );
        const Vector< real >& tSecond    = tNormals( 1 );
        Vector< real >        tDirection = {
            tFirst( 1 ) * tSecond( 2 ) - tFirst( 2 ) * tSecond( 1 ),
            tFirst( 2 ) * tSecond( 0 ) - tFirst( 0 ) * tSecond( 2 ),
            tFirst( 0 ) * tSecond( 1 ) - tFirst( 1 ) * tSecond( 0 )
        };

        for ( real iPosition : { -0.7, 0.0, 0.4 } )
        {
            // The derivative of a plane with respect to its center is the negative normal. On the edge, both derivatives have to belong
            // to the same plane, or the velocities of the vertices there are wrong.
            Matrix< DDRMat > tPoint         = { { iPosition * tDirection( 0 ), iPosition * tDirection( 1 ), iPosition * tDirection( 2 ) } };
            Matrix< DDRMat > tGradient      = tGeometry.get_dfield_dcoordinates_at_point( tPoint, 1.0e-6 );
            Matrix< DDRMat > tSensitivities = tGeometry.get_dfield_dadvs_at_point( tPoint );
            REQUIRE( tSensitivities.numel() == 6 );
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                CHECK( tGradient( iDimension ) == Approx( -tSensitivities( iDimension ) ).margin( 1.0e-8 ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Derivatives on the edge of a box", "[gen], [field], [crisp edges]" )
    {
        // Only the center can change, so the derivatives with respect to it are the negative gradient of the face
        ADV_Manager    tADVManager( 0 );
        Parameter_List tParameterList = prm::create_field_parameter_list( Field_Type::BOX );
        for ( const std::string iName : { "center_x", "center_y", "center_z" } )
        {
            tParameterList.set( iName, -0.05, 0.0, 0.05 );
        }
        tParameterList.set( "rotation", 0.4 );
        tParameterList.set( "size_x", 0.9 );
        tParameterList.set( "size_y", 0.7 );
        tParameterList.set( "size_z", 0.8 );
        Level_Set_Parameters tParameters;
        tParameters.mUseAnalyticIntersection = true;
        Level_Set_Geometry tGeometry( create_field( tParameterList, tADVManager ), tParameters );

        // On the edge between the local x and y faces, and a hair inside and outside of it, as with round-off
        for ( real iOffset : { -1.0e-13, 0.0, 1.0e-13 } )
        {
            const real       tX             = 0.45 + iOffset;
            const real       tY             = 0.35 + 0.7 * iOffset;
            Matrix< DDRMat > tPoint         = { { std::cos( 0.4 ) * tX - std::sin( 0.4 ) * tY, std::sin( 0.4 ) * tX + std::cos( 0.4 ) * tY, 0.1 } };
            Matrix< DDRMat > tGradient      = tGeometry.get_dfield_dcoordinates_at_point( tPoint, 1.0e-6 );
            Matrix< DDRMat > tSensitivities = tGeometry.get_dfield_dadvs_at_point( tPoint );
            Vector< sint >   tADVIDs        = tGeometry.get_determining_adv_ids_at_point( tPoint );
            REQUIRE( tSensitivities.numel() == tADVIDs.size() );

            Vector< real > tDerivatives( 3, 0.0 );
            for ( uint iSensitivity = 0; iSensitivity < tADVIDs.size(); iSensitivity++ )
            {
                if ( tADVIDs( iSensitivity ) >= 0 )
                {
                    tDerivatives( tADVIDs( iSensitivity ) ) += tSensitivities( iSensitivity );
                }
            }
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                CHECK( tGradient( iDimension ) == Approx( -tDerivatives( iDimension ) ).margin( 1.0e-8 ) );
            }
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
