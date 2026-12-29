/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_CAD_Primitives.cpp
 *
 */

#include <cmath>
#include <random>
#include <string>

#include "catch.hpp"
#include "cl_GEN_ADV_Manager.hpp"
#include "cl_GEN_Field.hpp"
#include "fn_GEN_create_field.hpp"
#include "fn_PRM_GEN_Parameters.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    /**
     * A field together with the ADVs that define it.
     */
    struct Test_Field
    {
        ADV_Manager              mADVManager = ADV_Manager( 0 );
        std::shared_ptr< Field > mField;

        /**
         * Creates a field with all of its design variables active.
         *
         * @param aFieldType Type of field
         * @param aValues Values that differ from the defaults
         */
        Test_Field(
                Field_Type                                      aFieldType,
                const Vector< std::pair< std::string, real > >& aValues )
        {
            Parameter_List tParameterList = prm::create_field_parameter_list( aFieldType );
            for ( const auto& iValue : aValues )
            {
                // The lower bound of a dimension must be greater than zero
                bool tIsDimension = iValue.first == "radius" or iValue.first == "major_radius" or iValue.first == "minor_radius" or iValue.first.find( "size" ) == 0 or iValue.first == "height";
                tParameterList.set( iValue.first, tIsDimension ? 1.0e-6 : iValue.second - 10.0, iValue.second, iValue.second + 10.0 );
            }
            mField = create_field( tParameterList, mADVManager );
        }

        real value( const Matrix< DDRMat >& aCoordinates )
        {
            return mField->get_field_value( 0, aCoordinates );
        }

        real value( real aX, real aY, real aZ )
        {
            return this->value( Matrix< DDRMat >( { { aX, aY, aZ } } ) );
        }

        Matrix< DDRMat > gradient( const Matrix< DDRMat >& aCoordinates )
        {
            Matrix< DDRMat > tGradient( 1, 3 );
            mField->get_dfield_dcoordinates( 0, aCoordinates, tGradient );
            return tGradient;
        }
    };

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Compares a derivative against finite differences. Where the forward and backward differences disagree, the point is
     * next to a kink, and the derivative has to match the difference that does not cross it.
     *
     * @param aEvaluate Function that evaluates the field for a perturbation
     * @param aDerivative Derivative to check
     * @return If the point is next to a kink
     */
    template< typename Function >
    bool
    check_derivative(
            const Function& aEvaluate,
            real            aDerivative )
    {
        const real tEpsilon  = 1.0e-7;
        real       tCenter   = aEvaluate( 0.0 );
        real       tForward  = ( aEvaluate( tEpsilon ) - tCenter ) / tEpsilon;
        real       tBackward = ( tCenter - aEvaluate( -tEpsilon ) ) / tEpsilon;
        if ( std::abs( tForward - tBackward ) > 1.0e-3 )
        {
            CHECK( std::min( std::abs( aDerivative - tForward ), std::abs( aDerivative - tBackward ) ) < 1.0e-3 );
            return true;
        }
        CHECK( aDerivative == Approx( 0.5 * ( tForward + tBackward ) ).margin( 1.0e-6 ) );
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks a primitive at random points around its center: derivatives with respect to all variables and coordinates against
     * finite differences, and that the field is the exact distance to its own surface.
     *
     * @param aFieldType Type of field
     * @param aValues Values of all design variables, in the order of the field variables
     */
    static void
    check_primitive(
            Field_Type                                      aFieldType,
            const Vector< std::pair< std::string, real > >& aValues )
    {
        Test_Field tTest( aFieldType, aValues );
        uint       tNumVariables = aValues.size();
        REQUIRE( tTest.mADVManager.mADVs.size() == tNumVariables );

        std::mt19937                           tGenerator( 15 );
        std::uniform_real_distribution< real > tDistribution( -2.5, 2.5 );

        const uint tNumPoints = 500;
        uint       tNumKinks  = 0;
        uint       tNumInside = 0;
        for ( uint iPoint = 0; iPoint < tNumPoints; iPoint++ )
        {
            // Random point around the center
            Matrix< DDRMat > tCoordinates( 1, 3 );
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                tCoordinates( iDimension ) = aValues( iDimension ).second + tDistribution( tGenerator );
            }

            // Design variables. Their order in the ADV vector is the order in which the field was given its variables.
            Matrix< DDRMat > tSensitivities = tTest.mField->get_dfield_dadvs( 0, tCoordinates );
            REQUIRE( tSensitivities.numel() == tNumVariables );
            for ( uint iVariable = 0; iVariable < tNumVariables; iVariable++ )
            {
                INFO( "variable " << aValues( iVariable ).first << ", point " << iPoint );
                real tOriginal = tTest.mADVManager.mADVs( iVariable );
                REQUIRE( tOriginal == aValues( iVariable ).second );
                tNumKinks += check_derivative(
                        [ & ]( real aPerturbation ) {
                            tTest.mADVManager.mADVs( iVariable ) = tOriginal + aPerturbation;
                            real tValue                          = tTest.value( tCoordinates );
                            tTest.mADVManager.mADVs( iVariable ) = tOriginal;
                            return tValue;
                        },
                        tSensitivities( iVariable ) );
            }

            // Coordinates
            Matrix< DDRMat > tGradient = tTest.gradient( tCoordinates );
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                INFO( "coordinate " << iDimension << ", point " << iPoint );
                tNumKinks += check_derivative(
                        [ & ]( real aPerturbation ) {
                            Matrix< DDRMat > tPerturbed = tCoordinates;
                            tPerturbed( iDimension ) += aPerturbation;
                            return tTest.value( tPerturbed );
                        },
                        tGradient( iDimension ) );
            }

            // Moving by the distance against the gradient must end on the surface, and the gradient must have unit length
            real             tValue   = tTest.value( tCoordinates );
            Matrix< DDRMat > tClosest = tCoordinates;
            real             tLength  = 0.0;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                tClosest( iDimension ) -= tValue * tGradient( iDimension );
                tLength += tGradient( iDimension ) * tGradient( iDimension );
            }
            CHECK( tLength == Approx( 1.0 ) );
            CHECK( tTest.value( tClosest ) == Approx( 0.0 ).margin( 1.0e-10 ) );
            tNumInside += tValue < 0.0;
        }

        // Both sides must be sampled, and nearly all comparisons must be away from kinks
        CHECK( tNumInside > 10 );
        CHECK( tNumInside < tNumPoints - 10 );
        CHECK( tNumKinks < tNumPoints * ( tNumVariables + 3 ) / 100 );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks that a field and all of its derivatives are finite at a point where a derivative may be undefined.
     */
    static void
    check_finite(
            Test_Field& aTest,
            real        aX,
            real        aY,
            real        aZ )
    {
        INFO( "point " << aX << ", " << aY << ", " << aZ );
        Matrix< DDRMat > tCoordinates = { { aX, aY, aZ } };
        CHECK( std::isfinite( aTest.value( tCoordinates ) ) );
        Matrix< DDRMat > tSensitivities = aTest.mField->get_dfield_dadvs( 0, tCoordinates );
        for ( uint iVariable = 0; iVariable < tSensitivities.numel(); iVariable++ )
        {
            CHECK( std::isfinite( tSensitivities( iVariable ) ) );
        }
        Matrix< DDRMat > tGradient = aTest.gradient( tCoordinates );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            CHECK( std::isfinite( tGradient( iDimension ) ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Design variables for the center and a tilted axis that does not have unit length.
     */
    static Vector< std::pair< std::string, real > >
    tilted( const Vector< std::pair< std::string, real > >& aDimensions )
    {
        Vector< std::pair< std::string, real > > tValues = {
            { "center_x", 0.3 }, { "center_y", -0.2 }, { "center_z", 0.5 }, { "axis_x", 0.6 }, { "axis_y", -1.1 }, { "axis_z", 0.7 }
        };
        for ( const auto& iDimension : aDimensions )
        {
            tValues.push_back( iDimension );
        }
        return tValues;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "CAD primitive derivatives", "[gen], [field], [cad primitives]" )
    {
        SECTION( "Box" )
        {
            check_primitive( Field_Type::BOX, tilted( { { "rotation", 0.4 }, { "size_x", 1.5 }, { "size_y", 2.0 }, { "size_z", 2.5 } } ) );
        }
        SECTION( "Box with an axis close to negative z" )
        {
            check_primitive( Field_Type::BOX,
                    { { "center_x", 0.0 }, { "center_y", 0.0 }, { "center_z", 0.0 }, { "axis_x", 0.1 }, { "axis_y", 0.05 }, { "axis_z", -1.0 },    //
                            { "rotation", -2.0 },
                            { "size_x", 1.5 },
                            { "size_y", 2.0 },
                            { "size_z", 2.5 } } );
        }
        SECTION( "Cylinder" )
        {
            check_primitive( Field_Type::CYLINDER, tilted( { { "radius", 1.2 }, { "height", 2.0 } } ) );
        }
        SECTION( "Capsule" )
        {
            check_primitive( Field_Type::CAPSULE, tilted( { { "radius", 0.8 }, { "height", 3.0 } } ) );
        }
        SECTION( "Pointed cone" )
        {
            // The top radius is close to zero, because finite differences need room for a smaller radius
            check_primitive( Field_Type::CONE, tilted( { { "radius", 1.5 }, { "height", 3.0 }, { "top_radius", 1.0e-3 } } ) );
        }
        SECTION( "Truncated cone that widens along the axis" )
        {
            check_primitive( Field_Type::CONE, tilted( { { "radius", 0.6 }, { "height", 2.0 }, { "top_radius", 1.6 } } ) );
        }
        SECTION( "Torus" )
        {
            check_primitive( Field_Type::TORUS, tilted( { { "major_radius", 1.5 }, { "minor_radius", 0.6 } } ) );
        }
        SECTION( "Strut" )
        {
            check_primitive( Field_Type::STRUT,
                    { { "start_x", 0.3 }, { "start_y", -0.2 }, { "start_z", 0.5 }, { "end_x", 1.4 }, { "end_y", -1.0 }, { "end_z", 1.9 }, { "radius", 0.8 } } );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "CAD primitive values", "[gen], [field], [cad primitives]" )
    {
        SECTION( "Box" )
        {
            // Local z along global x, so that local x is along negative global z
            Test_Field tBox( Field_Type::BOX, { { "axis_x", 2.0 }, { "axis_z", 0.0 }, { "size_x", 2.0 }, { "size_y", 4.0 }, { "size_z", 6.0 } } );
            CHECK( tBox.value( 0.0, 0.0, 0.0 ) == Approx( -1.0 ) );
            CHECK( tBox.value( 5.0, 0.0, 0.0 ) == Approx( 2.0 ) );
            CHECK( tBox.value( 0.0, 5.0, 0.0 ) == Approx( 3.0 ) );
            CHECK( tBox.value( 0.0, 0.0, 5.0 ) == Approx( 4.0 ) );
            CHECK( tBox.value( 6.0, 6.0, 1.0 ) == Approx( 5.0 ) );

            // A quarter turn swaps the local x and y edges
            Test_Field tTurned( Field_Type::BOX, { { "rotation", std::acos( 0.0 ) }, { "size_x", 2.0 }, { "size_y", 4.0 }, { "size_z", 6.0 } } );
            CHECK( tTurned.value( 5.0, 0.0, 0.0 ) == Approx( 3.0 ) );
            CHECK( tTurned.value( 0.0, 5.0, 0.0 ) == Approx( 4.0 ) );

            // The box is symmetric, so pointing the axis along negative z does not change it
            Test_Field tDown( Field_Type::BOX, { { "axis_z", -1.0 }, { "size_x", 2.0 }, { "size_y", 4.0 }, { "size_z", 6.0 } } );
            CHECK( tDown.value( 5.0, 0.0, 0.0 ) == Approx( 4.0 ) );
            CHECK( tDown.value( 0.0, 5.0, 0.0 ) == Approx( 3.0 ) );
            CHECK( tDown.value( 0.0, 0.0, 5.0 ) == Approx( 2.0 ) );
        }
        SECTION( "Cylinder" )
        {
            Test_Field tCylinder( Field_Type::CYLINDER, { { "center_z", 1.0 }, { "radius", 2.0 }, { "height", 6.0 } } );
            CHECK( tCylinder.value( 0.0, 0.0, 1.0 ) == Approx( -2.0 ) );
            CHECK( tCylinder.value( 0.0, 0.0, 3.5 ) == Approx( -0.5 ) );
            CHECK( tCylinder.value( 2.0, 0.0, 4.0 ) == Approx( 0.0 ).margin( 1.0e-12 ) );
            CHECK( tCylinder.value( 0.0, 5.0, 8.0 ) == Approx( 5.0 ) );
        }
        SECTION( "Capsule" )
        {
            // The height includes both round ends
            Test_Field tCapsule( Field_Type::CAPSULE, { { "radius", 1.0 }, { "height", 6.0 } } );
            CHECK( tCapsule.value( 0.0, 0.0, 3.0 ) == Approx( 0.0 ).margin( 1.0e-12 ) );
            CHECK( tCapsule.value( 0.0, 0.0, -4.0 ) == Approx( 1.0 ) );
            CHECK( tCapsule.value( 3.0, 0.0, 6.0 ) == Approx( 4.0 ) );
            CHECK( tCapsule.value( 1.5, 0.0, 1.0 ) == Approx( 0.5 ) );
        }
        SECTION( "Cone" )
        {
            // The axis points from the base to the tip
            Test_Field tCone( Field_Type::CONE, { { "radius", 3.0 }, { "height", 4.0 }, { "top_radius", 0.0 } } );
            CHECK( tCone.value( 0.0, 0.0, 2.0 ) == Approx( 0.0 ).margin( 1.0e-12 ) );
            CHECK( tCone.value( 0.0, 0.0, 5.0 ) == Approx( 3.0 ) );
            CHECK( tCone.value( 0.0, 0.0, -3.0 ) == Approx( 1.0 ) );
            CHECK( tCone.value( 6.0, 0.0, -6.0 ) == Approx( 5.0 ) );
            CHECK( tCone.value( 5.5, 0.0, 3.0 ) == Approx( 5.0 ) );
        }
        SECTION( "Strut is a capsule between two points" )
        {
            // The center line runs from (1,0,0) to (1,4,0), so the solid reaches from y=-1 to y=5
            Test_Field tStrut( Field_Type::STRUT, { { "start_x", 1.0 }, { "end_x", 1.0 }, { "end_y", 4.0 }, { "end_z", 0.0 }, { "radius", 1.0 } } );
            CHECK( tStrut.value( 1.0, 2.0, 0.0 ) == Approx( -1.0 ) );
            CHECK( tStrut.value( 1.0, 5.0, 0.0 ) == Approx( 0.0 ).margin( 1.0e-12 ) );
            CHECK( tStrut.value( 1.0, 1.0, 3.0 ) == Approx( 2.0 ) );
            CHECK( tStrut.value( 4.0, 8.0, 0.0 ) == Approx( 4.0 ) );

            // Without a length, a sphere is left
            Test_Field tSphere( Field_Type::STRUT, { { "end_z", 0.0 }, { "radius", 1.0 } } );
            CHECK( tSphere.value( 0.0, 3.0, 4.0 ) == Approx( 4.0 ) );
            check_finite( tSphere, 0.0, 0.0, 0.0 );
        }
        SECTION( "Cone with equal radii is a cylinder" )
        {
            Test_Field                             tCone( Field_Type::CONE, { { "radius", 0.9 }, { "height", 1.7 }, { "top_radius", 0.9 } } );
            Test_Field                             tCylinder( Field_Type::CYLINDER, { { "radius", 0.9 }, { "height", 1.7 } } );
            std::mt19937                           tGenerator( 7 );
            std::uniform_real_distribution< real > tDistribution( -2.0, 2.0 );
            for ( uint iPoint = 0; iPoint < 200; iPoint++ )
            {
                Matrix< DDRMat > tCoordinates = { { tDistribution( tGenerator ), tDistribution( tGenerator ), tDistribution( tGenerator ) } };
                CHECK( tCone.value( tCoordinates ) == Approx( tCylinder.value( tCoordinates ) ).margin( 1.0e-12 ) );
            }
        }
        SECTION( "Torus" )
        {
            Test_Field tTorus( Field_Type::TORUS, { { "major_radius", 3.0 }, { "minor_radius", 1.0 } } );
            CHECK( tTorus.value( 0.0, 0.0, 0.0 ) == Approx( 2.0 ) );
            CHECK( tTorus.value( 0.0, 3.0, 0.0 ) == Approx( -1.0 ) );
            CHECK( tTorus.value( 6.0, 0.0, 4.0 ) == Approx( 4.0 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "CAD primitives where derivatives are undefined", "[gen], [field], [cad primitives]" )
    {
        SECTION( "Centers, axes, edges, and tips" )
        {
            Test_Field tBox( Field_Type::BOX, { { "size_x", 2.0 }, { "size_y", 2.0 }, { "size_z", 2.0 } } );
            check_finite( tBox, 0.0, 0.0, 0.0 );
            check_finite( tBox, 1.0, 1.0, 0.0 );
            check_finite( tBox, 1.0, 1.0, 1.0 );

            Test_Field tBoxDown( Field_Type::BOX, { { "axis_z", -1.0 }, { "size_x", 2.0 }, { "size_y", 3.0 }, { "size_z", 2.0 } } );
            check_finite( tBoxDown, 0.3, 0.2, 5.0 );
            check_finite( tBoxDown, 2.0, 2.0, 2.0 );

            for ( Field_Type iFieldType : { Field_Type::CYLINDER, Field_Type::CAPSULE, Field_Type::CONE } )
            {
                Test_Field tSolid( iFieldType, { { "radius", 1.0 }, { "height", 4.0 } } );
                check_finite( tSolid, 0.0, 0.0, 0.0 );     // center
                check_finite( tSolid, 0.0, 0.0, 1.0 );     // on the axis, end sphere center of the capsule
                check_finite( tSolid, 0.0, 0.0, 2.0 );     // end of the axis, tip of the cone
                check_finite( tSolid, 0.0, 0.0, 3.0 );     // beyond the end
                check_finite( tSolid, 1.0, 0.0, -2.0 );    // rim of the base
                check_finite( tSolid, 1.0, 0.0, 2.0 );     // rim of the top
            }

            Test_Field tTorus( Field_Type::TORUS, { { "major_radius", 1.0 }, { "minor_radius", 0.25 } } );
            check_finite( tTorus, 0.0, 0.0, 0.0 );
            check_finite( tTorus, 1.0, 0.0, 0.0 );
        }
        SECTION( "A rim still responds to its dimensions" )
        {
            Test_Field       tCylinder( Field_Type::CYLINDER, { { "center_x", 0.0 }, { "radius", 1.0 }, { "height", 2.0 } } );
            Matrix< DDRMat > tSensitivities = tCylinder.mField->get_dfield_dadvs( 0, { { 1.0, 0.0, 1.0 } } );
            CHECK( tSensitivities( 6 ) + 2.0 * tSensitivities( 7 ) == Approx( -1.0 ) );
        }
        SECTION( "A capsule shorter than its two ends is a sphere" )
        {
            Test_Field tCapsule( Field_Type::CAPSULE, { { "radius", 1.0 }, { "height", 2.0 } } );
            tCapsule.mADVManager.mADVs( 1 ) = 1.5;
            CHECK( tCapsule.value( 0.0, 0.0, 3.0 ) == Approx( 2.0 ) );
            Matrix< DDRMat > tSensitivities = tCapsule.mField->get_dfield_dadvs( 0, { { 0.0, 0.0, 3.0 } } );
            CHECK( tSensitivities( 6 ) == Approx( -1.0 ) );
            CHECK( tSensitivities( 7 ) == Approx( 0.0 ) );
        }
        SECTION( "Invalid dimensions and axes are rejected" )
        {
            REQUIRE_THROWS( Test_Field( Field_Type::BOX, { { "size_x", 0.0 } } ) );
            REQUIRE_THROWS( Test_Field( Field_Type::CYLINDER, { { "axis_z", 0.0 } } ) );
            REQUIRE_THROWS( Test_Field( Field_Type::CAPSULE, { { "radius", 1.0 }, { "height", 1.0 } } ) );
            REQUIRE_THROWS( Test_Field( Field_Type::CONE, { { "radius", 0.0 } } ) );
            REQUIRE_THROWS( Test_Field( Field_Type::TORUS, { { "minor_radius", 0.0 } } ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "CAD primitive copies for field arrays", "[gen], [field], [cad primitives]" )
    {
        for ( Field_Type iFieldType : { Field_Type::BOX, Field_Type::CYLINDER, Field_Type::CAPSULE, Field_Type::CONE, Field_Type::TORUS } )
        {
            ADV_Manager              tADVManager( 0 );
            std::shared_ptr< Field > tField = create_field( prm::create_field_parameter_list( iFieldType ), tADVManager );
            std::shared_ptr< Field > tCopy  = tField->copy( { 0, 1, 2 }, { 4.0, 5.0, 6.0 } );
            REQUIRE( tCopy != nullptr );
            CHECK( tField->get_number_of_reference_coordinates() == 3 );
            CHECK( tCopy->get_field_value( 0, { { 4.3, 5.2, 6.1 } } ) == Approx( tField->get_field_value( 0, { { 0.3, 0.2, 0.1 } } ) ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Constant field parameters", "[gen], [field], [constant]" )
    {
        // A constant field must not take the parameters of a line
        Parameter_List tParameterList = prm::create_field_parameter_list( Field_Type::CONSTANT );
        CHECK( tParameterList.exists( "constant" ) );
        CHECK_FALSE( tParameterList.exists( "center_x" ) );
        CHECK_FALSE( tParameterList.exists( "normal_x" ) );
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
