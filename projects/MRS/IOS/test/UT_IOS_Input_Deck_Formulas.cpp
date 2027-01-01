/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_IOS_Input_Deck_Formulas.cpp
 *
 * Objectives and constraints that are given as text in the OPT parameters.
 */

#include <catch.hpp>

#include <cmath>
#include <map>
#include <string>

#include "cl_Input_Deck_Expressions.hpp"
#include "cl_Library_IO_Standard.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"

#ifndef IOS_DECK_FORMULA_FIXTURE_SO
#error "IOS_DECK_FORMULA_FIXTURE_SO must be defined by CMake (path to the fixture deck .so)"
#endif

namespace moris
{
    TEST_CASE( "Objectives and constraints as text", "[IOS],[deck_semantics],[expressions]" )
    {
        const std::map< std::string, uint > tIndices = { { "Energy", 0 }, { "Volume", 1 }, { "Void-Volume", 2 } };
        const Vector< real >                tFirst   = { 4.0, 0.5, 1.5 };
        const Vector< real >                tSecond  = { 2.0, 0.8, 1.2 };

        auto tEvaluate = [ & ]( const std::string& aText ) {
            return deck::read_expression( aText ).evaluate( tFirst, tIndices );
        };
        CHECK( tEvaluate( "1 + 2 * 3 - 4 / 2" ) == Approx( 5.0 ) );
        CHECK( tEvaluate( "-(1 - 2) * 2e-1" ) == Approx( 0.2 ) );
        CHECK( tEvaluate( "8 / 4 / 2 - 1 - 1" ) == Approx( -1.0 ) );
        CHECK( tEvaluate( "-2 ^ 2 + 2 ^ 3 ^ 2 / 2 ^ -1" ) == Approx( 1020.0 ) );
        CHECK( tEvaluate( "3 * Energy ^ ( 1 / 2 )" ) == Approx( 6.0 ) );
        CHECK( tEvaluate( "Volume / ( Volume + 'Void-Volume' )" ) == Approx( 0.25 ) );

        // The reference stays that of the first design, and has no derivative
        deck::Expression tScaled = deck::read_expression( "Energy / initial( Energy ) + 0.1 * Volume" );
        CHECK( tScaled.evaluate( tFirst, tIndices ) == Approx( 1.05 ) );
        CHECK( tScaled.evaluate( tSecond, tIndices ) == Approx( 0.58 ) );
        Vector< real > tGradient( 3, 0.0 );
        tScaled.accumulate_gradient( tSecond, tIndices, tGradient );
        CHECK( tGradient( 0 ) == Approx( 0.25 ) );
        CHECK( tGradient( 1 ) == Approx( 0.1 ) );
        CHECK( tGradient( 2 ) == Approx( 0.0 ) );

        // Derivative of a power, with a reference
        deck::Expression tPower = deck::read_expression( "( Energy / initial( Energy ) ) ^ 0.125 + 2 * Volume ^ 3" );
        CHECK( tPower.evaluate( tFirst, tIndices ) == Approx( 1.25 ) );
        tGradient = Vector< real >( 3, 0.0 );
        tPower.accumulate_gradient( tSecond, tIndices, tGradient );
        CHECK( tGradient( 0 ) == Approx( 0.125 * std::pow( 0.5, -0.875 ) / 4.0 ) );
        CHECK( tGradient( 1 ) == Approx( 6.0 * 0.8 * 0.8 ) );

        // An inequality is met if its value is not above zero
        const Vector< deck::Constraint > tConstraints = deck::read_constraints( "Volume == 0.5; Energy <= 3; 'Void-Volume' >= 1;" );
        REQUIRE( tConstraints.size() == 3 );
        CHECK( tConstraints( 0 ).mType == 0 );
        CHECK( tConstraints( 0 ).mExpression.evaluate( tFirst, tIndices ) == Approx( 0.0 ) );
        CHECK( tConstraints( 1 ).mType == 1 );
        CHECK( tConstraints( 1 ).mExpression.evaluate( tFirst, tIndices ) == Approx( 1.0 ) );
        CHECK( tConstraints( 2 ).mType == 1 );
        CHECK( tConstraints( 2 ).mExpression.evaluate( tFirst, tIndices ) == Approx( -0.5 ) );
        CHECK_FALSE( tConstraints( 1 ).mIsUpToOne );
        CHECK_FALSE( tConstraints( 2 ).mIsUpToOne );
        CHECK( deck::read_constraints( "Energy / 3 <= 1.0" )( 0 ).mIsUpToOne );
        CHECK_FALSE( deck::read_constraints( "Energy / 3 <= Volume" )( 0 ).mIsUpToOne );

        for ( const std::string iText : { "", "1 +", "( 1", "1 2", "Volume )", "log( Volume )", "'Volume", "2 ^", "2 ^ Volume" } )
        {
            CAPTURE( iText );
            CHECK_THROWS( deck::read_expression( iText ) );
        }
        CHECK_THROWS( deck::read_constraints( "Volume" ) );
        CHECK_THROWS( deck::read_constraints( "Volume < 1" ) );
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "An input deck with formulas", "[IOS],[Library_IO],[deck_semantics],[expressions]" )
    {
        typedef Matrix< DDRMat > Callback( const Vector< real >&, const Vector< real >& );

        Library_IO_Standard tLibrary;
        tLibrary.load_parameter_list( IOS_DECK_FORMULA_FIXTURE_SO, File_Type::SO_FILE );
        tLibrary.finalize( "" );

        // The area of a total load is a criterion as well, for its derivative
        const Vector< std::string > tCriteria = { "IQIEnergy", "IQIVolume", "IQILoadedArea" };
        CHECK( tLibrary.get_parameters_for_module( Module_Type::GEN )( GEN::GENERAL )( 0 ).get< Vector< std::string > >( "IQI_types" ) == tCriteria );

        const Vector< real > tADVs = { 0.25 };
        CHECK( tLibrary.load_functional< Callback >( "compute_objectives" )( tADVs, { 4.0, 0.4, 0.1 } )( 0 ) == Approx( 1.0 ) );
        CHECK( tLibrary.load_functional< Callback >( "compute_objectives" )( tADVs, { 2.0, 0.4, 0.1 } )( 0 ) == Approx( 0.5 ) );
        CHECK( tLibrary.load_functional< Callback >( "compute_constraints" )( tADVs, { 4.0, 0.4, 0.1 } )( 0 ) == Approx( -0.1 ) );
    }
}    // namespace moris
