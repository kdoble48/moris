/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Combined_Fields.cpp
 *
 */

#include <algorithm>
#include <cmath>
#include <memory>
#include <random>

#include "catch.hpp"
#include "cl_GEN_ADV_Manager.hpp"
#include "cl_GEN_Circle.hpp"
#include "cl_GEN_Combined_Fields.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "cl_GEN_Line.hpp"
#include "cl_GEN_Scaled_Field.hpp"
#include "fn_GEN_create_field.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "fn_PRM_GEN_Parameters.hpp"
#include "fn_eye.hpp"

#include "cl_SOL_Dist_Map.hpp"
#include "cl_SOL_Matrix_Vector_Factory.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    /**
     * Three circles which overlap around the origin. The first two share the ADV for the x-coordinate of their centers,
     * and the radius of the last one is a constant.
     */
    static Vector< std::shared_ptr< Field > > create_overlapping_circles( Vector< real >& aADVs )
    {
        return {
            std::make_shared< Circle >( ADV( aADVs, 0 ), ADV( aADVs, 1 ), ADV( aADVs, 2 ), "Circle 1" ),
            std::make_shared< Circle >( ADV( aADVs, 0 ), ADV( aADVs, 3 ), ADV( aADVs, 4 ), "Circle 2" ),
            std::make_shared< Circle >( ADV( aADVs, 5 ), ADV( aADVs, 6 ), ADV( 0.9 ), "Circle 3" )
        };
    }

    //--------------------------------------------------------------------------------------------------------------

    static Vector< real > get_circle_advs()
    {
        return { -0.4, 0.5, 1.0, -0.6, 1.1, 0.7, 0.1 };
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Adds up joined sensitivities by ADV ID, the same way as they are assembled for an optimization problem.
     */
    static Vector< real > assemble_sensitivities(
            Field&                  aField,
            const Matrix< DDRMat >& aCoordinates,
            uint                    aNumberOfADVs )
    {
        const Matrix< DDRMat > tSensitivities = aField.get_dfield_dadvs( 0, aCoordinates );
        const Vector< sint >   tADVIDs        = aField.get_determining_adv_ids( 0, aCoordinates );
        REQUIRE( tSensitivities.numel() == tADVIDs.size() );

        Vector< real > tAssembled( aNumberOfADVs, 0.0 );
        for ( uint iSensitivity = 0; iSensitivity < tADVIDs.size(); iSensitivity++ )
        {
            if ( tADVIDs( iSensitivity ) >= 0 )
            {
                tAssembled( tADVIDs( iSensitivity ) ) += tSensitivities( iSensitivity );
            }
        }
        return tAssembled;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks ADV and coordinate derivatives against central finite differences.
     */
    static void check_derivatives(
            Field&                  aField,
            Vector< real >&         aADVs,
            const Matrix< DDRMat >& aCoordinates )
    {
        const real tStep = 1e-6;

        // ADVs
        Vector< real > tSensitivities = assemble_sensitivities( aField, aCoordinates, aADVs.size() );
        for ( uint iADV = 0; iADV < aADVs.size(); iADV++ )
        {
            real tOriginal = aADVs( iADV );
            aADVs( iADV )  = tOriginal + tStep;
            real tPlus     = aField.get_field_value( 0, aCoordinates );
            aADVs( iADV )  = tOriginal - tStep;
            real tMinus    = aField.get_field_value( 0, aCoordinates );
            aADVs( iADV )  = tOriginal;
            CHECK( tSensitivities( iADV ) == Approx( ( tPlus - tMinus ) / ( 2.0 * tStep ) ).margin( 1e-5 ) );
        }

        // Coordinates
        Matrix< DDRMat > tCoordinateSensitivities( 1, 2 );
        aField.get_dfield_dcoordinates( 0, aCoordinates, tCoordinateSensitivities );
        for ( uint iDimension = 0; iDimension < 2; iDimension++ )
        {
            Matrix< DDRMat > tCoordinates = aCoordinates;
            tCoordinates( iDimension ) += tStep;
            real tPlus = aField.get_field_value( 0, tCoordinates );
            tCoordinates( iDimension ) -= 2.0 * tStep;
            real tMinus = aField.get_field_value( 0, tCoordinates );
            CHECK( tCoordinateSensitivities( iDimension ) == Approx( ( tPlus - tMinus ) / ( 2.0 * tStep ) ).margin( 1e-5 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Without Blend", "[gen], [field], [combined field], [combined field blend]" )
    {
        Vector< real >                     tADVs    = get_circle_advs();
        Vector< std::shared_ptr< Field > > tCircles = create_overlapping_circles( tADVs );

        std::default_random_engine             tEngine( 1 );
        std::uniform_real_distribution< real > tUniform( -2.0, 2.0 );

        for ( bool tUseMinimum : { true, false } )
        {
            Combined_Fields tDefault( tCircles, tUseMinimum );
            Combined_Fields tZeroRadius( tCircles, tUseMinimum, "", 0.0 );

            for ( uint iPoint = 0; iPoint < 200; iPoint++ )
            {
                Matrix< DDRMat > tCoordinates = { { tUniform( tEngine ), tUniform( tEngine ) } };

                // Find the determining circle
                uint tExpectedIndex = 0;
                for ( uint iCircle = 1; iCircle < tCircles.size(); iCircle++ )
                {
                    real tValue   = tCircles( iCircle )->get_field_value( 0, tCoordinates );
                    real tCurrent = tCircles( tExpectedIndex )->get_field_value( 0, tCoordinates );
                    if ( tUseMinimum ? tValue < tCurrent : tValue > tCurrent )
                    {
                        tExpectedIndex = iCircle;
                    }
                }
                Field& tExpected = *tCircles( tExpectedIndex );

                // These must match exactly, not approximately
                for ( Combined_Fields* iField : { &tDefault, &tZeroRadius } )
                {
                    CHECK( iField->get_field_value( 0, tCoordinates ) == tExpected.get_field_value( 0, tCoordinates ) );
                    CHECK( iField->get_determining_adv_ids( 0, tCoordinates ).data() == tExpected.get_determining_adv_ids( 0, tCoordinates ).data() );

                    // Same matrix, not just the same values
                    CHECK( &iField->get_dfield_dadvs( 0, tCoordinates ) == &tExpected.get_dfield_dadvs( 0, tCoordinates ) );
                }
            }
        }

        // The first field wins a tie
        Combined_Fields tTie( { tCircles( 1 ), tCircles( 0 ), tCircles( 1 ) } );
        CHECK( &tTie.get_dfield_dadvs( 0, { { -0.4, -0.6 } } ) == &tCircles( 1 )->get_dfield_dadvs( 0, { { -0.4, -0.6 } } ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Blend Values", "[gen], [field], [combined field], [combined field blend]" )
    {
        // Two perpendicular faces, with solids at x < 0 and y < 0
        const real               tRadius = 0.4;
        std::shared_ptr< Field > tFaceX  = std::make_shared< Line >( ADV( 0.0 ), ADV( 0.0 ), ADV( 1.0 ), ADV( 0.0 ), "Face x" );
        std::shared_ptr< Field > tFaceY  = std::make_shared< Line >( ADV( 0.0 ), ADV( 0.0 ), ADV( 0.0 ), ADV( 1.0 ), "Face y" );

        Combined_Fields tUnion( { tFaceX, tFaceY }, true, "", tRadius );
        Combined_Fields tIntersection( { tFaceX, tFaceY }, false, "", tRadius );

        // The largest change is a quarter of the radius, a union gains material and an intersection loses it
        CHECK( tUnion.get_field_value( 0, { { 0.0, 0.0 } } ) == Approx( -tRadius / 4.0 ) );
        CHECK( tIntersection.get_field_value( 0, { { 0.0, 0.0 } } ) == Approx( tRadius / 4.0 ) );

        // The fillet touches the faces at one radius from the corner, just like an arc with this radius
        CHECK( tUnion.get_field_value( 0, { { 0.0, tRadius } } ) == 0.0 );
        CHECK( tUnion.get_field_value( 0, { { 0.0, 0.99 * tRadius } } ) < 0.0 );
        CHECK( tIntersection.get_field_value( 0, { { 0.0, -tRadius } } ) == 0.0 );
        CHECK( tIntersection.get_field_value( 0, { { 0.0, -0.99 * tRadius } } ) > 0.0 );

        // The middle of the fillet is a quarter of the radius from both faces
        CHECK( tUnion.get_field_value( 0, { { tRadius / 4.0, tRadius / 4.0 } } ) == Approx( 0.0 ).margin( 1e-14 ) );

        // The radius of curvature in the middle is r / sqrt( 2 ), found from the sagitta of a short chord
        const real tHalfChord = 1e-3 * tRadius;
        const real tDistance  = tUnion.get_field_value( 0, { { tRadius / 4.0 + tHalfChord / sqrt( 2.0 ), tRadius / 4.0 - tHalfChord / sqrt( 2.0 ) } } ) * sqrt( 2.0 );
        CHECK( tHalfChord * tHalfChord / ( 2.0 * std::abs( tDistance ) ) == Approx( tRadius / sqrt( 2.0 ) ) );

        // Away from the corner nothing changes
        CHECK( tUnion.get_field_value( 0, { { 0.1, 0.6 } } ) == tFaceX->get_field_value( 0, { { 0.1, 0.6 } } ) );
        CHECK( tIntersection.get_field_value( 0, { { 0.1, 0.6 } } ) == tFaceY->get_field_value( 0, { { 0.1, 0.6 } } ) );

        // Equal fields change by r / 2 * ( 1 - 1 / n )
        Combined_Fields tThreeEqual( { tFaceX, tFaceX, tFaceX }, true, "", tRadius );
        CHECK( tThreeEqual.get_field_value( 0, { { 1.0, 0.0 } } ) == Approx( 1.0 - tRadius / 3.0 ) );

        // Single field is not changed
        Combined_Fields tSingle( { tFaceX }, true, "", tRadius );
        CHECK( tSingle.get_field_value( 0, { { 0.3, 0.0 } } ) == tFaceX->get_field_value( 0, { { 0.3, 0.0 } } ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Blend Derivatives", "[gen], [field], [combined field], [combined field blend]" )
    {
        Vector< real >                     tADVs    = get_circle_advs();
        Vector< std::shared_ptr< Field > > tCircles = create_overlapping_circles( tADVs );

        std::default_random_engine             tEngine( 2 );
        std::uniform_real_distribution< real > tUniform( -2.0, 2.0 );

        // Count how many fields contribute, to make sure that all cases are tested
        Vector< uint > tContributionCount( 4, 0 );

        for ( bool tUseMinimum : { true, false } )
        {
            Combined_Fields tBlend( tCircles, tUseMinimum, "", 0.5 );

            // Random points
            for ( uint iPoint = 0; iPoint < 200; iPoint++ )
            {
                Matrix< DDRMat > tCoordinates = { { tUniform( tEngine ), tUniform( tEngine ) } };
                check_derivatives( tBlend, tADVs, tCoordinates );
                tContributionCount( tBlend.get_determining_adv_ids( 0, tCoordinates ).size() / 3 )++;
            }

            // Walk across the seams between circles 1 and 2, along the line x = -1
            real tPreviousDerivative = 0.0;
            for ( uint iStep = 0; iStep <= 400; iStep++ )
            {
                Matrix< DDRMat > tCoordinates = { { -1.0, -1.0 + iStep * 0.005 } };
                check_derivatives( tBlend, tADVs, tCoordinates );

                // Derivative with respect to the radius of circle 1 has no jump
                real tDerivative = assemble_sensitivities( tBlend, tCoordinates, tADVs.size() )( 2 );
                if ( iStep > 0 )
                {
                    CHECK( std::abs( tDerivative - tPreviousDerivative ) < 0.05 );
                }
                tPreviousDerivative = tDerivative;
            }
        }
        CHECK( tContributionCount( 1 ) > 0 );
        CHECK( tContributionCount( 2 ) > 0 );
        CHECK( tContributionCount( 3 ) > 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Blend Order", "[gen], [field], [combined field], [combined field blend]" )
    {
        Vector< real >                     tADVs    = get_circle_advs();
        Vector< std::shared_ptr< Field > > tCircles = create_overlapping_circles( tADVs );

        std::default_random_engine             tEngine( 3 );
        std::uniform_real_distribution< real > tUniform( -2.0, 2.0 );

        for ( bool tUseMinimum : { true, false } )
        {
            Combined_Fields tReference( tCircles, tUseMinimum, "", 0.8 );

            // Evaluation at an arbitrary point, which is used for analytic intersections, has to be the same
            Matrix< DDRMat > tPoint = { { -0.4, 0.0 } };
            CHECK( tReference.get_field_value_at_point( tPoint ) == tReference.get_field_value( 0, tPoint ) );

            Vector< uint > tOrder = { 0, 1, 2 };
            while ( std::next_permutation( tOrder.begin(), tOrder.end() ) )
            {
                Combined_Fields tPermuted( { tCircles( tOrder( 0 ) ), tCircles( tOrder( 1 ) ), tCircles( tOrder( 2 ) ) }, tUseMinimum, "", 0.8 );

                for ( uint iPoint = 0; iPoint < 100; iPoint++ )
                {
                    Matrix< DDRMat > tCoordinates = { { tUniform( tEngine ), tUniform( tEngine ) } };

                    // Values are identical, even for round-off
                    CHECK( tPermuted.get_field_value( 0, tCoordinates ) == tReference.get_field_value( 0, tCoordinates ) );

                    // Sensitivities are identical up to the order in which they are added up
                    Vector< real > tPermutedSensitivities  = assemble_sensitivities( tPermuted, tCoordinates, tADVs.size() );
                    Vector< real > tReferenceSensitivities = assemble_sensitivities( tReference, tCoordinates, tADVs.size() );
                    for ( uint iADV = 0; iADV < tADVs.size(); iADV++ )
                    {
                        CHECK( tPermutedSensitivities( iADV ) == Approx( tReferenceSensitivities( iADV ) ).margin( 1e-14 ) );
                    }
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Blend Nested", "[gen], [field], [combined field], [combined field blend]" )
    {
        // Circle 1 joined with circle 2, minus circle 3, with a blend at both joints
        Vector< real >                     tADVs       = get_circle_advs();
        Vector< std::shared_ptr< Field > > tCircles    = create_overlapping_circles( tADVs );
        auto                               tUnion      = std::make_shared< Combined_Fields >( Vector< std::shared_ptr< Field > >( { tCircles( 0 ), tCircles( 1 ) } ), true, "", 0.3 );
        auto                               tComplement = std::make_shared< Scaled_Field >( tCircles( 2 ), ADV( -1.0 ), "" );
        Combined_Fields                    tDifference( { tUnion, tComplement }, false, "", 0.5 );
        CHECK( tDifference.has_advs() );

        std::default_random_engine             tEngine( 4 );
        std::uniform_real_distribution< real > tUniform( -1.5, 1.5 );
        for ( uint iPoint = 0; iPoint < 200; iPoint++ )
        {
            check_derivatives( tDifference, tADVs, { { tUniform( tEngine ), tUniform( tEngine ) } } );
        }

        // Has ADVs only if one of its fields does
        Combined_Fields tConstant( { std::make_shared< Circle >( ADV( 0.0 ), ADV( 0.0 ), ADV( 1.0 ) ) } );
        CHECK_FALSE( tConstant.has_advs() );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Scaling Factor As ADV", "[gen], [field], [scaled field], [combined field blend]" )
    {
        // Scaled circle, alone and blended with another circle. The scaling factor is the last ADV.
        Vector< real > tADVs = get_circle_advs();
        tADVs.push_back( -1.5 );
        Vector< std::shared_ptr< Field > > tCircles = create_overlapping_circles( tADVs );
        auto                               tScaled  = std::make_shared< Scaled_Field >( tCircles( 0 ), ADV( tADVs, 7 ), "" );
        Combined_Fields                    tBlend( { tCircles( 1 ), tScaled }, false, "", 0.5 );

        std::default_random_engine             tEngine( 5 );
        std::uniform_real_distribution< real > tUniform( -1.5, 1.5 );
        for ( uint iPoint = 0; iPoint < 200; iPoint++ )
        {
            Matrix< DDRMat > tCoordinates = { { tUniform( tEngine ), tUniform( tEngine ) } };
            check_derivatives( *tScaled, tADVs, tCoordinates );
            check_derivatives( tBlend, tADVs, tCoordinates );

            // The derivative with respect to the factor is the value of the circle
            CHECK( assemble_sensitivities( *tScaled, tCoordinates, tADVs.size() )( 7 ) == Approx( std::hypot( tCoordinates( 0 ) + 0.4, tCoordinates( 1 ) - 0.5 ) - 1.0 ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Distributed ADVs", "[gen], [field], [distributed advs], [combined field], [combined field blend]" )
    {
        // Create distributed ADVs with different values than the original ones
        Vector< sint >             tADVIDs  = { 0, 1, 2, 3, 4, 5, 6 };
        Vector< real >             tNewADVs = { -0.3, 0.4, 0.9, -0.5, 1.2, 0.6, 0.2 };
        sol::Matrix_Vector_Factory tDistributedFactory;
        sol::Dist_Map*             tADVMap          = tDistributedFactory.create_map( tADVIDs );
        sol::Dist_Vector*          tDistributedADVs = tDistributedFactory.create_vector( tADVMap, 1, false, true );
        tDistributedADVs->replace_global_values( tADVIDs, tNewADVs );

        // Field with the original ADVs, and a reference with the new ADVs
        Vector< real >                     tADVs       = get_circle_advs();
        Vector< std::shared_ptr< Field > > tCircles    = create_overlapping_circles( tADVs );
        Vector< std::shared_ptr< Field > > tNewCircles = create_overlapping_circles( tNewADVs );
        tCircles( 2 )                                  = std::make_shared< Scaled_Field >( tCircles( 2 ), ADV( 1.0 ), "" );
        std::shared_ptr< Field > tBlend                = std::make_shared< Combined_Fields >( tCircles, true, "", 0.5 );
        Combined_Fields          tReference( tNewCircles, true, "", 0.5 );

        // Setting the ADVs has to reach the fields which are combined
        Matrix< DDRMat > tCoordinates = { { -0.1, 0.05 } };
        CHECK( tBlend->get_field_value( 0, tCoordinates ) != Approx( tReference.get_field_value( 0, tCoordinates ) ) );
        tBlend->set_advs( tDistributedADVs );
        CHECK( tBlend->get_field_value( 0, tCoordinates ) == Approx( tReference.get_field_value( 0, tCoordinates ) ) );

        delete tDistributedADVs;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Blend Parameter", "[gen], [field], [combined field], [combined field blend]" )
    {
        Vector< real >                     tADVs        = get_circle_advs();
        Vector< std::shared_ptr< Field > > tCircles     = create_overlapping_circles( tADVs );
        Matrix< DDRMat >                   tCoordinates = { { -0.4, 0.0 } };

        // No blend by default
        ADV_Manager    tADVManager;
        Parameter_List tParameterList = prm::create_field_parameter_list( Field_Type::COMBINED_FIELDS );
        CHECK( tParameterList.get< real >( "blend_radius" ) == 0.0 );
        auto tSharp = create_field( tParameterList, tADVManager, tCircles );
        CHECK( tSharp->get_field_value( 0, tCoordinates ) == Combined_Fields( tCircles ).get_field_value( 0, tCoordinates ) );

        // Blend radius is passed on
        tParameterList.set( "blend_radius", 0.5 );
        auto tBlend = create_field( tParameterList, tADVManager, tCircles );
        CHECK( tBlend->get_field_value( 0, tCoordinates ) == Combined_Fields( tCircles, true, "", 0.5 ).get_field_value( 0, tCoordinates ) );
        CHECK( tBlend->get_field_value( 0, tCoordinates ) < tSharp->get_field_value( 0, tCoordinates ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Two blended circles. Only the combined field is a geometry; the circles are fields which it depends on.
     *
     * @param aCircleParameters Center and radius of both circles, these are the ADVs
     */
    static Submodule_Parameter_Lists create_blended_circles( const Vector< real >& aCircleParameters )
    {
        // Two circles
        Submodule_Parameter_Lists tParameterLists( "FIELDS" );
        for ( uint iCircle = 0; iCircle < 2; iCircle++ )
        {
            tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
            uint tParameterIndex = 3 * iCircle;
            for ( const char* iName : { "center_x", "center_y", "radius" } )
            {
                real tValue = aCircleParameters( tParameterIndex++ );
                tParameterLists( iCircle ).set( iName, tValue, tValue, tValue );
            }
            tParameterLists( iCircle ).set( "name", "Circle " + std::to_string( iCircle ) );
        }

        // Blended union
        tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( Field_Type::COMBINED_FIELDS ) );
        tParameterLists( 2 ).set( "dependencies", "Circle 0", "Circle 1" );
        tParameterLists( 2 ).set( "blend_radius", 0.8 );
        return tParameterLists;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Cuts the bottom edge of a single element with a geometry, using a geometry engine.
     *
     * @param aMesh Mesh with a single element
     * @param aParameterLists Fields and one geometry to create the geometry engine with
     * @param aNewADVs ADVs to set in the geometry engine before cutting
     * @param aSensitivities Derivatives of the intersection coordinates with respect to all ADVs
     * @return Coordinates of the intersection
     */
    static Matrix< DDRMat > intersect_edge(
            mtk::Interpolation_Mesh*         aMesh,
            const Submodule_Parameter_Lists& aParameterLists,
            const Vector< real >&            aNewADVs,
            Matrix< DDRMat >&                aSensitivities )
    {
        // Create geometry engine
        ADV_Manager                tADVManager;
        Design_Factory             tDesignFactory( aParameterLists, tADVManager );
        Geometry_Engine_Parameters tGeometryEngineParameters;
        tGeometryEngineParameters.mADVManager = tADVManager;
        tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
        Geometry_Engine_Test tGeometryEngine( aMesh, tGeometryEngineParameters );
        tGeometryEngine.set_advs( aNewADVs );

        // Cut the edge between the first two nodes of the element
        Matrix< IndexMat > tSignedNodeIndices = aMesh->get_nodes_connected_to_element_loc_inds( 0 );
        Matrix< DDUMat >   tElementNodes( 4, 1 );
        for ( uint iNode = 0; iNode < 4; iNode++ )
        {
            tElementNodes( iNode ) = tSignedNodeIndices( iNode );
        }
        REQUIRE( tGeometryEngine.queue_intersection(
                tElementNodes( 0 ),
                tElementNodes( 1 ),
                { { -1.0, -1.0 } },
                { { 1.0, -1.0 } },
                tElementNodes,
                mtk::Geometry_Type::QUAD,
                mtk::Interpolation_Order::LINEAR ) );
        tGeometryEngine.admit_queued_intersection();

        // Get sensitivities in the same way as the PDV host manager does
        Node_Manager& tNodeManager = tGeometryEngine.get_node_manager();
        REQUIRE( tNodeManager.node_depends_on_advs( 4 ) );
        Matrix< DDRMat > tI;
        eye( 2, 2, tI );
        Matrix< DDRMat > tSensitivities;
        tNodeManager.append_dcoordinate_dadv_from_derived_node( 4, tSensitivities, tI );
        Vector< sint > tADVIDs = tNodeManager.get_coordinate_determining_adv_ids_from_derived_node( 4 );

        REQUIRE( tADVIDs.size() == tSensitivities.n_cols() );
        aSensitivities.set_size( 2, aNewADVs.size(), 0.0 );
        for ( uint iColumn = 0; iColumn < tADVIDs.size(); iColumn++ )
        {
            for ( uint iDimension = 0; iDimension < 2; iDimension++ )
            {
                aSensitivities( iDimension, tADVIDs( iColumn ) ) += tSensitivities( iDimension, iColumn );
            }
        }
        return tNodeManager.get_node( 4 ).get_global_coordinates();
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Checks the derivatives of an intersection against central finite differences.
     */
    static void check_intersection_derivatives(
            const Submodule_Parameter_Lists& aParameterLists,
            const Vector< real >&            aADVs )
    {
        mtk::Interpolation_Mesh* tMesh = create_simple_mesh( 1, 1 );
        const real               tStep = 1e-6;

        Matrix< DDRMat > tSensitivities;
        Matrix< DDRMat > tUnused;
        intersect_edge( tMesh, aParameterLists, aADVs, tSensitivities );

        for ( uint iADV = 0; iADV < aADVs.size(); iADV++ )
        {
            Vector< real > tPlusADVs  = aADVs;
            Vector< real > tMinusADVs = aADVs;
            tPlusADVs( iADV ) += tStep;
            tMinusADVs( iADV ) -= tStep;

            // Change the ADVs of an existing geometry engine, like an optimization does
            Matrix< DDRMat > tPlus             = intersect_edge( tMesh, aParameterLists, tPlusADVs, tUnused );
            Matrix< DDRMat > tMinus            = intersect_edge( tMesh, aParameterLists, tMinusADVs, tUnused );
            real             tFiniteDifference = ( tPlus( 0 ) - tMinus( 0 ) ) / ( 2.0 * tStep );
            CHECK( std::abs( tFiniteDifference ) > 1e-4 );
            CHECK( tSensitivities( 0, iADV ) == Approx( tFiniteDifference ).margin( 1e-6 ) );
            CHECK( tSensitivities( 1, iADV ) == Approx( 0.0 ).margin( 1e-12 ) );
        }

        delete tMesh;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Fields Blend Intersection", "[gen], [pdv], [intersection], [combined field], [combined field blend]" )
    {
        if ( par_size() == 1 )
        {
            const Vector< real > tADVs = { -0.8, -0.9, 0.6, -0.6, -0.8, 0.5 };
            check_intersection_derivatives( create_blended_circles( tADVs ), tADVs );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Scaling Factor Moves Intersection", "[gen], [pdv], [intersection], [scaled field]" )
    {
        if ( par_size() == 1 )
        {
            // The surface is where the circle times the factor has the value 0.1, so the factor moves it
            Submodule_Parameter_Lists tParameterLists( "FIELDS" );
            tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
            tParameterLists( 0 ).set( "center_x", -0.8, -0.8, -0.8 );
            tParameterLists( 0 ).set( "center_y", -0.9, -0.9, -0.9 );
            tParameterLists( 0 ).set( "radius", 0.6, 0.6, 0.6 );
            tParameterLists( 0 ).set( "name", "Circle" );
            tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( Field_Type::SCALED_FIELD ) );
            tParameterLists( 1 ).set( "dependencies", "Circle" );
            tParameterLists( 1 ).set( "scaling_factor", 2.0, 2.0, 2.0 );
            tParameterLists( 1 ).set( "isocontour_threshold", 0.1 );
            check_intersection_derivatives( tParameterLists, { -0.8, -0.9, 0.6, 2.0 } );
        }
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
