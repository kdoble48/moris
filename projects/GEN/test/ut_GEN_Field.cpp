/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Geometry.cpp
 *
 */

#include <cstdio>
#include <fstream>
#include <memory>

#include "catch.hpp"
#include "fn_trans.hpp"
#include "cl_GEN_User_Defined_Field.hpp"
#include "cl_GEN_Circle.hpp"
#include "cl_GEN_Summed_Fields.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "fn_GEN_create_field.hpp"
#include "fn_PRM_GEN_Parameters.hpp"

#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "fn_check_equal.hpp"

#include "cl_SOL_Matrix_Vector_Factory.hpp"

namespace moris
{
    //------------------------------------------------------------------------------------------------------------------

    uint
    user_defined_phase_function( const gen::Geometry_Bitset& aGeometrySigns )
    {
        uint tPhaseIndex = 3;
        for ( uint tGeometryIndex = 0; tGeometryIndex < 8; tGeometryIndex++ )
        {
            if ( aGeometrySigns.test( tGeometryIndex ) )
            {
                tPhaseIndex = tGeometryIndex;
            }
        }

        return tPhaseIndex;
    }

    //------------------------------------------------------------------------------------------------------------------

    real
    user_defined_geometry_field(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&     aParameters )
    {
        return aCoordinates( 0 ) * pow( aParameters( 0 ), 2 ) + aCoordinates( 1 ) * pow( aParameters( 1 ), 3 );
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    user_defined_geometry_sensitivity(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&     aParameters,
            Matrix< DDRMat >&       aSensitivities )
    {
        aSensitivities = { { 2 * aCoordinates( 0 ) * aParameters( 0 ), 3 * aCoordinates( 1 ) * pow( aParameters( 1 ), 2 ) } };
    }

    //------------------------------------------------------------------------------------------------------------------

    // 2D disc of radius aParameters( 0 ) about (0.5, 0.5), written over the point's dimension: a 3D point reads past the
    // 2-entry centre (vector::at throws), as the MB-031 XTK test fields do (MB-080)
    real
    user_defined_2d_disc_field(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aParameters )
    {
        Vector< real > tCentre          = { 0.5, 0.5 };
        real           tSquaredDistance = 0.0;
        for ( uint iDim = 0; iDim < aCoordinates.numel(); iDim++ )
        {
            tSquaredDistance += std::pow( aCoordinates( iDim ) - tCentre( iDim ), 2 );
        }
        return std::sqrt( tSquaredDistance ) - aParameters( 0 );
    }

    // its derivative with respect to the radius; evaluates the field first, so it reads the centre the same way
    void
    user_defined_2d_disc_sensitivity(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aParameters,
            Matrix< DDRMat >&       aSensitivities )
    {
        user_defined_2d_disc_field( aCoordinates, aParameters );
        aSensitivities = { { -1.0 } };
    }

    // a sensitivity function with the wrong length (two entries for one ADV)
    void
    user_defined_wrong_length_sensitivity(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aParameters,
            Matrix< DDRMat >&       aSensitivities )
    {
        aSensitivities = { { 1.0, 1.0 } };
    }

    //------------------------------------------------------------------------------------------------------------------

}    // namespace moris

namespace moris::gen
{
    /**
     * Checks for an ellipse location in a swiss cheese (field array with circles or superellipses)
     *
     * @param aSwissCheese Level set geometry
     * @param aXCenter Field x center
     * @param aYCenter Field y center
     * @param aXSemidiameter Ellipse x semidiameter
     * @param aYSemidiameter Ellipse y semidiameter
     * @param aCheck Check if there is a hole (false checks to make sure there is no hole)
     */
    void check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            bool                                         aCheck = true );

    /**
     * Checks for an ellipse location in a swiss cheese (field array with spheres or superellipsoids)
     *
     * @param aSwissCheese Level set geometry
     * @param aXCenter Field x center
     * @param aYCenter Field y center
     * @param aZCenter Field z center
     * @param aXSemidiameter Ellipsoid x semidiameter
     * @param aYSemidiameter Ellipsoid y semidiameter
     * @param aZSemidiameter Ellipsoid z semidiameter
     * @param aCheck Check if there is a hole (false checks to make sure there is no hole)
     */
    void check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aZCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            real                                         aZSemidiameter,
            bool                                         aCheck = true );

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Phase Table", "[gen], [field], [phase table]" )
    {
        // Create phase table using number of geometries
        Phase_Table tPhaseTable( 3 );

        // Check number of phases
        CHECK( tPhaseTable.get_num_phases() == 8 );

        // Check individual phases
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 0 ) ) == 0 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 4 ) ) == 1 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 2 ) ) == 2 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 6 ) ) == 3 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 1 ) ) == 4 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 5 ) ) == 5 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 3 ) ) == 6 );
        CHECK( tPhaseTable.get_phase_index( Geometry_Bitset( 7 ) ) == 7 );

        // Create phase custom phase table
        Phase_Table tPhaseTableCustom( 3, Matrix< DDUMat >( { { 3, 2, 1, 0, 0, 1, 2, 3 } } ) );

        // Check number of phases
        CHECK( tPhaseTableCustom.get_num_phases() == 4 );

        // Check individual phases
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 0 ) ) == 3 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 4 ) ) == 2 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 2 ) ) == 1 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 6 ) ) == 0 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 1 ) ) == 0 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 5 ) ) == 1 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 3 ) ) == 2 );
        CHECK( tPhaseTableCustom.get_phase_index( Geometry_Bitset( 7 ) ) == 3 );

        // Create phase custom phase table
        Phase_Table tPhaseTableFunction( &user_defined_phase_function, 4 );

        // Check number of phases
        CHECK( tPhaseTableFunction.get_num_phases() == 4 );

        // Check individual phases
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 0 ) ) == 3 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 4 ) ) == 2 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 2 ) ) == 1 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 6 ) ) == 2 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 1 ) ) == 0 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 5 ) ) == 2 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 3 ) ) == 1 );
        CHECK( tPhaseTableFunction.get_phase_index( Geometry_Bitset( 7 ) ) == 2 );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Circle", "[gen], [field], [distributed advs], [circle]" )
    {
        // Design variable for x-component of circle centers, which will be shared.
        Design_Variable tCenterX( 0.0, 0.0, 0.0 );

        // Set up circle 1
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
        tFieldParameterLists.set( "center_x", tCenterX );
        tFieldParameterLists.set( "center_y", 1.0, 1.0, 1.0 );
        tFieldParameterLists.set( "radius", 1.0, 1.0, 1.0 );

        // Set up circle 2
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
        tFieldParameterLists.set( "center_x", tCenterX );
        tFieldParameterLists.set( "center_y", 2.0, 2.0, 2.0 );
        tFieldParameterLists.set( "radius", 2.0, 2.0, 2.0 );

        // Distributed ADVs
        sol::Matrix_Vector_Factory tDistributedFactory;

        Vector< sint >  tADVIds          = { 0, 1, 2, 3, 4 };
        sol::Dist_Map*    tADVMap          = tDistributedFactory.create_map( tADVIds );
        sol::Dist_Vector* tDistributedADVs = tDistributedFactory.create_vector( tADVMap, 1, false, true );

        // Define circles
        std::shared_ptr< Level_Set_Geometry > tCircle1;
        std::shared_ptr< Level_Set_Geometry > tCircle2;

        // Loop over ADV types
        for ( bool tDistributed : { false, true } )
        {
            // Create circles
            ADV_Manager tADVManager;
            Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
            tCircle1 = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );
            tCircle2 = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 1 ) );

            // Set ADVs
            tDistributedADVs->replace_global_values( tADVIds, tADVManager.mADVs );

            // Set distributed ADVs
            if ( tDistributed )
            {
                tCircle1->set_advs( tDistributedADVs );
                tCircle2->set_advs( tDistributedADVs );
            }

            // Set coordinates for checking
            Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0 } };
            Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
            Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0 } };

            // Check field values
            CHECK( tCircle1->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates1 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates2 ) == Approx( sqrt( 5.0 ) - 1.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

            // Check sensitivity values
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -sqrt( 2.0 ) / 2.0, sqrt( 2.0 ) / 2.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), -1.0 / sqrt( 5.0 ), -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );

            // Change ADVs and coordinates
            tADVManager.mADVs = { 1.0, 1.0, 2.0, 2.0, 3.0 };
            tDistributedADVs->replace_global_values( tADVIds, tADVManager.mADVs );
            tCoordinates0( 0 ) = 1.0;
            tCoordinates0( 1 ) = -1.0;
            tCoordinates1( 0 ) = 3.0;
            tCoordinates1( 1 ) = 1.0;
            tCoordinates2( 0 ) = 4.0;
            tCoordinates2( 1 ) = 2.0;

            // Check field values
            CHECK( tCircle1->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates1 ) == Approx( 0.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 5.0 ) - 3.0 ) );
            CHECK( tCircle1->get_field_value( 0, tCoordinates2 ) == Approx( sqrt( 10.0 ) - 2.0 ) );
            CHECK( tCircle2->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

            // Check sensitivity values
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), 1.0 / sqrt( 5.0 ), -1.0 } } ), );
            CHECK_EQUAL( tCircle1->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -3.0 / sqrt( 10.0 ), -1.0 / sqrt( 10.0 ), -1.0 } } ), );
            CHECK_EQUAL( tCircle2->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
        }

        // Clean up
        delete tDistributedADVs;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Superellipse", "[gen], [field], [superellipse]" )
    {
        // Set up field parameters
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SUPERELLIPSE ) );
        tFieldParameterLists.set( "center_x", 3.0 );
        tFieldParameterLists.set( "center_y", 4.0 );
        tFieldParameterLists.set( "semidiameter_x", 1.0 );
        tFieldParameterLists.set( "semidiameter_y", 2.0 );
        tFieldParameterLists.set( "exponent", 2.0 );

        // Create superellipse
        ADV_Manager tADVManager;
        Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tSuperellipse = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 2.0, 2.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 3.0, 3.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 4.0, 4.0 } };

        // Check field values
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates0 ) == Approx( 0.414214 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates1 ) == Approx( -0.5 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        7.071067811865476e-01,
                        3.535533905932738e-01,
                        -7.071067811865476e-01,
                        -3.535533905932738e-01,    //
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        -0.000000000000000e+00,
                        5.000000000000000e-01,
                        -0.000000000000000e+00,
                        -2.500000000000000e-01,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        -1.000000000000000e+00,
                        0.000000000000000e+00,
                        -1.000000000000000e+00,
                        -0.000000000000000e+00,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        // Create new field parameters
        tFieldParameterLists = Submodule_Parameter_Lists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SUPERELLIPSE ) );
        tFieldParameterLists.set( "center_x", 2.0 );
        tFieldParameterLists.set( "center_y", 1.0 );
        tFieldParameterLists.set( "semidiameter_x", 4.0 );
        tFieldParameterLists.set( "semidiameter_y", 3.0 );
        tFieldParameterLists.set( "exponent", 4.0 );

        // Create new superellipse
        tADVManager = ADV_Manager();
        tDesignFactory = Design_Factory( tFieldParameterLists, tADVManager );
        tSuperellipse = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Change coordinates
        tCoordinates0 = { { -2.0, 1.0 } };
        tCoordinates1 = { { 0.0, 2.5 } };
        tCoordinates2 = { { 2.0, 5.0 } };

        // Check field values
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates1 ) == Approx( pow( 2.0, -0.75 ) - 1.0 ) );
        CHECK( tSuperellipse->get_field_value( 0, tCoordinates2 ) == Approx( 1.0 / 3.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        0.25,
                        0.0,
                        -0.25,
                        0.0,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        pow( 2.0, 0.25 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 3.0,
                        -pow( 2.0, -0.75 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 6.0,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );

        CHECK_EQUAL( tSuperellipse->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        -1.0 / 3.0,
                        0.0,
                        -4.0 / 9.0,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX,
                        MORIS_REAL_MAX } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Sphere", "[gen], [field], [sphere]" )
    {
        // Set up geometry
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SPHERE ) );
        tFieldParameterLists.set( "center_x", -1.0, -1.0, -1.0 );
        tFieldParameterLists.set( "center_y", 0.0, 0.0, 0.0 );
        tFieldParameterLists.set( "center_z", 1.0, 1.0, 1.0 );
        tFieldParameterLists.set( "radius", 2.0, 2.0, 2.0 );

        // Create sphere
        ADV_Manager tADVManager;
        Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tSphere = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0, 0.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0, 1.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0, 2.0 } };

        // Check field values
        CHECK( tSphere->get_field_value( 0, tCoordinates0 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 5.0 ) - 2.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates2 ) == Approx( sqrt( 14.0 ) - 2.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { -sqrt( 2.0 ) / 2.0, 0.0, sqrt( 2.0 ) / 2.0, -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), -1.0 / sqrt( 5.0 ), 0.0, -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -3.0 / sqrt( 14.0 ), -sqrt( 2.0 / 7.0 ), -1.0 / sqrt( 14.0 ), -1.0 } } ), );

        // Change ADVs and coordinates
        tADVManager.mADVs = { { 0.0, 0.0, 1.0, 1.0 } };
        tCoordinates1 = { { 1.0, 1.0, -1.0 } };
        tCoordinates2 = { { 2.0, -2.0, 2.0 } };

        // Check field values
        CHECK( tSphere->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 6.0 ) - 1.0 ) );
        CHECK( tSphere->get_field_value( 0, tCoordinates2 ) == Approx( 2.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 0.0, 1.0, -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -1.0 / sqrt( 6.0 ), -1.0 / sqrt( 6.0 ), sqrt( 2.0 / 3.0 ), -1.0 } } ), );
        CHECK_EQUAL( tSphere->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0, -1.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Superellipsoid", "[gen], [field], [superellipsoid]" )
    {
        // Set up field parameters
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SUPERELLIPSOID ) );
        tFieldParameterLists.set( "center_x", 3.0 );
        tFieldParameterLists.set( "center_y", 4.0 );
        tFieldParameterLists.set( "center_z", 5.0 );
        tFieldParameterLists.set( "semidiameter_x", 1.0 );
        tFieldParameterLists.set( "semidiameter_y", 2.0 );
        tFieldParameterLists.set( "semidiameter_z", 4.0 );
        tFieldParameterLists.set( "exponent", 2.0 );

        // Create superellipsoid
        ADV_Manager tADVManager;
        Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tSuperellipsoid = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 2.0, 2.0, 5.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 3.0, 3.0, 5.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 4.0, 4.0, 5.0 } };

        // Check field values
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates0 ) == Approx( pow( 2.0, 1.0 / 2.0 ) - 1.0 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates1 ) == Approx( -0.5 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        sqrt( 2.0 ) / 2.0,
                        pow( 2.0, -3.0 / 2.0 ),
                        0.0,
                        -sqrt( 2.0 ) / 2.0,
                        -pow( 2.0, -3.0 / 2.0 ),
                        0.0,
                        -0.2450645353 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        0.5,
                        0.0,
                        0.0,
                        -0.25,
                        0.0,
                        0.0 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        -1.0,
                        0.0,
                        0.0,
                        -1.0,
                        0.0,
                        0.0,
                        0.0 } } ), );

        // Create new field parameters
        tFieldParameterLists = Submodule_Parameter_Lists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SUPERELLIPSOID ) );
        tFieldParameterLists.set( "center_x", 2.0 );
        tFieldParameterLists.set( "center_y", 1.0 );
        tFieldParameterLists.set( "center_z", 0.0 );
        tFieldParameterLists.set( "semidiameter_x", 5.0 );
        tFieldParameterLists.set( "semidiameter_y", 4.0 );
        tFieldParameterLists.set( "semidiameter_z", 3.0 );
        tFieldParameterLists.set( "exponent", 4.0 );

        // Create new superellipsoid
        tADVManager = ADV_Manager();
        tDesignFactory = Design_Factory( tFieldParameterLists, tADVManager );
        tSuperellipsoid = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Change coordinates
        tCoordinates0 = { { 2.0, -3.0, 0.0 } };
        tCoordinates1 = { { 2.0, -1.0, 1.5 } };
        tCoordinates2 = { { 2.0, 1.0, 4.0 } };

        // Check field values
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates1 ) == Approx( pow( 2.0, -0.75 ) - 1.0 ) );
        CHECK( tSuperellipsoid->get_field_value( 0, tCoordinates2 ) == Approx( 1.0 / 3.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates0 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        0.25,
                        0.0,
                        0.0,
                        -0.25,
                        0.0,
                        0.0 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates1 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        pow( 2.0, 0.25 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 3.0,
                        0.0,
                        -pow( 2.0, -0.75 ) / 8.0,
                        -pow( 2.0, -0.75 ) / 6.0,
                        -2.575923918612943e-02 } } ), );

        CHECK_EQUAL( tSuperellipsoid->get_dfield_dadvs( 0, tCoordinates2 ),
                Matrix< DDRMat >( { { //
                        0.0,
                        0.0,
                        -1.0 / 3.0,
                        0.0,
                        0.0,
                        -4.0 / 9.0,
                        0.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "User-defined Geometry", "[gen], [field], [user-defined field]" )
    {
        // Create ADVs
        ADV_Manager tADVManager( 2 );
        Vector< ADV > tADVs = {
            tADVManager.create_adv( { 0.5, 0.5, 0.5 } ),
            tADVManager.create_adv( { -1.0, -1.0, -1.0 } ) };

        // Create user-defined field
        auto tUserDefinedField = std::make_shared< User_Defined_Field >(
                &user_defined_geometry_field,
                &user_defined_geometry_sensitivity,
                tADVs );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0 } };

        // Check field values
        CHECK( tUserDefinedField->get_field_value( tCoordinates1 ) == Approx( -0.75 ) );
        CHECK( tUserDefinedField->get_field_value( tCoordinates2 ) == Approx( -1.5 ) );

        // Check sensitivity values
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates1 ), Matrix< DDRMat >( { { 1.0, 3.0 } } ), );
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates2 ), Matrix< DDRMat >( { { 2.0, 6.0 } } ), );

        // Change ADVs and coordinates
        tADVManager.mADVs = { 0.5, 2.0 };
        tCoordinates1 = { { 0.0, 1.0 } };
        tCoordinates2 = { { 2.0, -1.0 } };
        tUserDefinedField->import_advs( nullptr );

        // Check field values
        CHECK( tUserDefinedField->get_field_value( tCoordinates1 ) == Approx( 8.0 ) );
        CHECK( tUserDefinedField->get_field_value( tCoordinates2 ) == Approx( -7.5 ) );

        // Check sensitivity values
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates1 ), Matrix< DDRMat >( { { 0.0, 12.0 } } ), );
        CHECK_EQUAL( tUserDefinedField->get_dfield_dadvs( tCoordinates2 ), Matrix< DDRMat >( { { 2.0, -12.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "User-defined field in 2D is not probed at a 3D point", "[gen], [field], [user-defined field], [MB-080]" )
    {
        // Creating the field used to call both functions at (0, 0, 0), which reads past a 2D field's centre: in release
        // through the sensitivity function, in debug also through the field function (MB-080)
        ADV_Manager   tADVManager( 1 );
        Vector< ADV > tADVs = { tADVManager.create_adv( { 0.0, 0.2, 1.0 } ) };

        std::shared_ptr< User_Defined_Field > tDisc;
        REQUIRE_NOTHROW( tDisc = std::make_shared< User_Defined_Field >(
                                 &user_defined_2d_disc_field,
                                 &user_defined_2d_disc_sensitivity,
                                 tADVs ) );

        Matrix< DDRMat > tCentre  = { { 0.5, 0.5 } };
        Matrix< DDRMat > tOutside = { { 1.0, 0.5 } };
        CHECK( tDisc->get_field_value( tCentre ) == Approx( -0.2 ) );
        CHECK( tDisc->get_field_value( tOutside ) == Approx( 0.3 ) );
        CHECK_EQUAL( tDisc->get_dfield_dadvs( tOutside ), Matrix< DDRMat >( { { -1.0 } } ), );

        // the sensitivity length is still checked, on the first real call instead of at construction
        std::shared_ptr< User_Defined_Field > tWrongLength;
        REQUIRE_NOTHROW( tWrongLength = std::make_shared< User_Defined_Field >(
                                 &user_defined_2d_disc_field,
                                 &user_defined_wrong_length_sensitivity,
                                 tADVs ) );
        CHECK_THROWS( tWrongLength->get_dfield_dadvs( tOutside ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "B-spline Geometry", "[gen], [field], [distributed advs], [B-spline geometry]" )
    {
        // Set up 2 B-spline geometries
        Vector< real > tADVs;
        Matrix< DDRMat > tRadii = { { 0.5, 0.25 } };
        Vector< std::shared_ptr< Geometry > > tBSplineGeometries( 2 );

        // Loop over possible cases
        for ( uint tBSplineOrder = 1; tBSplineOrder < 3; tBSplineOrder++ )
        {
            for ( uint tLagrangeOrder = 1; tLagrangeOrder < 3; tLagrangeOrder++ )
            {
                for ( uint tRefinement = 0; tRefinement < 3; tRefinement++ )
                {
                    // Create circles
                    for ( uint tGeometryIndex = 0; tGeometryIndex < 2; tGeometryIndex++ )
                    {
                        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
                        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list(  gen::Field_Type::CIRCLE ) );
                        tFieldParameterLists.set( "center_x", 0.0 );
                        tFieldParameterLists.set( "center_y", 0.0 );
                        tFieldParameterLists.set( "radius", tRadii( tGeometryIndex ) );
                        tFieldParameterLists.set( "discretization_mesh_index", 0 );
                        tFieldParameterLists.set( "discretization_lower_bound", -1.0 );
                        tFieldParameterLists.set( "discretization_upper_bound", 1.0 );

                        // Set up geometry
                        ADV_Manager tADVManager;
                        Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
                        tBSplineGeometries( tGeometryIndex ) = tDesignFactory.get_geometries()( 0 );
                    }

                    // Create mesh
                    uint                     tNumElementsPerDimension = 10;
                    mtk::Interpolation_Mesh* tMesh                    = create_simple_mesh(
                            tNumElementsPerDimension,
                            tNumElementsPerDimension,
                            tLagrangeOrder,
                            tBSplineOrder,
                            tRefinement );

                    // Create geometry engine
                    Geometry_Engine_Parameters tGeometryEngineParameters;
                    tGeometryEngineParameters.mGeometries = tBSplineGeometries;
                    Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

                    // Get ADVs and upper/lower bounds
                    tADVs                       = tGeometryEngine.get_advs();
                    Vector< real > tLowerBounds = tGeometryEngine.get_lower_bounds();
                    Vector< real > tUpperBounds = tGeometryEngine.get_upper_bounds();

                    // Set epsilon for checking
                    real tEpsilon = std::numeric_limits< real >::epsilon() * 10;

                    // Check that ADVs were created and L2 was performed
                    if ( par_rank() == 0 )
                    {
                        uint tNumADVs = pow( tNumElementsPerDimension * pow( 2, tRefinement ) + tBSplineOrder, 2 ) * 2;
                        REQUIRE( tADVs.size() == tNumADVs );
                        REQUIRE( tLowerBounds.size() == tNumADVs );
                        REQUIRE( tUpperBounds.size() == tNumADVs );
                        for ( uint tBSplineIndex = 0; tBSplineIndex < tNumADVs; tBSplineIndex++ )
                        {
                            CHECK( tLowerBounds( tBSplineIndex ) == Approx( -1.0 ) );
                            CHECK( tUpperBounds( tBSplineIndex ) == Approx( 1.0 ) );
                        }
                    }
                    else
                    {
                        REQUIRE( tADVs.size() == 0 );
                        REQUIRE( tLowerBounds.size() == 0 );
                        REQUIRE( tUpperBounds.size() == 0 );
                    }

                    // Epsilon for field value checks must be larger for a quadratic Lagrange mesh
                    if ( tLagrangeOrder > 1 )
                    {
                        tEpsilon = 0.04;
                    }

                    // Quadratic Lagrange, quadratic B-spline is nearly impossible to check
                    if ( tLagrangeOrder < 2 and tBSplineOrder < 2 )
                    {
                        // Looop over both geometries
                        for ( uint tGeometryIndex = 0; tGeometryIndex < 2; tGeometryIndex++ )
                        {
                            // Get geometry back
                            std::shared_ptr< Level_Set_Geometry > tBSplineGeometry = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( tGeometryIndex ) );

                            // Get ID Offset
                            uint tOffset = tGeometryIndex * tMesh->get_max_entity_id( mtk::EntityRank::BSPLINE, 0 );

                            // Check field values and sensitivities at all nodes
                            Matrix< DDRMat > tTargetSensitivities;
                            for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
                            {
                                // Get node coordinates
                                Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

                                // Set approximate field target
                                Approx tApproxTarget =
                                        Approx( sqrt( pow( tNodeCoordinates( 0 ), 2 ) + pow( tNodeCoordinates( 1 ), 2 ) ) - tRadii( tGeometryIndex ) )
                                                .scale( 2.0 )
                                                .epsilon( tEpsilon );

                                // Check field value
                                CHECK( tBSplineGeometry->get_field_value( tNodeIndex, { {} } ) == tApproxTarget );

                                // Check sensitivities
                                if ( (uint)par_rank() == tMesh->get_entity_owner( tNodeIndex, mtk::EntityRank::NODE, 0 ) )
                                {
                                    Matrix< DDRMat > tMatrix = trans( tMesh->get_t_matrix_of_node_loc_ind( tNodeIndex, 0 ) );
                                    Matrix< DDSMat > tIDs    = trans( tMesh->get_coefficient_IDs_of_node( tNodeIndex, 0 ) );
                                    Vector< sint > tIDVector( tIDs.length() );
                                    for ( uint iIndex = 0; iIndex < tIDVector.size(); iIndex++ )
                                    {
                                        tIDVector( iIndex ) = tIDs( iIndex ) + tOffset;
                                    }
                                    CHECK_EQUAL( tBSplineGeometry->get_dfield_dadvs( tNodeIndex, { {} } ), tMatrix, );
                                    CHECK_EQUAL( tBSplineGeometry->get_determining_adv_ids( tNodeIndex, { {} } ), tIDVector, );
                                }
                            }

                            // Set new ADVs
                            for ( uint iADVIndex = 0; iADVIndex < tADVs.size(); iADVIndex++ )
                            {
                                tADVs( iADVIndex ) = tADVs( iADVIndex ) + ( tRadii( tGeometryIndex ) / 2.0 );
                            }
                            tGeometryEngine.set_advs( tADVs );

                            // Check field values at all nodes again
                            for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
                            {
                                // Get node coordinates
                                Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

                                // Set approximate target
                                Approx tApproxTarget =
                                        Approx( sqrt( pow( tNodeCoordinates( 0 ), 2 ) + pow( tNodeCoordinates( 1 ), 2 ) ) - ( tRadii( tGeometryIndex ) / 2.0 ) )
                                                .scale( 2.0 )
                                                .epsilon( tEpsilon );

                                // Check field value
                                CHECK( tBSplineGeometry->get_field_value( tNodeIndex, { {} } ) == tApproxTarget );
                            }

                            // Reset ADVs for next geometry
                            for ( uint iADVIndex = 0; iADVIndex < tADVs.size(); iADVIndex++ )
                            {
                                tADVs( iADVIndex ) = tADVs( iADVIndex ) - ( tRadii( tGeometryIndex ) / 2.0 );
                            }
                            tGeometryEngine.set_advs( tADVs );
                        }

                        // Delete mesh pointer
                        delete tMesh;
                    }
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Design ADV positions", "[gen], [field], [B-spline geometry], [MB-017]" )
    {
        // Two named B-spline level sets share one ADV vector. A design's coefficient IDs are global IDs of the
        // distributed ADV map; get_design_adv_positions() must return their positions in the optimizer's ADV
        // vector (what set_advs() consumes). MB-017: writing at the IDs shifted a redistanced design.
        if ( par_size() == 1 )
        {
            Vector< std::string >                 tNames = { "Inner", "Outer" };
            Matrix< DDRMat >                      tRadii = { { 0.25, 0.5 } };
            Vector< std::shared_ptr< Geometry > > tGeometries( 2 );
            for ( uint iGeometry = 0; iGeometry < 2; iGeometry++ )
            {
                Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
                tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
                tFieldParameterLists.set( "name", tNames( iGeometry ) );
                tFieldParameterLists.set( "center_x", 0.0 );
                tFieldParameterLists.set( "center_y", 0.0 );
                tFieldParameterLists.set( "radius", tRadii( iGeometry ) );
                tFieldParameterLists.set( "discretization_mesh_index", 0 );
                tFieldParameterLists.set( "discretization_lower_bound", -1.0 );
                tFieldParameterLists.set( "discretization_upper_bound", 1.0 );
                ADV_Manager    tADVManager;
                Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
                tGeometries( iGeometry ) = tDesignFactory.get_geometries()( 0 );
            }

            mtk::Interpolation_Mesh*   tMesh = create_simple_mesh( 10, 10, 1, 1, 0 );
            Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mGeometries = tGeometries;
            Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

            Vector< real > tADVs    = tGeometryEngine.get_advs();
            uint           tNumADVs = tADVs.size();

            // every position valid, no position shared, the two designs cover the whole vector
            Vector< sint > tInner = tGeometryEngine.get_design_adv_positions( "Inner" );
            Vector< sint > tOuter = tGeometryEngine.get_design_adv_positions( "Outer" );
            REQUIRE( tInner.size() + tOuter.size() == tNumADVs );
            std::vector< uint > tCount( tNumADVs, 0 );
            for ( Vector< sint >* tPositions : { &tInner, &tOuter } )
            {
                for ( sint tPosition : *tPositions )
                {
                    REQUIRE( tPosition >= 0 );
                    REQUIRE( tPosition < (sint)tNumADVs );
                    tCount[ tPosition ]++;
                }
            }
            for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
            {
                CHECK( tCount[ iADV ] == 1 );
            }

            // the case MB-017 needs: IDs are not positions for at least one design (otherwise this test could not tell them apart)
            Vector< sint > tInnerIds  = tGeometryEngine.get_design_determining_adv_ids( "Inner" );
            Vector< sint > tOuterIds  = tGeometryEngine.get_design_determining_adv_ids( "Outer" );
            bool           tIdsDiffer = false;
            for ( uint iCoefficient = 0; iCoefficient < tInner.size(); iCoefficient++ )
            {
                tIdsDiffer = tIdsDiffer || tInnerIds( iCoefficient ) != tInner( iCoefficient );
            }
            for ( uint iCoefficient = 0; iCoefficient < tOuter.size(); iCoefficient++ )
            {
                tIdsDiffer = tIdsDiffer || tOuterIds( iCoefficient ) != tOuter( iCoefficient );
            }
            REQUIRE( tIdsDiffer );

            // slice write as the SDF workflow does: 1 at Outer's positions -> Outer's field is 1 everywhere (B-spline
            // partition of unity), Inner's field is 0 everywhere
            Vector< real > tNewADVs( tNumADVs, 0.0 );
            for ( sint tPosition : tOuter )
            {
                tNewADVs( tPosition ) = 1.0;
            }
            tGeometryEngine.set_advs( tNewADVs );
            std::shared_ptr< Level_Set_Geometry > tInnerGeometry = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( 0 ) );
            std::shared_ptr< Level_Set_Geometry > tOuterGeometry = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( 1 ) );
            REQUIRE( tInnerGeometry );
            REQUIRE( tOuterGeometry );
            for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
            {
                CHECK( tOuterGeometry->get_field_value( iNode, { {} } ) == Approx( 1.0 ) );
                CHECK( tInnerGeometry->get_field_value( iNode, { {} } ) == Approx( 0.0 ).margin( 1e-12 ) );
            }

            delete tMesh;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "B-spline Geometry Additive Discretization", "[gen], [field], [B-spline geometry], [additive discretization]" )
    {
        // Mesh parameters (linear Lagrange, linear B-spline, no refinement)
        uint tNumElementsPerDimension = 10;
        real tRadius                  = 0.5;
        real tNewRadius               = 0.25;
        real tCoefficientShift        = 0.1;

        // Loop over the discretization modes; "replace" is the unchanged legacy behaviour
        for ( const std::string& tMode : { std::string( "additive" ), std::string( "replace" ) } )
        {
            bool tAdditive = ( tMode == "additive" );

            // Circle with its radius as the only primitive ADV, discretized on B-spline mesh 0
            Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
            tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
            tFieldParameterLists.set( "center_x", 0.0 );
            tFieldParameterLists.set( "center_y", 0.0 );
            tFieldParameterLists.set( "radius", 0.1, tRadius, 1.0 );
            tFieldParameterLists.set( "discretization_mesh_index", 0 );
            tFieldParameterLists.set( "discretization_lower_bound", -1.0 );
            tFieldParameterLists.set( "discretization_upper_bound", 1.0 );
            tFieldParameterLists.set( "discretization_mode", tMode );

            // Create geometry and keep the primitive ADVs
            ADV_Manager    tADVManager;
            Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
            REQUIRE( tADVManager.mADVs.size() == 1 );

            // Create mesh and geometry engine
            mtk::Interpolation_Mesh* tMesh = create_simple_mesh( tNumElementsPerDimension, tNumElementsPerDimension, 1, 1, 0 );

            Geometry_Engine_Parameters tGeometryEngineParameters;
            tGeometryEngineParameters.mADVManager = tADVManager;
            tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
            Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

            std::shared_ptr< Level_Set_Geometry > tGeometry =
                    std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( 0 ) );

            // (b) ADV vector = primitive radius followed by the B-spline coefficients (count unchanged by the mode)
            Vector< real > tADVs        = tGeometryEngine.get_advs();
            Vector< real > tLowerBounds = tGeometryEngine.get_lower_bounds();
            Vector< real > tUpperBounds = tGeometryEngine.get_upper_bounds();
            uint           tNumCoefficients = pow( tNumElementsPerDimension + 1, 2 );
            if ( par_rank() == 0 )
            {
                REQUIRE( tADVs.size() == 1 + tNumCoefficients );
                REQUIRE( tLowerBounds.size() == 1 + tNumCoefficients );
                REQUIRE( tUpperBounds.size() == 1 + tNumCoefficients );
                CHECK( tADVs( 0 ) == Approx( tRadius ) );
                CHECK( tLowerBounds( 0 ) == Approx( 0.1 ) );
                CHECK( tUpperBounds( 0 ) == Approx( 1.0 ) );
                for ( uint iADVIndex = 1; iADVIndex < tADVs.size(); iADVIndex++ )
                {
                    CHECK( tLowerBounds( iADVIndex ) == Approx( -1.0 ) );
                    CHECK( tUpperBounds( iADVIndex ) == Approx( 1.0 ) );
                    if ( tAdditive )
                    {
                        // Correction coefficients start at zero
                        CHECK( tADVs( iADVIndex ) == Approx( 0.0 ).margin( 1e-14 ) );
                    }
                }
            }

            // (e) The design depends on ADVs in both modes
            CHECK( tGeometry->depends_on_advs() );
            CHECK( tGeometry->get_field()->has_advs() );

            // The engine reports additive designs (used by WRK to reject remeshing / reinitialization)
            CHECK( tGeometry->uses_additive_discretization() == tAdditive );
            CHECK( tGeometryEngine.has_additive_discretized_designs() == tAdditive );
            CHECK( tGeometryEngine.get_additive_discretized_design_names().size() == ( tAdditive ? 1u : 0u ) );

            // Coefficient ADV IDs are offset by the number of primitive ADVs
            uint tOffset = 1;

            for ( uint iNodeIndex = 0; iNodeIndex < tMesh->get_num_nodes(); iNodeIndex++ )
            {
                Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( iNodeIndex );
                real             tDistance        = sqrt( pow( tNodeCoordinates( 0 ), 2 ) + pow( tNodeCoordinates( 1 ), 2 ) );

                if ( tAdditive )
                {
                    // (a) Coefficients are zero, so the field equals the analytic circle exactly
                    CHECK( tGeometry->get_field_value( iNodeIndex, tNodeCoordinates ) == Approx( tDistance - tRadius ).margin( 1e-12 ) );
                }
                else
                {
                    // (d) Replace mode: L2-projected circle (exact for a linear B-spline / linear Lagrange mesh)
                    CHECK( tGeometry->get_field_value( iNodeIndex, tNodeCoordinates ) == Approx( tDistance - tRadius ).margin( 1e-12 ) );
                }

                if ( (uint)par_rank() == tMesh->get_entity_owner( iNodeIndex, mtk::EntityRank::NODE, 0 ) )
                {
                    // B-spline part of the sensitivities and IDs
                    Matrix< DDRMat > tTMatrix = trans( tMesh->get_t_matrix_of_node_loc_ind( iNodeIndex, 0 ) );
                    Matrix< DDSMat > tCoefIDs = trans( tMesh->get_coefficient_IDs_of_node( iNodeIndex, 0 ) );

                    const Matrix< DDRMat >& tSensitivities = tGeometry->get_dfield_dadvs( iNodeIndex, tNodeCoordinates );
                    Vector< sint >          tADVIDs        = tGeometry->get_determining_adv_ids( iNodeIndex, tNodeCoordinates );

                    if ( tAdditive )
                    {
                        // (c) Circle sensitivities (center_x, center_y, radius) first, then the T-matrix row
                        real tInverseDistance = tDistance > 0.0 ? 1.0 / tDistance : 0.0;

                        Matrix< DDRMat > tExpectedSensitivities( 1, 3 + tTMatrix.numel() );
                        tExpectedSensitivities( 0 ) = -tNodeCoordinates( 0 ) * tInverseDistance;
                        tExpectedSensitivities( 1 ) = -tNodeCoordinates( 1 ) * tInverseDistance;
                        tExpectedSensitivities( 2 ) = -1.0;

                        Vector< sint > tExpectedIDs( 3 + tCoefIDs.numel() );
                        tExpectedIDs( 0 ) = gNoID;
                        tExpectedIDs( 1 ) = gNoID;
                        tExpectedIDs( 2 ) = 0;
                        for ( uint iCoefficient = 0; iCoefficient < tCoefIDs.numel(); iCoefficient++ )
                        {
                            tExpectedSensitivities( 3 + iCoefficient ) = tTMatrix( iCoefficient );
                            tExpectedIDs( 3 + iCoefficient )           = tCoefIDs( iCoefficient ) + tOffset;
                        }

                        CHECK_EQUAL( tSensitivities, tExpectedSensitivities, );
                        CHECK_EQUAL( tADVIDs, tExpectedIDs, );
                        REQUIRE( tSensitivities.numel() == tADVIDs.size() );
                    }
                    else
                    {
                        // (d) Replace mode: sensitivities are the T-matrix row only (no radius entry, radius ADV is dead)
                        Vector< sint > tExpectedIDs( tCoefIDs.numel() );
                        for ( uint iCoefficient = 0; iCoefficient < tCoefIDs.numel(); iCoefficient++ )
                        {
                            tExpectedIDs( iCoefficient ) = tCoefIDs( iCoefficient ) + tOffset;
                        }
                        CHECK_EQUAL( tSensitivities, tTMatrix, );
                        CHECK_EQUAL( tADVIDs, tExpectedIDs, );
                    }
                }
            }

            // Both ADV blocks are live in additive mode: new radius + uniform coefficient shift
            if ( tAdditive )
            {
                if ( par_rank() == 0 )
                {
                    tADVs( 0 ) = tNewRadius;
                    for ( uint iADVIndex = 1; iADVIndex < tADVs.size(); iADVIndex++ )
                    {
                        tADVs( iADVIndex ) = tCoefficientShift;
                    }
                }
                tGeometryEngine.set_advs( tADVs );

                // Linear B-splines form a partition of unity, so a uniform coefficient shift adds a constant
                for ( uint iNodeIndex = 0; iNodeIndex < tMesh->get_num_nodes(); iNodeIndex++ )
                {
                    Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( iNodeIndex );
                    real             tDistance        = sqrt( pow( tNodeCoordinates( 0 ), 2 ) + pow( tNodeCoordinates( 1 ), 2 ) );
                    CHECK( tGeometry->get_field_value( iNodeIndex, tNodeCoordinates ) == Approx( tDistance - tNewRadius + tCoefficientShift ).margin( 1e-12 ) );
                }
            }

            // Clean up
            delete tMesh;
        }

        // (f) An unknown discretization mode is rejected
        Submodule_Parameter_Lists tBadParameterLists( "FIELDS" );
        tBadParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
        tBadParameterLists.set( "radius", 0.1, tRadius, 1.0 );
        tBadParameterLists.set( "discretization_mesh_index", 0 );
        tBadParameterLists.set( "discretization_mode", "bogus" );
        ADV_Manager tBadADVManager;
        CHECK_THROWS( Design_Factory( tBadParameterLists, tBadADVManager ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Geometries Depending On B-spline Geometry", "[gen], [field], [B-spline geometry], [field dependencies]" )
    {
        // Circle which is discretized, and two geometries which use its field
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
        tFieldParameterLists.set( "name", "base" );
        tFieldParameterLists.set( "radius", 0.5 );
        tFieldParameterLists.set( "discretization_mesh_index", 0 );
        tFieldParameterLists.set( "discretization_lower_bound", -1.0 );
        tFieldParameterLists.set( "discretization_upper_bound", 1.0 );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SCALED_FIELD ) );
        tFieldParameterLists.set( "name", "scaled" );
        tFieldParameterLists.set( "dependencies", "base" );
        tFieldParameterLists.set( "scaling_factor", 2.0 );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
        tFieldParameterLists.set( "name", "combined" );
        tFieldParameterLists.set( "dependencies", "base" );

        ADV_Manager    tADVManager;
        Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );

        // Create mesh and geometry engine, which discretizes the circle
        mtk::Interpolation_Mesh*   tMesh = create_simple_mesh( 10, 10, 1, 1, 0 );
        Geometry_Engine_Parameters tGeometryEngineParameters;
        tGeometryEngineParameters.mADVManager = tADVManager;
        tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
        Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

        // Get geometries by name, since dependent geometries can be reordered
        std::shared_ptr< Level_Set_Geometry > tBase;
        std::shared_ptr< Level_Set_Geometry > tScaled;
        std::shared_ptr< Level_Set_Geometry > tCombined;
        for ( uint iGeometryIndex = 0; iGeometryIndex < 3; iGeometryIndex++ )
        {
            auto tGeometry = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( iGeometryIndex ) );
            if ( tGeometry->get_name() == "base" ) tBase = tGeometry;
            if ( tGeometry->get_name() == "scaled" ) tScaled = tGeometry;
            if ( tGeometry->get_name() == "combined" ) tCombined = tGeometry;
        }
        REQUIRE( ( tBase and tScaled and tCombined ) );

        // The dependent geometries have to depend on the B-spline coefficients
        CHECK( tScaled->depends_on_advs() );
        CHECK( tCombined->depends_on_advs() );

        // Shift all coefficients, which adds a constant to a field of linear B-splines
        real           tShift = 0.1;
        Vector< real > tADVs  = tGeometryEngine.get_advs();
        for ( real& iADV : tADVs )
        {
            iADV += tShift;
        }
        tGeometryEngine.set_advs( tADVs );

        for ( uint iNodeIndex = 0; iNodeIndex < tMesh->get_num_nodes(); iNodeIndex++ )
        {
            Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( iNodeIndex );
            real             tExpected        = norm( tNodeCoordinates ) - 0.5 + tShift;
            CHECK( tBase->get_field_value( iNodeIndex, tNodeCoordinates ) == Approx( tExpected ).margin( 1e-12 ) );
            CHECK( tScaled->get_field_value( iNodeIndex, tNodeCoordinates ) == Approx( 2.0 * tExpected ).margin( 1e-12 ) );
            CHECK( tCombined->get_field_value( iNodeIndex, tNodeCoordinates ) == Approx( tExpected ).margin( 1e-12 ) );

            // Sensitivities and ADV IDs follow the B-spline field
            if ( (uint)par_rank() == tMesh->get_entity_owner( iNodeIndex, mtk::EntityRank::NODE, 0 ) )
            {
                Matrix< DDRMat > tBaseSensitivities = tBase->get_dfield_dadvs( iNodeIndex, tNodeCoordinates );
                Vector< sint >   tBaseADVIDs        = tBase->get_determining_adv_ids( iNodeIndex, tNodeCoordinates );
                Matrix< DDRMat > tTwice             = 2.0 * tBaseSensitivities;
                CHECK_EQUAL( tScaled->get_dfield_dadvs( iNodeIndex, tNodeCoordinates ), tTwice, );
                CHECK_EQUAL( tScaled->get_determining_adv_ids( iNodeIndex, tNodeCoordinates ), tBaseADVIDs, );
            }
        }

        // Clean up
        delete tMesh;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Stored Field", "[gen], [field], [stored field]" )
    {
        // Create mesh
        mtk::Interpolation_Mesh* tMesh = create_simple_mesh( 6, 6 );

        // Level set circle parameter list
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
        tFieldParameterLists.set( "center_x", 0.0, 0.0, 0.0 );
        tFieldParameterLists.set( "center_y", 0.0, 0.0, 0.0 );
        tFieldParameterLists.set( "radius", 0.5, 0.5, 0.5 );
        tFieldParameterLists.set( "discretization_mesh_index", -1 );

        // Set up geometry
        ADV_Manager tADVManager;
        Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
        std::shared_ptr< Level_Set_Geometry > tCircle = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

        // Create geometry engine
        Geometry_Engine_Parameters tGeometryEngineParameters;
        tGeometryEngineParameters.mGeometries = { tCircle };
        Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

        // Get geometry back
        std::shared_ptr< Level_Set_Geometry > tStoredCircle = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometryEngine.get_geometry( 0 ) );

        // Check field values at all nodes
        for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
        {
            // Get node coordinates
            Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

            // Check field value
            CHECK( tStoredCircle->get_field_value( tNodeIndex, { {} } ) ==    //
                    Approx( tCircle->get_field_value( tNodeIndex, tNodeCoordinates ) ) );

            // Check sensitivities
            CHECK_EQUAL(
                    tStoredCircle->get_dfield_dadvs( tNodeIndex, { {} } ),
                    tCircle->get_dfield_dadvs( tNodeIndex, tNodeCoordinates ), );
            CHECK_EQUAL(
                    tStoredCircle->get_determining_adv_ids( tNodeIndex, { {} } ),
                    tCircle->get_determining_adv_ids( tNodeIndex, tNodeCoordinates ), );
        }

        // Set new ADVs
        tADVManager.mADVs = { { 1.0, 1.0, 1.0 } };
        tGeometryEngine.set_advs( tADVManager.mADVs );
        tGeometryEngine.reset_mesh_information( tMesh );

        // Check field values at all nodes again
        for ( uint tNodeIndex = 0; tNodeIndex < tMesh->get_num_nodes(); tNodeIndex++ )
        {
            // Get node coordinates
            Matrix< DDRMat > tNodeCoordinates = tMesh->get_node_coordinate( tNodeIndex );

            // Check field value
            CHECK( tStoredCircle->get_field_value( tNodeIndex, { {} } ) ==    //
                    Approx( tCircle->get_field_value( tNodeIndex, tNodeCoordinates ) ) );

            // Check sensitivities
            Matrix< DDRMat > tDummyCoordinates = { {} };
            CHECK_EQUAL(
                    tStoredCircle->get_dfield_dadvs( tNodeIndex, tDummyCoordinates ),
                    tCircle->get_dfield_dadvs( tNodeIndex, tNodeCoordinates ), );
            CHECK_EQUAL(
                    tStoredCircle->get_determining_adv_ids( tNodeIndex, tDummyCoordinates ),
                    tCircle->get_determining_adv_ids( tNodeIndex, tNodeCoordinates ), );
        }

        // Delete mesh pointer
        delete tMesh;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Summed fields", "[gen], [field], [summed_fields]" )
    {
        // ADV vector shared by both circles (ADV 1 is used by both)
        Vector< real > tADVs = { 0.5, 1.0, 2.0, 0.25 };

        // Circle 1: ADV center x (id 0), ADV center y (id 1), constant radius
        std::shared_ptr< gen::Field > tCircle1 = std::make_shared< gen::Circle >(
                gen::ADV( tADVs, 0 ),
                gen::ADV( tADVs, 1 ),
                gen::ADV( 1.0 ),
                "Circle 1" );

        // Circle 2: ADV center x (id 2), ADV center y (id 3), ADV radius (id 1)
        std::shared_ptr< gen::Field > tCircle2 = std::make_shared< gen::Circle >(
                gen::ADV( tADVs, 2 ),
                gen::ADV( tADVs, 3 ),
                gen::ADV( tADVs, 1 ),
                "Circle 2" );

        Vector< std::shared_ptr< gen::Field > > tFields = { tCircle1, tCircle2 };
        gen::Summed_Fields                      tSummed( tFields, "Summed" );

        CHECK( tSummed.get_name() == "Summed" );

        // ADV dependence is reported from the children
        CHECK( tSummed.has_advs() );

        // Coefficient ADV IDs are the children's, concatenated in child order
        Vector< sint > tCoefficientIDs1 = tCircle1->get_coefficient_adv_ids();
        Vector< sint > tCoefficientIDs2 = tCircle2->get_coefficient_adv_ids();
        Vector< sint > tCoefficientIDs  = tSummed.get_coefficient_adv_ids();
        REQUIRE( tCoefficientIDs.size() == tCoefficientIDs1.size() + tCoefficientIDs2.size() );
        REQUIRE( tCoefficientIDs.size() > 0 );
        for ( uint iID = 0; iID < tCoefficientIDs1.size(); iID++ )
        {
            CHECK( tCoefficientIDs( iID ) == tCoefficientIDs1( iID ) );
        }
        for ( uint iID = 0; iID < tCoefficientIDs2.size(); iID++ )
        {
            CHECK( tCoefficientIDs( tCoefficientIDs1.size() + iID ) == tCoefficientIDs2( iID ) );
        }

        // A sum of children without ADVs has no ADVs
        std::shared_ptr< gen::Field > tConstant1 = std::make_shared< gen::Circle >( gen::ADV( 0.0 ), gen::ADV( 0.0 ), gen::ADV( 1.0 ), "Constant 1" );
        std::shared_ptr< gen::Field > tConstant2 = std::make_shared< gen::Circle >( gen::ADV( 1.0 ), gen::ADV( 1.0 ), gen::ADV( 2.0 ), "Constant 2" );
        gen::Summed_Fields            tConstantSum( Vector< std::shared_ptr< gen::Field > >( { tConstant1, tConstant2 } ) );
        CHECK( not tConstantSum.has_advs() );

        Vector< Matrix< DDRMat > > tPoints = { { { 0.0, 0.0 } }, { { 1.0, 1.0 } }, { { 2.5, -1.0 } } };

        for ( uint iPoint = 0; iPoint < tPoints.size(); iPoint++ )
        {
            const Matrix< DDRMat >& tPoint = tPoints( iPoint );

            // Values add
            real tExpectedValue = tCircle1->get_field_value( 0, tPoint ) + tCircle2->get_field_value( 0, tPoint );
            CHECK( tSummed.get_field_value( 0, tPoint ) == Approx( tExpectedValue ) );

            // Determining ADV IDs concatenate in child order
            Vector< sint > tIDs1 = tCircle1->get_determining_adv_ids( 0, tPoint );
            Vector< sint > tIDs2 = tCircle2->get_determining_adv_ids( 0, tPoint );
            Vector< sint > tIDs  = tSummed.get_determining_adv_ids( 0, tPoint );
            REQUIRE( tIDs.size() == tIDs1.size() + tIDs2.size() );
            for ( uint iID = 0; iID < tIDs1.size(); iID++ )
            {
                CHECK( tIDs( iID ) == tIDs1( iID ) );
            }
            for ( uint iID = 0; iID < tIDs2.size(); iID++ )
            {
                CHECK( tIDs( tIDs1.size() + iID ) == tIDs2( iID ) );
            }

            // ADV sensitivities concatenate in child order
            Matrix< DDRMat > tSens1 = tCircle1->get_dfield_dadvs( 0, tPoint );
            Matrix< DDRMat > tSens2 = tCircle2->get_dfield_dadvs( 0, tPoint );
            Matrix< DDRMat > tSens  = tSummed.get_dfield_dadvs( 0, tPoint );
            REQUIRE( tSens.numel() == tSens1.numel() + tSens2.numel() );
            REQUIRE( tSens.numel() == tIDs.size() );
            for ( uint iEntry = 0; iEntry < tSens1.numel(); iEntry++ )
            {
                CHECK( tSens( iEntry ) == Approx( tSens1( iEntry ) ) );
            }
            for ( uint iEntry = 0; iEntry < tSens2.numel(); iEntry++ )
            {
                CHECK( tSens( tSens1.numel() + iEntry ) == Approx( tSens2( iEntry ) ) );
            }

            // Coordinate sensitivities sum
            Matrix< DDRMat > tDCoord1( 1, 2 );
            Matrix< DDRMat > tDCoord2( 1, 2 );
            Matrix< DDRMat > tDCoord( 1, 2 );
            tCircle1->get_dfield_dcoordinates( 0, tPoint, tDCoord1 );
            tCircle2->get_dfield_dcoordinates( 0, tPoint, tDCoord2 );
            tSummed.get_dfield_dcoordinates( 0, tPoint, tDCoord );
            REQUIRE( tDCoord.numel() == tDCoord1.numel() );
            for ( uint iEntry = 0; iEntry < tDCoord.numel(); iEntry++ )
            {
                CHECK( tDCoord( iEntry ) == Approx( tDCoord1( iEntry ) + tDCoord2( iEntry ) ) );
            }
        }

        // Hand-computed check at (1,1): circle1 = sqrt(0.25+0)-1 = -0.5, circle2 = sqrt(1+0.5625)-1.0
        CHECK( tSummed.get_field_value( 0, tPoints( 1 ) ) == Approx( -0.5 + std::sqrt( 1.0 + 0.5625 ) - 1.0 ) );

        // Remeshing of a summed design is unsupported
        CHECK( tSummed.get_mtk_field() == nullptr );

        // At least one field is required
        Vector< std::shared_ptr< gen::Field > > tNoFields;
        CHECK_THROWS( gen::Summed_Fields( tNoFields ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Combined Field", "[gen], [field], [combined field]" )
    {
        // Design variable for x-component of circle centers, which will be shared.
        Design_Variable tCenterX( 0.0, 0.0, 0.0 );

        // Set up 2 circles
        Submodule_Parameter_Lists tParameterLists( "FIELDS" );
        tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
        tParameterLists( 0 ).set( "center_x", tCenterX );
        tParameterLists( 0 ).set( "center_y", 1.0, 1.0, 1.0 );
        tParameterLists( 0 ).set( "radius", 1.0, 1.0, 1.0 );
        tParameterLists( 0 ).set( "name", "Circle 1" );

        tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
        tParameterLists( 1 ).set( "center_x", tCenterX );
        tParameterLists( 1 ).set( "center_y", 2.0, 2.0, 2.0 );
        tParameterLists( 1 ).set( "radius", 2.0, 2.0, 2.0 );
        tParameterLists( 1 ).set( "name", "Circle 2" );

        tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
        tParameterLists( 2 ).set( "dependencies", "Circle 1", "Circle 2" );

        // Create combined fields
        ADV_Manager tADVManager;
        Design_Factory                      tDesignFactory( tParameterLists, tADVManager );
        Vector< std::shared_ptr< Geometry > > tGeometries = tDesignFactory.get_geometries();

        // Should be only one total geometry
        REQUIRE( tGeometries.size() == 1 );
        std::shared_ptr< Level_Set_Geometry > tCombinedField = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometries( 0 ) );

        // Set coordinates for checking
        Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
        Matrix< DDRMat > tCoordinates2 = { { 2.0, 2.0 } };

        // Check field values
        CHECK( tCombinedField->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values TODO determining IDs
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -sqrt( 2.0 ) / 2.0, sqrt( 2.0 ) / 2.0, -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );

        // Change ADVs and coordinates
        tADVManager.mADVs( 0 ) = 1.0;
        tADVManager.mADVs( 3 ) = 2.0;
        tADVManager.mADVs( 4 ) = 3.0;
        tCoordinates0( 0 ) = 1.0;
        tCoordinates0( 1 ) = -1.0;
        tCoordinates1( 0 ) = 3.0;
        tCoordinates1( 1 ) = 1.0;
        tCoordinates2( 0 ) = 4.0;
        tCoordinates2( 1 ) = 2.0;

        // Check field values
        CHECK( tCombinedField->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 5.0 ) - 3.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates2 ) == Approx( 0.0 ) );

        // Check sensitivity values
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates0 ), Matrix< DDRMat >( { { 0.0, 1.0, -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates1 ), Matrix< DDRMat >( { { -2.0 / sqrt( 5.0 ), 1.0 / sqrt( 5.0 ), -1.0 } } ), );
        CHECK_EQUAL( tCombinedField->get_dfield_dadvs( 0, tCoordinates2 ), Matrix< DDRMat >( { { -1.0, 0.0, -1.0 } } ), );
    }

    //--------------------------------------------------------------------------------------------------------------

    // Regression MB-009 (moris/doc/internal/BUG_LEDGER.md): a geometry listed BEFORE the fields it depends on must be
    // deferred to a later factory pass, not rejected as an unrecognized geometry type.
    TEST_CASE( "Combined Field Declared Before Its Fields", "[gen], [field], [combined field]" )
    {
        Submodule_Parameter_Lists tParameterLists( "FIELDS" );
        tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
        tParameterLists( 0 ).set( "dependencies", "Circle 1", "Circle 2" );
        tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
        tParameterLists( 1 ).set( "center_x", 0.0 );
        tParameterLists( 1 ).set( "center_y", 1.0 );
        tParameterLists( 1 ).set( "radius", 1.0 );
        tParameterLists( 1 ).set( "name", "Circle 1" );
        tParameterLists.add_parameter_list( prm::create_field_parameter_list( Field_Type::CIRCLE ) );
        tParameterLists( 2 ).set( "center_x", 0.0 );
        tParameterLists( 2 ).set( "center_y", 2.0 );
        tParameterLists( 2 ).set( "radius", 2.0 );
        tParameterLists( 2 ).set( "name", "Circle 2" );
        tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
        tParameterLists( 3 ).set( "name", "last" );
        tParameterLists( 3 ).set( "radius", 1.0 );

        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tParameterLists, tADVManager );
        Vector< std::shared_ptr< Geometry > > tGeometries = tDesignFactory.get_geometries();

        // the geometries keep their order, which the phase table counts on
        REQUIRE( tGeometries.size() == 2 );
        CHECK( tGeometries( 1 )->get_name() == "last" );
        std::shared_ptr< Level_Set_Geometry > tCombinedField = std::dynamic_pointer_cast< Level_Set_Geometry >( tGeometries( 0 ) );
        REQUIRE( tCombinedField != nullptr );

        // same values as "Combined Field": min of the two circle fields
        Matrix< DDRMat > tCoordinates0 = { { 0.0, 0.0 } };
        Matrix< DDRMat > tCoordinates1 = { { 1.0, 1.0 } };
        CHECK( tCombinedField->get_field_value( 0, tCoordinates0 ) == Approx( 0.0 ) );
        CHECK( tCombinedField->get_field_value( 0, tCoordinates1 ) == Approx( sqrt( 2.0 ) - 2.0 ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Field Array", "[gen], [field], [field array]" )
    {
        SECTION( "Circle Field Array (Number)" )
        {
            for ( bool tUseADVs : { false, true } )
            {
                // Create swiss cheese
                Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_field_array_parameter_list( gen::Field_Type::CIRCLE ) );
                tFieldParameterLists.set( "lower_bound_x", -2.0 );
                tFieldParameterLists.set( "upper_bound_x", 2.0 );
                tFieldParameterLists.set( "lower_bound_y", -1.0 );
                tFieldParameterLists.set( "upper_bound_y", 1.0 );
                tFieldParameterLists.set( "number_of_fields_x", 3 );
                tFieldParameterLists.set( "number_of_fields_y", 5 );
                tFieldParameterLists.set( "offset_per_row_x", 1.0 );
                if ( tUseADVs )
                {
                    tFieldParameterLists.set( "radius", 0.1, 0.1, 0.1 );
                }
                else
                {
                    tFieldParameterLists.set( "radius", 0.1 );
                }

                // Create swiss cheese
                ADV_Manager tADVManager;
                Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
                std::shared_ptr< Level_Set_Geometry > tSwissCheese = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

                // Radii to check
                Vector< real > tRadii;
                if ( tUseADVs )
                {
                    tRadii = { 0.1, 0.15, 0.2 };
                }
                else
                {
                    tRadii = { 0.1 };
                }

                // Check holes
                for ( real tR : tRadii )
                {
                    if ( tUseADVs )
                    {
                        tADVManager.mADVs( 0 ) = tR;
                    }
                    check_swiss_cheese( tSwissCheese, -2.0, -1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, -1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, -2.0, 0.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, -1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, -2.0, 1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, -1.0, -1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, -1.0, 0.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, -1.0, 1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 0.0, 0.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 1.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 0.0, 1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 1.0, -1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 1.0, 0.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -0.5, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 1.0, 1.0, tR, tR, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -1.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 3.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 2.0, 0.0, tR, tR );
                    check_swiss_cheese( tSwissCheese, 3.0, -0.5, tR, tR );
                    check_swiss_cheese( tSwissCheese, 2.0, 1.0, tR, tR );
                }
            }
        }

        SECTION( "Superellipse Field Array (Spacing)" )
        {
            // Create swiss cheese
            Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_field_array_parameter_list( gen::Field_Type::SUPERELLIPSE ) );
            tFieldParameterLists.set( "semidiameter_x", 0.2, 0.25, 0.3 );
            tFieldParameterLists.set( "semidiameter_y", 0.75, 1.0, 1.25 );
            tFieldParameterLists.set( "exponent", 4.0 );
            tFieldParameterLists.set( "lower_bound_x", -3.0 );
            tFieldParameterLists.set( "upper_bound_x", 3.0 );
            tFieldParameterLists.set( "lower_bound_y", -1.0 );
            tFieldParameterLists.set( "upper_bound_y", 1.0 );
            tFieldParameterLists.set( "minimum_spacing_x", 0.9 );
            tFieldParameterLists.set( "minimum_spacing_y", 2.5 );

            // Create swiss cheese
            ADV_Manager tADVManager;
            Design_Factory                        tDesignFactory( tFieldParameterLists, tADVManager );
            std::shared_ptr< Level_Set_Geometry > tSwissCheese = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

            // Check holes
            for ( real tSemiDX : { 0.2, 0.3 } )
            {
                for ( real tSemiDY : { 0.75, 1.25 } )
                {
                    tADVManager.mADVs( 0 ) = tSemiDX;
                    tADVManager.mADVs( 1 ) = tSemiDY;
                    check_swiss_cheese( tSwissCheese, -3.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -3.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, -3.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -2.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -2.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, -2.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -1.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, -1.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, -1.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 0.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 0.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 0.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 1.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 1.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 1.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 2.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 2.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 2.0, 1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 3.0, -1.0, tSemiDX, tSemiDY, false );
                    check_swiss_cheese( tSwissCheese, 3.0, 0.0, tSemiDX, tSemiDY );
                    check_swiss_cheese( tSwissCheese, 3.0, 1.0, tSemiDX, tSemiDY, false );
                }
            }
        }

        SECTION( "Superellipsoid Field Array (Number + Spacing)" )
        {
            // Create swiss cheese
            Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        tFieldParameterLists.add_parameter_list( prm::create_field_array_parameter_list( gen::Field_Type::SUPERELLIPSOID ) );
            tFieldParameterLists.set( "semidiameter_x", 0.2 );
            tFieldParameterLists.set( "semidiameter_y", 0.4 );
            tFieldParameterLists.set( "semidiameter_z", 0.6 );
            tFieldParameterLists.set( "exponent", 4.0 );
            tFieldParameterLists.set( "lower_bound_x", 1.0 );
            tFieldParameterLists.set( "upper_bound_x", 2.0 );
            tFieldParameterLists.set( "lower_bound_y", -2.0 );
            tFieldParameterLists.set( "upper_bound_y", 2.0 );
            tFieldParameterLists.set( "lower_bound_z", -3.0 );
            tFieldParameterLists.set( "upper_bound_z", 3.0 );
            tFieldParameterLists.set( "number_of_fields_x", 2 );
            tFieldParameterLists.set( "number_of_fields_y", 5 );
            tFieldParameterLists.set( "minimum_spacing_y", 1.4 );
            tFieldParameterLists.set( "number_of_fields_z", 5 );
            tFieldParameterLists.set( "minimum_spacing_z", 1.4 );
            tFieldParameterLists.set( "offset_per_row_y", 0.1 );
            tFieldParameterLists.set( "offset_per_row_z", -0.1 );

            // Create swiss cheese
            ADV_Manager tADVManager;
            Design_Factory tDesignFactory( tFieldParameterLists, tADVManager );
            std::shared_ptr< Level_Set_Geometry > tSwissCheese = std::dynamic_pointer_cast< Level_Set_Geometry >( tDesignFactory.get_geometries()( 0 ) );

            // Check holes
            for ( real iZOffset : { 0.0, -0.1 } )
            {
                real tXValue = 1.0 - 10 * iZOffset;
                check_swiss_cheese( tSwissCheese, tXValue, -2.0, -3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.9, -1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.8, 0.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.7, 1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.6, 3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, -1.0, -3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.9, -1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.8, 0.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.7, 1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, -0.6, 3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 0.0, -3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.1, -1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.2, 0.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.3, 1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 0.4, 3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 1.0, -3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.1, -1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.2, 0.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.3, 1.5 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 1.4, 3.0 + iZOffset, 0.2, 0.4, 0.6, false );
                check_swiss_cheese( tSwissCheese, tXValue, 2.0, -3.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.1, -1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.2, 0.0 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.3, 1.5 + iZOffset, 0.2, 0.4, 0.6 );
                check_swiss_cheese( tSwissCheese, tXValue, 2.4, 3.0 + iZOffset, 0.2, 0.4, 0.6 );
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            bool                                         aCheck )
    {
        if ( aCheck )
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter } } ) == Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
        }
        else
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter } } ) != Approx( 0.0 ).margin( 1000.0 * MORIS_REAL_EPS ) );
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    void
    check_swiss_cheese(
            const std::shared_ptr< Level_Set_Geometry >& aSwissCheese,
            real                                         aXCenter,
            real                                         aYCenter,
            real                                         aZCenter,
            real                                         aXSemidiameter,
            real                                         aYSemidiameter,
            real                                         aZSemidiameter,
            bool                                         aCheck )
    {
        if ( aCheck )
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter, aZCenter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter + aZSemidiameter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter - aZSemidiameter } } ) == Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
        }
        else
        {
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter + aXSemidiameter, aYCenter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter - aXSemidiameter, aYCenter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter + aYSemidiameter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter - aYSemidiameter, aZCenter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter + aZSemidiameter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
            CHECK( aSwissCheese->get_field_value( 0, { { aXCenter, aYCenter, aZCenter - aZSemidiameter } } ) != Approx( 0.0 ).margin( 100.0 * MORIS_REAL_EPS ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------
    TEST_CASE( "Design variable IDs beyond 256", "[gen], [design_variable], [MB-029]" )
    {
        // MB-029 (first cited as MB-017): Design_Variable IDs were stored as char, so more than ~250 variables aliased onto one ADV
        const uint tNumberOfVariables = 300;

        // Create distinct, non-constant design variables
        Vector< Design_Variable > tVariables;
        for ( uint iVariable = 0; iVariable < tNumberOfVariables; iVariable++ )
        {
            const real tOffset = static_cast< real >( iVariable );
            tVariables.push_back( Design_Variable( -1.0 - tOffset, 0.5 + tOffset, 2.0 + tOffset ) );
        }

        // Register IDs in the same way the design factory does, then finalize
        gen::ADV_Manager tADVManager;
        Vector< decltype( tVariables( 0 ).get_id() ) > tIDs;
        for ( uint iVariable = 0; iVariable < tNumberOfVariables; iVariable++ )
        {
            tIDs.push_back( tVariables( iVariable ).get_id() );
        }
        tADVManager.register_parameter_ids( tIDs );
        tADVManager.finalize_parameter_ids();

        // Create ADVs
        Vector< gen::ADV > tADVs;
        for ( uint iVariable = 0; iVariable < tNumberOfVariables; iVariable++ )
        {
            tADVs.push_back( tADVManager.create_adv( tVariables( iVariable ) ) );
        }

        // All 300 variables must give distinct ADVs with the right values and bounds
        REQUIRE( tADVManager.mADVs.size() == tNumberOfVariables );
        REQUIRE( tADVManager.mLowerBounds.size() == tNumberOfVariables );
        REQUIRE( tADVManager.mUpperBounds.size() == tNumberOfVariables );
        for ( uint iVariable = 0; iVariable < tNumberOfVariables; iVariable++ )
        {
            const real tOffset = static_cast< real >( iVariable );
            CHECK( tADVs( iVariable ).get_value() == Approx( 0.5 + tOffset ) );
            CHECK( tADVManager.mADVs( iVariable ) == Approx( 0.5 + tOffset ) );
            CHECK( tADVManager.mLowerBounds( iVariable ) == Approx( -1.0 - tOffset ) );
            CHECK( tADVManager.mUpperBounds( iVariable ) == Approx( 2.0 + tOffset ) );
        }

        // Intended sharing: the same Design_Variable object still aliases a single ADV
        gen::ADV_Manager tSharedManager;
        Design_Variable  tShared( 0.0, 1.0, 2.0 );
        tSharedManager.register_parameter_ids( { tShared.get_id() } );
        tSharedManager.finalize_parameter_ids();
        gen::ADV tFirst  = tSharedManager.create_adv( tShared );
        gen::ADV tSecond = tSharedManager.create_adv( tShared );
        CHECK( tSharedManager.mADVs.size() == 1 );
        CHECK( tFirst.get_id() == tSecond.get_id() );
    }

    //--------------------------------------------------------------------------------------------------------------

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Distance to named faces of an object", "[gen], [field], [distance field], [sdf faces]" )
    {
        // Unit cube with names for two of its sides
        const std::string tPath = "distance_to_faces_" + std::to_string( par_rank() ) + ".obj";
        {
            std::ofstream tFile( tPath );
            tFile << "v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\n"
                     "f 1 4 3 2\nf 5 6 7 8\nf 1 2 6 5\nf 3 4 8 7\n"
                     "g wall\nf 4 1 5 8\ng end\nf 2 3 7 6\n";
        }

        const auto tValue = [ & ]( const Vector< std::string >& aFaces, real aShift, real aBand, const Matrix< DDRMat >& aPoint ) {
            ADV_Manager    tADVManager;
            Parameter_List tParameters = prm::create_level_set_geometry_parameter_list( gen::Field_Type::SIGNED_DISTANCE_OBJECT );
            tParameters.set( "sdf_object_path", tPath );
            tParameters.set( "sdf_faces", aFaces );
            tParameters.set( "sdf_shift", aShift );
            tParameters.set( "sdf_band", aBand );
            return create_field( tParameters, tADVManager )->get_field_value( 0, aPoint );
        };

        const Matrix< DDRMat > tInside  = { { 0.3, 0.4, 0.45 } };
        const Matrix< DDRMat > tOutside = { { -0.3, 0.4, 1.4 } };

        // the whole object, negative inside
        CHECK( tValue( {}, 0.0, 0.0, tInside ) == Approx( -0.3 ) );
        CHECK( tValue( {}, 0.1, 0.0, tOutside ) == Approx( 0.6 ) );

        // some faces, positive on both sides. The closest point to the second one is on the edge of the wall.
        CHECK( tValue( { "wall" }, 0.0, 0.0, tInside ) == Approx( 0.3 ) );
        CHECK( tValue( { "end" }, 0.0, 0.0, tInside ) == Approx( 0.7 ) );
        CHECK( tValue( { "end", "wall" }, -0.4, 0.0, tInside ) == Approx( -0.1 ) );
        CHECK( tValue( { "wall" }, 0.0, 0.0, tOutside ) == Approx( 0.5 ) );

        // limited values
        CHECK( tValue( {}, 0.1, 0.25, tOutside ) == Approx( 0.25 ) );
        CHECK( tValue( {}, 0.1, 0.25, tInside ) == Approx( -0.2 ) );
        CHECK( tValue( {}, 0.0, 0.25, tInside ) == Approx( -0.25 ) );

        CHECK_THROWS( tValue( { "door" }, 0.0, 0.0, tInside ) );
        CHECK_THROWS( tValue( {}, 0.0, -1.0, tInside ) );

        // a combined field next to a surface mesh, which has no field
        Submodule_Parameter_Lists tParameterLists( "GEOMETRIES" );
        tParameterLists.add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
        tParameterLists.set( "file_path", tPath );
        tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::SIGNED_DISTANCE_OBJECT ) );
        tParameterLists.set( "name", "layer" );
        tParameterLists.set( "sdf_object_path", tPath );
        tParameterLists.set( "sdf_faces", "wall" );
        tParameterLists.set( "sdf_shift", -0.4 );
        tParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
        tParameterLists.set( "dependencies", "layer" );

        ADV_Manager                           tADVManager;
        Design_Factory                        tDesignFactory( tParameterLists, tADVManager );
        Vector< std::shared_ptr< Geometry > > tGeometries = tDesignFactory.get_geometries();
        REQUIRE( tGeometries.size() == 3 );
        tGeometries( 2 )->update_dependencies( { tGeometries( 0 ), tGeometries( 1 ), tGeometries( 2 ) } );
        CHECK( tGeometries( 2 )->get_field()->get_field_value( 0, tInside ) == Approx( -0.1 ) );

        std::remove( tPath.c_str() );
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
