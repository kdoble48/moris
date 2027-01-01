/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Crisp_Edges.cpp
 *
 * Decomposes a mesh of 2 x 2 x 2 cells with shapes that have flat faces. With crisp edges, the volume of the integration mesh is
 * exact, because all edges and corners are resolved.
 *
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numeric>

#include "catch.hpp"

#include "cl_GEN_ADV_Manager.hpp"
#include "cl_GEN_Combined_Fields.hpp"
#include "cl_GEN_Scaled_Field.hpp"
#include "cl_GEN_Signed_Distance_Field.hpp"
#include "cl_GEN_User_Defined_Field.hpp"
#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#include "fn_GEN_create_field.hpp"
#include "cl_XTK_Cut_Pathology_Harness.hpp"

namespace moris::xtk
{
    using namespace cut_pathology_test;

    /**
     * Unit cube with a few cells in each direction. With 2 cells, shapes around the center cut all of them, so the whole domain is decomposed.
     */
    struct Crisp_Edge_Mesh
    {
        hmr::Parameters                                mParameters;
        std::unique_ptr< hmr::HMR >                    mHMR;
        std::unique_ptr< hmr::Interpolation_Mesh_HMR > mMesh;

        explicit Crisp_Edge_Mesh( uint aNumCells = 2 )
        {
            mParameters.set_number_of_elements_per_dimension( { aNumCells, aNumCells, aNumCells } );
            mParameters.set_domain_dimensions( { 1.0, 1.0, 1.0 } );
            mParameters.set_domain_offset( { 0.0, 0.0, 0.0 } );
            mParameters.set_bspline_truncation( true );
            mParameters.set_lagrange_orders( { 1 } );
            mParameters.set_lagrange_patterns( { 0 } );
            mParameters.set_bspline_orders( { 1 } );
            mParameters.set_bspline_patterns( { 0 } );
            mParameters.set_create_side_sets( true );

            mHMR = std::make_unique< hmr::HMR >( mParameters );
            mHMR->finalize();
            mMesh.reset( mHMR->create_interpolation_mesh( 0 ) );
        }
    };

    // ----------------------------------------------------------------------------------

    static std::shared_ptr< gen::Field >
    create_shape(
            gen::Field_Type                                 aType,
            const Vector< std::pair< std::string, real > >& aValues )
    {
        gen::ADV_Manager tADVManager( 0 );
        Parameter_List   tParameterList = prm::create_field_parameter_list( aType );
        for ( const auto& iValue : aValues )
        {
            tParameterList.set( iValue.first, iValue.second );
        }
        return create_field( tParameterList, tADVManager );
    }

    // ----------------------------------------------------------------------------------

    static std::shared_ptr< gen::Field >
    create_box( const Vector< std::pair< std::string, real > >& aValues )
    {
        return create_shape( gen::Field_Type::BOX, aValues );
    }

    // ----------------------------------------------------------------------------------

    static std::shared_ptr< gen::Field >
    create_plane(
            const Vector< real >& aPoint,
            const Vector< real >& aNormal )
    {
        // Distances have the same scale for all planes
        const real       tLength = std::sqrt( aNormal( 0 ) * aNormal( 0 ) + aNormal( 1 ) * aNormal( 1 ) + aNormal( 2 ) * aNormal( 2 ) );
        gen::ADV_Manager tADVManager( 0 );
        Parameter_List   tParameterList = prm::create_field_parameter_list( gen::Field_Type::PLANE );
        tParameterList.set( "center_x", aPoint( 0 ) );
        tParameterList.set( "center_y", aPoint( 1 ) );
        tParameterList.set( "center_z", aPoint( 2 ) );
        tParameterList.set( "normal_x", aNormal( 0 ) / tLength );
        tParameterList.set( "normal_y", aNormal( 1 ) / tLength );
        tParameterList.set( "normal_z", aNormal( 2 ) / tLength );
        return create_field( tParameterList, tADVManager );
    }

    // ----------------------------------------------------------------------------------

    // Number of times that a side of a box below was evaluated
    static uint gNumSideEvaluations = 0;

    /**
     * Side of a tilted box of 0.31 x 0.43 x 0.36, as a user-defined function. Many inputs avoid the value zero like this.
     *
     * @param aCoordinates Point
     * @param aVariables Coordinates of the center of the box, and factor on its size
     * @return Distance
     */
    template< uint Side >
    static real
    box_side(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aVariables )
    {
        gNumSideEvaluations++;
        const real tDirections[ 3 ][ 3 ] = { { 0.36, 0.48, -0.8 }, { -0.8, 0.6, 0.0 }, { 0.48, 0.64, 0.6 } };
        const real tSizes[ 3 ]           = { 0.31, 0.43, 0.36 };

        real tDistance = 0.0;
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            tDistance += tDirections[ Side / 2 ][ iDimension ] * ( aCoordinates( iDimension ) - aVariables( iDimension ) );
        }
        tDistance = ( Side % 2 == 0 ? tDistance : -tDistance ) - 0.5 * aVariables( 3 ) * tSizes[ Side / 2 ];
        return std::abs( tDistance ) < 1.0e-8 ? 1.0e-8 : tDistance;
    }

    /**
     * Creates the box with the sides above.
     *
     * @param aCenter Coordinates of its center
     * @param aFactor Factor on its size
     * @return Field
     */
    static std::shared_ptr< gen::Field >
    create_box_from_sides(
            const Vector< real >& aCenter,
            real                  aFactor )
    {
        const Vector< gen::ADV > tVariables = { gen::ADV( aCenter( 0 ) ), gen::ADV( aCenter( 1 ) ), gen::ADV( aCenter( 2 ) ), gen::ADV( aFactor ) };
        return std::make_shared< gen::Combined_Fields >(
                Vector< std::shared_ptr< gen::Field > >{
                        std::make_shared< gen::User_Defined_Field >( &box_side< 0 >, tVariables ),
                        std::make_shared< gen::User_Defined_Field >( &box_side< 1 >, tVariables ),
                        std::make_shared< gen::User_Defined_Field >( &box_side< 2 >, tVariables ),
                        std::make_shared< gen::User_Defined_Field >( &box_side< 3 >, tVariables ),
                        std::make_shared< gen::User_Defined_Field >( &box_side< 4 >, tVariables ),
                        std::make_shared< gen::User_Defined_Field >( &box_side< 5 >, tVariables ) },
                false );
    }

    // ----------------------------------------------------------------------------------

    static std::shared_ptr< gen::Geometry >
    create_level_set(
            const std::shared_ptr< gen::Field >& aField,
            bool                                 aCrispEdges )
    {
        gen::Level_Set_Parameters tParameters;
        tParameters.mCrispEdges = aCrispEdges;
        return std::make_shared< gen::Level_Set_Geometry >( aField, tParameters );
    }

    // ----------------------------------------------------------------------------------

    static void
    check_decomposition( const Case_Result& aResult )
    {
        INFO( aResult.mMessage );
        REQUIRE_FALSE( aResult.mThrew );
        CHECK( aResult.mTotalVolume == Approx( 1.0 ) );
        CHECK( aResult.mNumNonPositive == 0 );
        CHECK( aResult.mNumNoPhase == 0 );
        CHECK( aResult.mNumMixedSign == 0 );
        CHECK( aResult.mNumBadFacets == 0 );
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK crisp edges", "[XTK][XTK_Crisp_Edges]" )
    {
        if ( par_size() > 1 )
        {
            return;
        }
        Crisp_Edge_Mesh tMesh;

        // Tilted box, whose faces are not parallel to any grid plane
        const Vector< std::pair< std::string, real > > tTilted = {
            { "center_x", 0.51 }, { "center_y", 0.48 }, { "center_z", 0.53 }, { "axis_x", 0.2 }, { "axis_y", 0.1 }, { "axis_z", 1.0 }, { "rotation", 0.3 }, { "size_x", 0.52 }, { "size_y", 0.47 }, { "size_z", 0.55 }
        };
        const real tBoxVolume = 0.52 * 0.47 * 0.55;

        SECTION( "Box" )
        {
            Case_Result tCrisp = decompose_case( tMesh.mMesh.get(), { create_level_set( create_box( tTilted ), true ) } );
            check_decomposition( tCrisp );
            CHECK( tCrisp.mNegativeVolume( 0 ) == Approx( tBoxVolume ).epsilon( 1.0e-7 ) );

            // Without crisp edges, edges and corners are cut off
            Case_Result tDefault = decompose_case( tMesh.mMesh.get(), { create_level_set( create_box( tTilted ), false ) } );
            check_decomposition( tDefault );
            CHECK( tDefault.mNegativeVolume( 0 ) < 0.98 * tBoxVolume );
        }

        SECTION( "Union with a reentrant edge" )
        {
            // L-shape from two boxes, which are flush on two sides. It does not cut all cells of this mesh, so facets next to uncut cells
            // have one cell, and are not checked here.
            Crisp_Edge_Mesh               tFinerMesh( 3 );
            std::shared_ptr< gen::Field > tFirst  = create_box( { { "center_x", 0.5 }, { "center_y", 0.36 }, { "center_z", 0.49 }, { "size_x", 0.62 }, { "size_y", 0.22 }, { "size_z", 0.44 } } );
            std::shared_ptr< gen::Field > tSecond = create_box( { { "center_x", 0.31 }, { "center_y", 0.51 }, { "center_z", 0.51 }, { "size_x", 0.24 }, { "size_y", 0.52 }, { "size_z", 0.56 } } );
            auto                          tUnion  = std::make_shared< gen::Combined_Fields >( Vector< std::shared_ptr< gen::Field > >{ tFirst, tSecond } );
            Case_Result                   tResult = decompose_case( tFinerMesh.mMesh.get(), { create_level_set( tUnion, true ) } );
            INFO( tResult.mMessage );
            REQUIRE_FALSE( tResult.mThrew );
            CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
            CHECK( tResult.mNumNonPositive == 0 );
            CHECK( tResult.mNumMixedSign == 0 );
            CHECK( tResult.mNegativeVolume( 0 ) == Approx( 0.62 * 0.22 * 0.44 + 0.24 * 0.52 * 0.56 - 0.24 * 0.22 * 0.44 ).epsilon( 1.0e-7 ) );
        }

        SECTION( "Corners that reach a little into a cell" )
        {
            Crisp_Edge_Mesh tFinerMesh( 4 );
            for ( uint iPosition = 0; iPosition < 8; iPosition++ )
            {
                CAPTURE( iPosition );
                std::shared_ptr< gen::Field > tBox    = create_box( { { "center_x", 0.47 + 0.009 * iPosition }, { "center_y", 0.52 - 0.007 * iPosition }, { "center_z", 0.46 + 0.011 * iPosition }, { "axis_x", 0.6 }, { "axis_y", -0.4 }, { "axis_z", 1.0 }, { "rotation", 0.7 }, { "size_x", 0.31 }, { "size_y", 0.43 }, { "size_z", 0.36 } } );
                Case_Result                   tResult = decompose_case( tFinerMesh.mMesh.get(), { create_level_set( tBox, true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                CHECK( tResult.mNumNonPositive == 0 );
                CHECK( tResult.mNumMixedSign == 0 );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( 0.31 * 0.43 * 0.36 ).epsilon( 1.0e-10 ) );
            }
        }

        SECTION( "Sides that are never exactly zero" )
        {
            Crisp_Edge_Mesh tFinerMesh( 4 );
            for ( uint iPosition = 0; iPosition < 8; iPosition++ )
            {
                CAPTURE( iPosition );
                auto        tBox    = create_box_from_sides( { 0.47 + 0.009 * iPosition, 0.52 - 0.007 * iPosition, 0.46 + 0.011 * iPosition }, 1.0 );
                Case_Result tResult = decompose_case( tFinerMesh.mMesh.get(), { create_level_set( tBox, true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                CHECK( tResult.mNumMixedSign == 0 );
                // The surface of these sides is 1e-8 further inside
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( 0.31 * 0.43 * 0.36 ).epsilon( 1.0e-6 ) );
            }
        }

        SECTION( "Box smaller than a cell, away from all corners of cells" )
        {
            Crisp_Edge_Mesh               tFinerMesh( 4 );
            std::shared_ptr< gen::Field > tBox    = create_box( { { "center_x", 0.42 }, { "center_y", 0.54 }, { "center_z", 0.41 }, { "axis_x", 0.6 }, { "axis_y", -0.4 }, { "axis_z", 1.0 }, { "rotation", 0.7 }, { "size_x", 0.06 }, { "size_y", 0.08 }, { "size_z", 0.07 } } );
            Case_Result                   tResult = decompose_case( tFinerMesh.mMesh.get(), { create_level_set( tBox, true ) } );
            INFO( tResult.mMessage );
            REQUIRE_FALSE( tResult.mThrew );
            CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
            CHECK( tResult.mNumNonPositive == 0 );
            CHECK( tResult.mNumMixedSign == 0 );
            CHECK( tResult.mNegativeVolume( 0 ) == Approx( 0.06 * 0.08 * 0.07 ).epsilon( 1.0e-10 ) );
        }

        SECTION( "Small ridge in the middle of a cell" )
        {
            // Plate whose top is just below the center plane of the mesh, and a roof on it whose ridge is just above
            Crisp_Edge_Mesh               tFinerMesh( 4 );
            const real                    tTop    = 0.48;
            const real                    tHeight = 0.05;
            const real                    tSlope  = 0.8;
            std::shared_ptr< gen::Field > tPlate  = create_box( { { "center_x", 0.5 }, { "center_y", 0.5 }, { "center_z", 0.5 * ( tTop + 0.13 ) }, { "size_x", 0.83 }, { "size_y", 0.81 }, { "size_z", tTop - 0.13 } } );
            for ( uint iPosition = 0; iPosition < 4; iPosition++ )
            {
                CAPTURE( iPosition );
                const real tX    = 0.58 + 0.02 * iPosition;
                auto       tRoof = std::make_shared< gen::Combined_Fields >(
                        Vector< std::shared_ptr< gen::Field > >{
                                create_plane( { tX, 0.6, tTop + tHeight }, { std::cos( 0.4 ), std::sin( 0.4 ), tSlope } ),
                                create_plane( { tX, 0.6, tTop + tHeight }, { -std::cos( 0.4 ), -std::sin( 0.4 ), tSlope } ),
                                create_plane( { tX - 0.15 * std::sin( 0.4 ), 0.6 + 0.15 * std::cos( 0.4 ), tTop }, { -std::sin( 0.4 ), std::cos( 0.4 ), 0.0 } ),
                                create_plane( { tX + 0.15 * std::sin( 0.4 ), 0.6 - 0.15 * std::cos( 0.4 ), tTop }, { std::sin( 0.4 ), -std::cos( 0.4 ), 0.0 } ),
                                create_plane( { tX, 0.6, tTop - 0.1 }, { 0.0, 0.0, -1.0 } ) },
                        false );
                auto        tUnion  = std::make_shared< gen::Combined_Fields >( Vector< std::shared_ptr< gen::Field > >{ tPlate, tRoof } );
                Case_Result tResult = decompose_case( tFinerMesh.mMesh.get(), { create_level_set( tUnion, true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                CHECK( tResult.mNumNonPositive == 0 );
                CHECK( tResult.mNumMixedSign == 0 );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( 0.83 * 0.81 * ( tTop - 0.13 ) + tSlope * tHeight * tHeight * 0.3 ).epsilon( 1.0e-10 ) );
            }
        }

        SECTION( "Scaled smooth union of boxes" )
        {
            // The boxes are further apart than the blend radius, and scaling a field does not move its surface
            Crisp_Edge_Mesh tFinerMesh( 5 );
            auto            tUnion = std::make_shared< gen::Combined_Fields >(
                    Vector< std::shared_ptr< gen::Field > >{
                            create_box( { { "center_x", 0.28 }, { "center_y", 0.29 }, { "center_z", 0.27 }, { "axis_x", 0.6 }, { "axis_y", -0.4 }, { "axis_z", 1.0 }, { "rotation", 0.7 }, { "size_x", 0.21 }, { "size_y", 0.23 }, { "size_z", 0.16 } } ),
                            create_box( { { "center_x", 0.71 }, { "center_y", 0.73 }, { "center_z", 0.72 }, { "axis_x", 0.6 }, { "axis_y", -0.4 }, { "axis_z", 1.0 }, { "rotation", 0.7 }, { "size_x", 0.21 }, { "size_y", 0.23 }, { "size_z", 0.16 } } ) },
                    true,
                    "",
                    0.02 );
            for ( real iFactor : { 0.001, 1000.0 } )
            {
                CAPTURE( iFactor );
                auto        tScaled = std::make_shared< gen::Scaled_Field >( tUnion, gen::ADV( iFactor ), "" );
                Case_Result tResult = decompose_case( tFinerMesh.mMesh.get(), { create_level_set( tScaled, true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                CHECK( tResult.mNumMixedSign == 0 );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( 2.0 * 0.21 * 0.23 * 0.16 ).epsilon( 1.0e-6 ) );
            }
        }

        SECTION( "Box with sides next to grid planes" )
        {
            Crisp_Edge_Mesh tFineMesh( 4 );
            for ( real iOffset : { 0.0, 1.0e-15, -1.0e-15, 1.0e-9, -1.0e-9, 1.0e-6, -1.0e-6 } )
            {
                const real tSize = 0.5 + iOffset;
                for ( const Vector< real >& iSizes : Vector< Vector< real > >{ { tSize, 0.38, 0.46 }, { 0.46, tSize, 0.38 }, { 0.38, 0.46, tSize }, { tSize, tSize, 0.38 } } )
                {
                    CAPTURE( iOffset, iSizes( 0 ), iSizes( 1 ), iSizes( 2 ) );
                    const Vector< std::pair< std::string, real > > tBox = {
                        { "center_x", 0.5 }, { "center_y", 0.5 }, { "center_z", 0.5 }, { "size_x", iSizes( 0 ) }, { "size_y", iSizes( 1 ) }, { "size_z", iSizes( 2 ) }
                    };
                    Case_Result tResult = decompose_case( tFineMesh.mMesh.get(), { create_level_set( create_box( tBox ), true ) } );
                    INFO( tResult.mMessage );
                    REQUIRE_FALSE( tResult.mThrew );
                    CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                    CHECK( tResult.mNumMixedSign == 0 );
                    CHECK( tResult.mNegativeVolume( 0 ) == Approx( iSizes( 0 ) * iSizes( 1 ) * iSizes( 2 ) ).epsilon( 1.0e-10 ) );
                }
            }
        }

        SECTION( "Side on a grid plane, away from all corners of cells" )
        {
            // The surface has facets on this side only if the cells next to it are cut too
            Crisp_Edge_Mesh tFineMesh( 4 );
            for ( real iHighest : { 1.6, 1.95, 2.0, 2.5, 3.4, 3.0034165010436742 } )
            {
                CAPTURE( iHighest );
                const Vector< real > tSizes  = { 0.25 / 4.0, 0.6 / 4.0, ( iHighest - 1.0 ) / 4.0 };
                Case_Result          tResult = decompose_case( tFineMesh.mMesh.get(), { create_level_set( create_box( { { "center_x", 2.825 / 4.0 }, { "center_y", 1.5 / 4.0 }, { "center_z", 0.5 * ( 1.0 + iHighest ) / 4.0 }, { "size_x", tSizes( 0 ) }, { "size_y", tSizes( 1 ) }, { "size_z", tSizes( 2 ) } } ), true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( tSizes( 0 ) * tSizes( 1 ) * tSizes( 2 ) ).epsilon( 1.0e-10 ) );
                CHECK( tResult.mInterfaceArea == Approx( 2.0 * ( tSizes( 0 ) * tSizes( 1 ) + tSizes( 1 ) * tSizes( 2 ) + tSizes( 2 ) * tSizes( 0 ) ) ).epsilon( 1.0e-10 ) );
            }
        }

        SECTION( "Boxes at the edge of the grid" )
        {
            // From the lowest to the highest corner, in cells
            auto tCreateBox = []( const Vector< real >& aLowest, const Vector< real >& aHighest ) {
                Vector< std::pair< std::string, real > > tBox;
                for ( uint iDimension = 0; iDimension < 3; iDimension++ )
                {
                    const std::string tDimension( 1, "xyz"[ iDimension ] );
                    tBox.push_back( { "center_" + tDimension, 0.1 * ( aLowest( iDimension ) + aHighest( iDimension ) ) } );
                    tBox.push_back( { "size_" + tDimension, 0.2 * ( aHighest( iDimension ) - aLowest( iDimension ) ) } );
                }
                return create_box( tBox );
            };
            auto tCheckVolume = []( const std::shared_ptr< gen::Field >& aField, real aVolume ) {
                Crisp_Edge_Mesh tFineMesh( 5 );
                Case_Result     tResult = decompose_case( tFineMesh.mMesh.get(), { create_level_set( aField, true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mNumMixedSign == 0 );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( aVolume / 125.0 ).epsilon( 1.0e-7 ) );
            };

            for ( real iOffset : { 0.0, 1.0e-12, -1.0e-12, 1.0e-10, -1.0e-10, 1.0e-8, -1.0e-8 } )
            {
                CAPTURE( iOffset );
                tCheckVolume( tCreateBox( { 1.05, -iOffset, 1.0 }, { 2.506, 3.661, 4.0 } ), 1.456 * 3.661 * 3.0 );
                tCheckVolume( tCreateBox( { 1.2, 1.3, 2.892 }, { 2.7, 2.6, 5.0 + iOffset } ), 1.5 * 1.3 * 2.108 );
            }

            // The upper side of the first box is on a grid plane, but not at a corner of a cell, because the second box is there
            tCheckVolume( std::make_shared< gen::Combined_Fields >( Vector< std::shared_ptr< gen::Field > >{
                                  tCreateBox( { 1.0, 1.468, 1.0 }, { 4.0, 3.419, 3.0 } ),
                                  tCreateBox( { 0.566, 1.969, 0.68 }, { 2.038, 4.0, 3.005 } ) } ),
                    3.0 * 1.951 * 2.0 + 1.472 * 2.031 * 2.325 - 1.038 * 1.45 * 2.0 );
        }

        SECTION( "Pocket whose field is much steeper or flatter than the one of the box" )
        {
            // The pocket is open on the upper side of the box. Each row has the factor of its field, the rotation and center of both,
            // the size of the box, and the two sizes and the depth of the pocket.
            Crisp_Edge_Mesh        tFineMesh( 8 );
            const Matrix< DDRMat > tValues = {
                { 50.0, 2.7822, 0.4484, 0.4445, 0.5748, 0.3577, 0.4594, 0.3091, 0.1057, 0.0705, 0.0613 },
                { 0.001, 2.8735, 0.5486, 0.4567, 0.5607, 0.4066, 0.4415, 0.3064, 0.1952, 0.1362, 0.0977 }
            };
            for ( uint iRow = 0; iRow < tValues.n_rows(); iRow++ )
            {
                CAPTURE( iRow );
                auto tValue = [ & ]( uint aColumn ) { return tValues( iRow, aColumn ); };
                auto tBox   = create_box( { { "rotation", tValue( 1 ) }, { "center_x", tValue( 2 ) }, { "center_y", tValue( 3 ) }, { "center_z", tValue( 4 ) }, { "size_x", tValue( 5 ) }, { "size_y", tValue( 6 ) }, { "size_z", tValue( 7 ) } } );
                auto tHole  = create_box( { { "rotation", tValue( 1 ) }, { "center_x", tValue( 2 ) }, { "center_y", tValue( 3 ) }, { "center_z", tValue( 4 ) + tValue( 7 ) - tValue( 10 ) }, { "size_x", tValue( 8 ) }, { "size_y", tValue( 9 ) }, { "size_z", tValue( 7 ) } } );
                auto tShape = std::make_shared< gen::Combined_Fields >( Vector< std::shared_ptr< gen::Field > >{ tBox, std::make_shared< gen::Scaled_Field >( tHole, gen::ADV( -tValue( 0 ) ), "" ) }, false );

                Case_Result tResult = decompose_case( tFineMesh.mMesh.get(), { create_level_set( tShape, true ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                CHECK( tResult.mNumMixedSign == 0 );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( tValue( 5 ) * tValue( 6 ) * tValue( 7 ) - tValue( 8 ) * tValue( 9 ) * tValue( 10 ) ).epsilon( 1.0e-10 ) );
            }
        }

        SECTION( "Cylinder with its axis on a grid line" )
        {
            // The side and the end of a cylinder have the same slope, also in the cells around the axis, where the side has none
            std::shared_ptr< gen::Geometry > tGeometry = create_level_set(
                    create_shape( gen::Field_Type::CYLINDER, { { "center_x", 0.5 }, { "center_y", 0.5 }, { "center_z", 0.5 }, { "radius", 0.25 }, { "height", 0.51 } } ),
                    true );
            for ( uint iCell = 0; iCell < 4; iCell++ )
            {
                CAPTURE( iCell );
                const real       tX       = 0.25 + 0.25 * ( iCell % 2 );
                const real       tY       = 0.25 + 0.25 * ( iCell / 2 );
                Matrix< DDRMat > tCorners = { { tX, tY, 0.0 }, { tX + 0.25, tY, 0.0 }, { tX + 0.25, tY + 0.25, 0.0 }, { tX, tY + 0.25, 0.0 }, { tX, tY, 0.25 }, { tX + 0.25, tY, 0.25 }, { tX + 0.25, tY + 0.25, 0.25 }, { tX, tY + 0.25, 0.25 } };
                Vector< real >   tSlopeRatios( tGeometry->get_num_creases(), 0.0 );
                CHECK( tGeometry->find_creases( tCorners, true, tSlopeRatios ) );
                CHECK( std::count( tSlopeRatios.begin(), tSlopeRatios.end(), 1.0 ) == 1 );
                CHECK( std::accumulate( tSlopeRatios.begin(), tSlopeRatios.end(), 0.0 ) == 1.0 );
            }
        }

        SECTION( "Search next to one of many boxes" )
        {
            // A corner of the first box is in this cell. The other boxes are far away.
            Matrix< DDRMat > tCorners = { { 0.2, 0.0, 0.2 }, { 0.4, 0.0, 0.2 }, { 0.4, 0.2, 0.2 }, { 0.2, 0.2, 0.2 }, { 0.2, 0.0, 0.4 }, { 0.4, 0.0, 0.4 }, { 0.4, 0.2, 0.4 }, { 0.2, 0.2, 0.4 } };
            Vector< uint >   tNumEvaluationsPerBox;
            Vector< uint >   tNumNeeded;
            for ( uint iNumBoxes : { 1, 8 } )
            {
                Vector< std::shared_ptr< gen::Field > > tBoxes;
                for ( uint iBox = 0; iBox < iNumBoxes; iBox++ )
                {
                    tBoxes.push_back( create_box_from_sides( { 0.26 + 0.47 * ( iBox % 2 ), 0.27 + 0.47 * ( iBox / 2 % 2 ), 0.28 + 0.47 * ( iBox / 4 ) }, 0.6 ) );
                }
                std::shared_ptr< gen::Geometry > tGeometry = create_level_set( std::make_shared< gen::Combined_Fields >( tBoxes ), true );
                Vector< real >                   tSlopeRatios( tGeometry->get_num_creases(), 0.0 );
                gNumSideEvaluations = 0;
                CHECK( tGeometry->find_creases( tCorners, true, tSlopeRatios ) );
                tNumEvaluationsPerBox.push_back( gNumSideEvaluations / iNumBoxes );
                tNumNeeded.push_back( std::count( tSlopeRatios.begin(), tSlopeRatios.end(), 1.0 ) );
            }
            CHECK( tNumNeeded( 0 ) > 0 );
            CHECK( tNumNeeded( 1 ) == tNumNeeded( 0 ) );
            CHECK( tNumEvaluationsPerBox( 1 ) <= tNumEvaluationsPerBox( 0 ) );
        }

        SECTION( "Crisp geometry next to an interpolated geometry" )
        {
            // The plane x = 0.52 goes through the box, and is on both sides of it
            const Vector< std::pair< std::string, real > > tStraight = {
                { "center_x", 0.51 }, { "center_y", 0.48 }, { "center_z", 0.53 }, { "size_x", 0.5 }, { "size_y", 0.47 }, { "size_z", 0.55 }
            };
            gCornersA = { -0.52, 0.48, -0.52, 0.48, -0.52, 0.48, -0.52, 0.48 };
            for ( bool iCrispFirst : { true, false } )
            {
                std::shared_ptr< gen::Geometry > tBox       = create_level_set( create_box( tStraight ), true );
                std::shared_ptr< gen::Geometry > tFreeShape = create_geometry( &field_a, Regime::ANALYTIC );
                Case_Result                      tResult    = decompose_case( tMesh.mMesh.get(), iCrispFirst ? Vector< std::shared_ptr< gen::Geometry > >{ tBox, tFreeShape } : Vector< std::shared_ptr< gen::Geometry > >{ tFreeShape, tBox } );
                check_decomposition( tResult );
                CHECK( tResult.mSignVolume( 0 ) == Approx( ( 0.52 - 0.26 ) * 0.47 * 0.55 ).epsilon( 1.0e-7 ) );
                CHECK( tResult.mSignVolume( iCrispFirst ? 2 : 1 ) == Approx( ( 0.76 - 0.52 ) * 0.47 * 0.55 ).epsilon( 1.0e-7 ) );
            }
        }

        SECTION( "Surface mesh" )
        {
            // Tetrahedron with outward facets, which has sharp corners and no edge parallel to the grid
            const std::string tFileName = "crisp_edges_tetrahedron.obj";
            std::ofstream     tFile( tFileName );
            tFile << "v 0.17 0.21 0.23\nv 0.83 0.27 0.19\nv 0.41 0.86 0.31\nv 0.47 0.52 0.88\n"
                  << "f 1 3 2\nf 1 2 4\nf 2 3 4\nf 3 1 4\n";
            tFile.close();
            const real tDeterminant = 0.66 * ( 0.65 * 0.65 - 0.08 * 0.31 ) - 0.06 * ( 0.24 * 0.65 - 0.08 * 0.30 ) - 0.04 * ( 0.24 * 0.31 - 0.65 * 0.30 );

            // Use the tetrahedron as it is, and moved by constant shape variables, which the sharp edges have to follow
            for ( bool iMoved : { false, true } )
            {
                Parameter_List tParameterList = prm::create_surface_mesh_geometry_parameter_list();
                tParameterList.set( "file_path", "./" + tFileName );
                tParameterList.set( "crisp_edges", true );
                if ( iMoved )
                {
                    tParameterList.set( "translation_x", 0.03 );
                    tParameterList.set( "translation_y", -0.02 );
                    tParameterList.set( "rotation_z", 0.2 );
                    tParameterList.set( "deformation_center", 0.47, 0.47, 0.4 );
                }
                gen::Surface_Mesh_Parameters tParameters( tParameterList );
                Case_Result                  tResult = decompose_case( tMesh.mMesh.get(), { std::make_shared< gen::Surface_Mesh_Geometry >( tParameters ) } );
                check_decomposition( tResult );
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( tDeterminant / 6.0 ).epsilon( 1.0e-7 ) );
            }

            // Nodes on sharp edges of a surface mesh have no derivatives, so its shape cannot be variable
            Parameter_List tVariableParameterList = prm::create_surface_mesh_geometry_parameter_list();
            tVariableParameterList.set( "file_path", "./" + tFileName );
            tVariableParameterList.set( "translation_x", -0.1, 0.0, 0.1 );
            gen::ADV_Manager tADVManager( 0 );
            CHECK_NOTHROW( gen::Surface_Mesh_Geometry( gen::Surface_Mesh_Parameters( tVariableParameterList ), tADVManager ) );
            tVariableParameterList.set( "crisp_edges", true );
            CHECK_THROWS( gen::Surface_Mesh_Geometry( gen::Surface_Mesh_Parameters( tVariableParameterList ), tADVManager ) );
            std::filesystem::remove( tFileName );
        }

        SECTION( "Surface mesh with sides on grid planes" )
        {
            const std::string tFileName = "crisp_edges_box.obj";
            Crisp_Edge_Mesh   tFineMesh( 4 );
            for ( real iOffset : { 0.0, 1.0e-12, -1.0e-12, 1.0e-6, -1.0e-6 } )
            {
                for ( const Vector< real >& iHighest : Vector< Vector< real > >{ { 0.75, 0.75, 0.75 }, { 0.6, 0.7, 0.55 }, { 0.75, 0.6, 0.65 } } )
                {
                    CAPTURE( iOffset, iHighest( 0 ), iHighest( 1 ), iHighest( 2 ) );
                    const real    tLowest = 0.25 + iOffset;
                    std::ofstream tFile( tFileName );
                    tFile << std::setprecision( 17 );
                    for ( uint iVertex = 0; iVertex < 8; iVertex++ )
                    {
                        tFile << "v " << ( iVertex % 2 ? iHighest( 0 ) : tLowest ) << " " << ( iVertex / 2 % 2 ? iHighest( 1 ) : tLowest ) << " " << ( iVertex / 4 ? iHighest( 2 ) : tLowest ) << "\n";
                    }
                    tFile << "f 1 3 4\nf 1 4 2\nf 5 6 8\nf 5 8 7\nf 1 2 6\nf 1 6 5\nf 3 7 8\nf 3 8 4\nf 1 5 7\nf 1 7 3\nf 2 4 8\nf 2 8 6\n";
                    tFile.close();

                    Parameter_List tParameterList = prm::create_surface_mesh_geometry_parameter_list();
                    tParameterList.set( "file_path", "./" + tFileName );
                    tParameterList.set( "crisp_edges", true );
                    gen::Surface_Mesh_Parameters tParameters( tParameterList );
                    Case_Result                  tResult = decompose_case( tFineMesh.mMesh.get(), { std::make_shared< gen::Surface_Mesh_Geometry >( tParameters ) } );
                    INFO( tResult.mMessage );
                    REQUIRE_FALSE( tResult.mThrew );
                    CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                    CHECK( tResult.mNumMixedSign == 0 );
                    CHECK( tResult.mNegativeVolume( 0 ) == Approx( ( iHighest( 0 ) - tLowest ) * ( iHighest( 1 ) - tLowest ) * ( iHighest( 2 ) - tLowest ) ).epsilon( 1.0e-7 ) );
                }
            }
            std::filesystem::remove( tFileName );
        }

        SECTION( "Border between named faces on a flat side" )
        {
            // The side with the first three vertices has two named faces. One is a triangle in its middle, or half of the side.
            const bool        tIsInMiddle = GENERATE( true, false );
            const std::string tFileName   = "crisp_edges_named_faces.obj";
            std::ofstream     tFile( tFileName );
            tFile << "v 0.1 0.1 0.15\nv 0.9 0.2 0.1\nv 0.2 0.9 0.2\nv 0.3 0.35 0.9\n";
            if ( tIsInMiddle )
            {
                tFile << "v 0.19 0.19 0.15\nv 0.75 0.26 0.115\nv 0.26 0.75 0.185\n"
                      << "g loaded\nf 5 7 6\ng sides\nf 1 6 2\nf 1 5 6\nf 2 7 3\nf 2 6 7\nf 3 5 1\nf 3 7 5\nf 2 3 4\n";
            }
            else
            {
                tFile << "v 0.55 0.55 0.15\ng loaded\nf 1 3 5\ng sides\nf 1 5 2\nf 2 5 4\nf 5 3 4\n";
            }
            tFile << "f 1 2 4\nf 3 1 4\n";
            tFile.close();
            const real tSideArea   = 0.5 * std::sqrt( 0.045 * 0.045 + 0.045 * 0.045 + 0.63 * 0.63 );
            const real tLoadedArea = ( tIsInMiddle ? 0.49 : 0.5 ) * tSideArea;

            // Different positions in the cells. The shape does not cut all cells, so the number of cells at a facet is not checked here.
            real tVolume = 0.0;
            for ( uint iPosition = 0; iPosition < 6; iPosition++ )
            {
                CAPTURE( tIsInMiddle, iPosition );
                Parameter_List tParameterList = prm::create_surface_mesh_geometry_parameter_list();
                tParameterList.set( "file_path", "./" + tFileName );
                tParameterList.set( "crisp_edges", true );
                tParameterList.set( "named_faces", true );
                tParameterList.set( "translation_x", 0.013 * iPosition );
                tParameterList.set( "translation_y", -0.011 * iPosition );
                tParameterList.set( "translation_z", 0.007 * iPosition );
                Case_Result tResult = decompose_case( tMesh.mMesh.get(), { std::make_shared< gen::Surface_Mesh_Geometry >( gen::Surface_Mesh_Parameters( tParameterList ) ) } );
                INFO( tResult.mMessage );
                REQUIRE_FALSE( tResult.mThrew );
                CHECK( tResult.mTotalVolume == Approx( 1.0 ) );
                CHECK( tResult.mNumNonPositive == 0 );
                CHECK( tResult.mNumMixedSign == 0 );
                REQUIRE( tResult.mFaceAreas.size() == 2 );
                CHECK( tResult.mFaceAreas( 0 ) == Approx( tLoadedArea ).epsilon( 1.0e-7 ) );

                tVolume = iPosition == 0 ? tResult.mNegativeVolume( 0 ) : tVolume;
                CHECK( tResult.mNegativeVolume( 0 ) == Approx( tVolume ).epsilon( 1.0e-7 ) );
            }
            std::filesystem::remove( tFileName );
        }
    }

    // ----------------------------------------------------------------------------------

    TEST_CASE( "XTK walls and gaps thinner than a cell are counted", "[XTK][XTK_Thin_Features]" )
    {
        if ( par_size() > 1 )
        {
            return;
        }

        // The cells are 0.25 wide. A plate from 0.1 to 0.9 contains nine cell edges in its thickness direction.
        Crisp_Edge_Mesh tMesh( 4 );
        const bool      tIsDistanceField = GENERATE( true, false );
        auto            tDecompose       = [ & ]( const Vector< std::pair< real, real > >& aPlates ) {
            const std::string tFileName = "thin_features.obj";
            std::ofstream     tFile( tFileName );
            for ( uint iPlate = 0; iPlate < aPlates.size(); iPlate++ )
            {
                for ( uint iCorner = 0; iCorner < 8; iCorner++ )
                {
                    tFile << "v " << ( iCorner & 1 ? aPlates( iPlate ).second : aPlates( iPlate ).first ) << ( iCorner & 2 ? " 0.9" : " 0.1" ) << ( iCorner & 4 ? " 0.9" : " 0.1" ) << "\n";
                }
                for ( const std::array< int, 4 >& iSide : { std::array< int, 4 >{ 1, 3, 4, 2 }, { 5, 6, 8, 7 }, { 1, 2, 6, 5 }, { 3, 7, 8, 4 }, { 1, 5, 7, 3 }, { 2, 4, 8, 6 } } )
                {
                    int tShift = 8 * iPlate;
                    tFile << "f " << iSide[ 0 ] + tShift << " " << iSide[ 1 ] + tShift << " " << iSide[ 2 ] + tShift << " " << iSide[ 3 ] + tShift << "\n";
                }
            }
            tFile.close();
            std::shared_ptr< gen::Geometry > tGeometry;
            if ( tIsDistanceField )
            {
                tGeometry = create_level_set( std::make_shared< gen::Signed_Distance_Field >( "./" + tFileName, Vector< real >{ 0.0, 0.0, 0.0 } ), false );
            }
            else
            {
                Parameter_List tParameterList = prm::create_surface_mesh_geometry_parameter_list();
                tParameterList.set( "file_path", "./" + tFileName );
                tGeometry = std::make_shared< gen::Surface_Mesh_Geometry >( gen::Surface_Mesh_Parameters( tParameterList ) );
            }
            Case_Result tResult = decompose_case( tMesh.mMesh.get(), { tGeometry } );
            std::filesystem::remove( tFileName );
            INFO( tResult.mMessage );
            REQUIRE_FALSE( tResult.mThrew );
            return tResult;
        };

        // a plate that all cells find, and the same with a thin wall or gap that no node is in
        Case_Result tThickPlate = tDecompose( { { 0.6, 0.9 } } );
        Case_Result tThinWall   = tDecompose( { { 0.6, 0.9 }, { 0.3, 0.4 } } );
        CHECK( tThickPlate.mThinFeatureEdges( 0 ) == 0 );
        CHECK( tThinWall.mThinFeatureEdges( 0 ) == 9 );
        CHECK( tDecompose( { { 0.15, 0.3 }, { 0.4, 0.6 } } ).mThinFeatureEdges( 0 ) == 9 );

        // the wall disappears. In a distance field, it still moves the cut next to it.
        if ( not tIsDistanceField )
        {
            CHECK( tThinWall.mNegativeVolume( 0 ) == Approx( tThickPlate.mNegativeVolume( 0 ) ) );
        }

        // a wall with a layer of nodes inside of it is as thin, but kept
        CHECK( tDecompose( { { 0.45, 0.55 } } ).mThinFeatureEdges( 0 ) == 0 );
    }

    // ----------------------------------------------------------------------------------
}    // namespace moris::xtk
