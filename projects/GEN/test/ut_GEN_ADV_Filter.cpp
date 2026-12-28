/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_ADV_Filter.cpp
 *
 * Kreissl-Maute linear filter of level-set B-spline coefficients (level-set key adv_filter_radius): the fields use
 * F * psi with F_ij = max( 0, r - |x_i - x_j| ) / sum_j, on the Greville points of the coefficients; the optimizer
 * keeps psi, and the criteria sensitivities are F^T times the coefficient sensitivities. In parallel, the full ADV
 * vector and F live on processor 0; the vectors of the other processors are empty.
 *
 */

#include "catch.hpp"
#include <cmath>
#include <random>

#include "cl_GEN_Geometry_Engine_Test.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "cl_GEN_Derived_Node.hpp"
#include "fn_GEN_create_simple_mesh.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"

#include "fn_PRM_GEN_Parameters.hpp"

namespace moris::gen
{
    //--------------------------------------------------------------------------------------------------------------

    // 8 x 8 cells on [-1, 1]^2: coefficient spacing h = 0.25 (uniform B-splines, Greville points on a lattice)
    static const uint tNumElements = 8;
    static const real tSpacing     = 0.25;

    //--------------------------------------------------------------------------------------------------------------

    static Submodule_Parameter_Lists
    create_level_set_parameters(
            bool aLinear,
            real aFilterRadius,
            uint aDirection = 0,
            bool aAdditive  = false )
    {
        Submodule_Parameter_Lists tFieldParameterLists( "FIELDS" );
        if ( aLinear )
        {
            // phi = x - 0.1 (y - 0.1 for direction 1): its B-spline coefficients are the Greville abscissae minus 0.1
            tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::LINE ) );
            tFieldParameterLists.set( "center_x", aDirection == 0 ? 0.1 : 0.0 );
            tFieldParameterLists.set( "center_y", aDirection == 1 ? 0.1 : 0.0 );
            tFieldParameterLists.set( "normal_x", aDirection == 0 ? 1.0 : 0.0 );
            tFieldParameterLists.set( "normal_y", aDirection == 1 ? 1.0 : 0.0 );
        }
        else
        {
            tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
            tFieldParameterLists.set( "center_x", 0.1 );
            tFieldParameterLists.set( "center_y", -0.05 );
            tFieldParameterLists.set( "radius", 0.63 );
        }
        tFieldParameterLists.set( "discretization_mesh_index", 0 );
        tFieldParameterLists.set( "discretization_lower_bound", -10.0 );
        tFieldParameterLists.set( "discretization_upper_bound", 10.0 );
        tFieldParameterLists.set( "adv_filter_radius", aFilterRadius );
        if ( aAdditive )
        {
            tFieldParameterLists.set( "discretization_mode", "additive" );
        }
        return tFieldParameterLists;
    }

    //--------------------------------------------------------------------------------------------------------------

    static Vector< real >
    random_vector(
            uint aSize,
            uint aSeed )
    {
        std::mt19937                     tGenerator( aSeed );
        std::uniform_real_distribution<> tDistribution( -1.0, 1.0 );
        Vector< real >                   tVector( aSize );
        for ( uint iEntry = 0; iEntry < aSize; iEntry++ )
        {
            tVector( iEntry ) = tDistribution( tGenerator );
        }
        return tVector;
    }

    //--------------------------------------------------------------------------------------------------------------

    static real
    dot(
            const Vector< real >& aFirst,
            const Vector< real >& aSecond )
    {
        real tSum = 0.0;
        for ( uint iEntry = 0; iEntry < aFirst.size(); iEntry++ )
        {
            tSum += aFirst( iEntry ) * aSecond( iEntry );
        }
        return tSum;
    }

    //--------------------------------------------------------------------------------------------------------------

    TEST_CASE( "ADV Filter", "[gen], [adv_filter]" )
    {
        if ( par_size() <= 4 )
        {
            Derived_Node::clear_override_linear_interpolation();
            mtk::Interpolation_Mesh* tMesh = create_simple_mesh( tNumElements, tNumElements, 2, 2 );

            SECTION( "Off by default and for a radius below the coefficient spacing: F = I" )
            {
                for ( real tRadius : { 0.0, 0.9 * tSpacing } )
                {
                    Submodule_Parameter_Lists  tFieldParameterLists = create_level_set_parameters( false, tRadius );
                    Geometry_Engine_Parameters tGeometryEngineParameters;
                    ADV_Manager                tADVManager;
                    Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
                    tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
                    Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

                    CHECK( tGeometryEngine.has_adv_filter() == ( tRadius > 0.0 ) );
                    Vector< real > tADVs     = random_vector( tGeometryEngine.get_advs().size(), 1 );
                    Vector< real > tFiltered = tGeometryEngine.apply_adv_filter( tADVs );
                    Vector< real > tAdjoint  = tGeometryEngine.apply_adv_filter_transpose( tADVs );
                    for ( uint iADV = 0; iADV < tADVs.size(); iADV++ )
                    {
                        CHECK( tFiltered( iADV ) == tADVs( iADV ) );
                        CHECK( tAdjoint( iADV ) == tADVs( iADV ) );
                    }
                }
            }

            SECTION( "Radius 1.5 h: constants and interior linear fields are reproduced, F^T is the adjoint" )
            {
                // circle: generic coefficients
                Submodule_Parameter_Lists  tFieldParameterLists = create_level_set_parameters( false, 1.5 * tSpacing );
                Geometry_Engine_Parameters tGeometryEngineParameters;
                ADV_Manager                tADVManager;
                Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
                tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
                Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );
                REQUIRE( tGeometryEngine.has_adv_filter() );
                uint tNumADVs = tGeometryEngine.get_advs().size();

                // F 1 = 1 (row normalization, also at the edges)
                Vector< real > tConstant( tNumADVs, 0.37 );
                Vector< real > tFilteredConstant = tGeometryEngine.apply_adv_filter( tConstant );
                for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                {
                    CHECK( tFilteredConstant( iADV ) == Approx( 0.37 ).margin( 1e-14 ) );
                }

                // < F a, b > = < a, F^T b >
                Vector< real > tA     = random_vector( tNumADVs, 2 );
                Vector< real > tB     = random_vector( tNumADVs, 3 );
                real           tLeft  = dot( tGeometryEngine.apply_adv_filter( tA ), tB );
                real           tRight = dot( tA, tGeometryEngine.apply_adv_filter_transpose( tB ) );
                CHECK( tLeft == Approx( tRight ).epsilon( 1e-13 ) );

                // the filter changes a generic vector (it is not the identity at this radius)
                Vector< real > tFilteredA = tGeometryEngine.apply_adv_filter( tA );
                real           tChange    = 0.0;
                for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                {
                    tChange = std::max( tChange, std::abs( tFilteredA( iADV ) - tA( iADV ) ) );
                }
                if ( par_rank() == 0 )
                {
                    CHECK( tChange > 0.1 );
                }

                // set_advs keeps psi for get_advs, and the field evaluates F psi: compare with an unfiltered engine
                // given F psi directly
                Submodule_Parameter_Lists  tPlainParameterLists = create_level_set_parameters( false, 0.0 );
                Geometry_Engine_Parameters tPlainParameters;
                ADV_Manager                tPlainADVManager;
                Design_Factory             tPlainDesignFactory( tPlainParameterLists, tPlainADVManager );
                tPlainParameters.mGeometries = tPlainDesignFactory.get_geometries();
                Geometry_Engine_Test tPlainEngine( tMesh, tPlainParameters );

                Vector< real > tPsi = tGeometryEngine.get_advs();
                for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                {
                    tPsi( iADV ) += 0.05 * tA( iADV );
                }
                tGeometryEngine.set_advs( tPsi );
                tPlainEngine.set_advs( tGeometryEngine.apply_adv_filter( tPsi ) );

                Vector< real > tReturned = tGeometryEngine.get_advs();
                for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                {
                    CHECK( tReturned( iADV ) == tPsi( iADV ) );
                }
                for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
                {
                    Matrix< DDRMat > tCoordinates = tMesh->get_node_coordinate( iNode );
                    real             tFilteredValue =
                            tGeometryEngine.get_geometry( 0 )->get_field()->get_field_value( iNode, tCoordinates );
                    real tPlainValue = tPlainEngine.get_geometry( 0 )->get_field()->get_field_value( iNode, tCoordinates );
                    CHECK( tFilteredValue == Approx( tPlainValue ).margin( 1e-12 ) );
                }
            }

            SECTION( "Radius 1.5 h: a linear field is reproduced wherever the filter support is complete in x" )
            {
                Submodule_Parameter_Lists  tFieldParameterLists = create_level_set_parameters( true, 1.5 * tSpacing );
                Geometry_Engine_Parameters tGeometryEngineParameters;
                ADV_Manager                tADVManager;
                Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
                tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
                Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );

                // initial coefficients = Greville x - 0.1; a row whose cone is symmetric in x reproduces them
                Vector< real > tPsi           = tGeometryEngine.get_advs();
                Vector< real > tFiltered      = tGeometryEngine.apply_adv_filter( tPsi );
                uint           tNumReproduced = 0;
                uint           tNumInterior   = 0;
                for ( uint iADV = 0; iADV < tPsi.size(); iADV++ )
                {
                    real tX = tPsi( iADV ) + 0.1;
                    if ( std::abs( tX ) < 1.0 + 0.5 * tSpacing - 1e-9 )    // not on the outermost Greville column
                    {
                        tNumInterior++;
                        if ( std::abs( tFiltered( iADV ) - tPsi( iADV ) ) < 1e-10 )
                        {
                            tNumReproduced++;
                        }
                    }
                }
                std::printf( "ADV filter: linear field reproduced on %u of %u coefficients off the outermost columns\n", tNumReproduced, tNumInterior );
                if ( par_rank() == 0 )
                {
                    CHECK( tNumInterior > 0 );
                }
                CHECK( tNumReproduced == tNumInterior );
            }

            SECTION( "F is the definition on the lattice of all coefficients, on any number of processors" )
            {
                // fields phi = x - 0.1 and phi = y - 0.1: their initial ADVs are the coordinates of the coefficients
                Vector< Vector< real > > tCoordinates( 2 );
                for ( uint iDimension = 0; iDimension < 2; iDimension++ )
                {
                    Submodule_Parameter_Lists tLineParameterLists = create_level_set_parameters( true, 0.0, iDimension );
                    Geometry_Engine_Parameters tLineParameters;
                    ADV_Manager                tLineADVManager;
                    Design_Factory             tLineDesignFactory( tLineParameterLists, tLineADVManager );
                    tLineParameters.mGeometries = tLineDesignFactory.get_geometries();
                    Geometry_Engine_Test tLineEngine( tMesh, tLineParameters );
                    tCoordinates( iDimension ) = tLineEngine.get_advs();
                }

                // a radius that reaches across the processor boundaries
                const real                 tRadius              = 2.3 * tSpacing;
                Submodule_Parameter_Lists  tFieldParameterLists = create_level_set_parameters( false, tRadius );
                Geometry_Engine_Parameters tGeometryEngineParameters;
                ADV_Manager                tADVManager;
                Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
                tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
                Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );
                CHECK( tGeometryEngine.has_adv_filter() );

                // every coefficient of the mesh is an ADV on processor 0
                const uint tNumADVs = tGeometryEngine.get_advs().size();
                CHECK( tNumADVs == ( par_rank() == 0 ? ( tNumElements + 2 ) * ( tNumElements + 2 ) : 0 ) );

                // compare with the sum over all pairs of coefficients
                Vector< real > tPsi      = random_vector( tNumADVs, 4 );
                Vector< real > tFiltered = tGeometryEngine.apply_adv_filter( tPsi );
                for ( uint iRow = 0; iRow < tNumADVs; iRow++ )
                {
                    real tWeightSum = 0.0;
                    real tValue     = 0.0;
                    for ( uint iColumn = 0; iColumn < tNumADVs; iColumn++ )
                    {
                        real tDistance = std::hypot( tCoordinates( 0 )( iRow ) - tCoordinates( 0 )( iColumn ),
                                tCoordinates( 1 )( iRow ) - tCoordinates( 1 )( iColumn ) );
                        real tWeight = std::max( 0.0, tRadius - tDistance );
                        tWeightSum += tWeight;
                        tValue += tWeight * tPsi( iColumn );
                    }
                    CHECK( tFiltered( iRow ) == Approx( tValue / tWeightSum ).margin( 1e-10 ) );
                }
            }

            SECTION( "Additive discretization: the filter acts on the B-spline correction" )
            {
                // the same circle, with a filtered correction, an unfiltered correction and as a filtered B-spline field
                Submodule_Parameter_Lists tFilteredParameterLists = create_level_set_parameters( false, 1.5 * tSpacing, 0, true );
                Submodule_Parameter_Lists tPlainParameterLists    = create_level_set_parameters( false, 0.0, 0, true );
                Submodule_Parameter_Lists tReplacedParameterLists = create_level_set_parameters( false, 1.5 * tSpacing );

                Geometry_Engine_Parameters tFilteredParameters, tPlainParameters, tReplacedParameters;
                ADV_Manager                tFilteredADVManager, tPlainADVManager, tReplacedADVManager;
                Design_Factory             tFilteredDesignFactory( tFilteredParameterLists, tFilteredADVManager );
                Design_Factory             tPlainDesignFactory( tPlainParameterLists, tPlainADVManager );
                Design_Factory             tReplacedDesignFactory( tReplacedParameterLists, tReplacedADVManager );
                tFilteredParameters.mGeometries = tFilteredDesignFactory.get_geometries();
                tPlainParameters.mGeometries    = tPlainDesignFactory.get_geometries();
                tReplacedParameters.mGeometries = tReplacedDesignFactory.get_geometries();
                Geometry_Engine_Test tFilteredEngine( tMesh, tFilteredParameters );
                Geometry_Engine_Test tPlainEngine( tMesh, tPlainParameters );
                Geometry_Engine_Test tReplacedEngine( tMesh, tReplacedParameters );
                REQUIRE( tFilteredEngine.has_adv_filter() );

                // the coefficients of the correction are filtered like those of a B-spline field
                Vector< real > tPsi      = random_vector( tFilteredEngine.get_advs().size(), 5 );
                Vector< real > tFiltered = tFilteredEngine.apply_adv_filter( tPsi );
                Vector< real > tExpected = tReplacedEngine.apply_adv_filter( tPsi );
                REQUIRE( tFiltered.size() == tExpected.size() );
                for ( uint iADV = 0; iADV < tPsi.size(); iADV++ )
                {
                    CHECK( tFiltered( iADV ) == Approx( tExpected( iADV ) ).margin( 1e-14 ) );
                }

                // the field is the circle plus the filtered correction
                tFilteredEngine.set_advs( tPsi );
                tPlainEngine.set_advs( tFiltered );
                for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
                {
                    Matrix< DDRMat > tCoordinates = tMesh->get_node_coordinate( iNode );
                    CHECK( tFilteredEngine.get_geometry( 0 )->get_field()->get_field_value( iNode, tCoordinates )
                            == Approx( tPlainEngine.get_geometry( 0 )->get_field()->get_field_value( iNode, tCoordinates ) ).margin( 1e-12 ) );
                }

                // the gradient of J = sum_nodes phi^3 with respect to the optimizer's variables, F^T times the gradient with
                // respect to the coefficients, agrees with central differences (in serial and without other ADVs, the coefficient
                // IDs count from 1 in the order of the ADVs)
                if ( par_size() == 1 )
                {
                    auto tObjective = [ & ]() {
                        real tSum = 0.0;
                        for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
                        {
                            Matrix< DDRMat > tCoordinates = tMesh->get_node_coordinate( iNode );
                            tSum += std::pow( tFilteredEngine.get_geometry( 0 )->get_field()->get_field_value( iNode, tCoordinates ), 3 );
                        }
                        return tSum;
                    };

                    Vector< real > tCoefficientGradient( tPsi.size(), 0.0 );
                    for ( uint iNode = 0; iNode < tMesh->get_num_nodes(); iNode++ )
                    {
                        Matrix< DDRMat > tCoordinates = tMesh->get_node_coordinate( iNode );
                        const auto       tField       = tFilteredEngine.get_geometry( 0 )->get_field();
                        const real       tValue       = tField->get_field_value( iNode, tCoordinates );

                        const Matrix< DDRMat > tSensitivities = tField->get_dfield_dadvs( iNode, tCoordinates );
                        const Vector< sint >   tADVIDs        = tField->get_determining_adv_ids( iNode, tCoordinates );
                        REQUIRE( tSensitivities.numel() == tADVIDs.size() );
                        for ( uint iADV = 0; iADV < tADVIDs.size(); iADV++ )
                        {
                            if ( tADVIDs( iADV ) != gNoID )
                            {
                                tCoefficientGradient( tADVIDs( iADV ) - 1 ) += 3.0 * tValue * tValue * tSensitivities( iADV );
                            }
                        }
                    }
                    const Vector< real > tGradient = tFilteredEngine.apply_adv_filter_transpose( tCoefficientGradient );

                    const real tStep = 1e-5;
                    for ( uint iADV = 0; iADV < tPsi.size(); iADV++ )
                    {
                        Vector< real > tPerturbed = tPsi;
                        tPerturbed( iADV )        = tPsi( iADV ) + tStep;
                        tFilteredEngine.set_advs( tPerturbed );
                        const real tPlus   = tObjective();
                        tPerturbed( iADV ) = tPsi( iADV ) - tStep;
                        tFilteredEngine.set_advs( tPerturbed );
                        const real tMinus = tObjective();
                        CHECK( tGradient( iADV ) == Approx( ( tPlus - tMinus ) / ( 2.0 * tStep ) ).epsilon( 1e-6 ).margin( 1e-7 ) );
                    }
                }
            }

            SECTION( "Coefficients inside of another geometry keep their value" )
            {
                // the design is fixed inside of a small circle, with and without a filter
                for ( const real tRadius : { 0.0, 1.5 * tSpacing } )
                {
                    Submodule_Parameter_Lists tFieldParameterLists = create_level_set_parameters( false, tRadius );
                    tFieldParameterLists.set( "name", "material" );
                    tFieldParameterLists.set( "fixed_inside", "pad" );
                    tFieldParameterLists.set( "fixed_value", -0.7 );
                    tFieldParameterLists.add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CIRCLE ) );
                    tFieldParameterLists.set( "name", "pad" );
                    tFieldParameterLists.set( "center_x", 0.5 );
                    tFieldParameterLists.set( "center_y", 0.5 );
                    tFieldParameterLists.set( "radius", 0.4 );

                    Geometry_Engine_Parameters tGeometryEngineParameters;
                    ADV_Manager                tADVManager;
                    Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
                    tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
                    Geometry_Engine_Test tGeometryEngine( tMesh, tGeometryEngineParameters );
                    REQUIRE( tGeometryEngine.has_adv_filter() );

                    // coordinates of the coefficients, from a field without a filter whose coefficients they are
                    Vector< Vector< real > > tCoordinates( 2 );
                    for ( uint iDimension = 0; iDimension < 2; iDimension++ )
                    {
                        Submodule_Parameter_Lists  tLineParameterLists = create_level_set_parameters( true, 0.0, iDimension );
                        Geometry_Engine_Parameters tLineParameters;
                        ADV_Manager                tLineADVManager;
                        Design_Factory             tLineDesignFactory( tLineParameterLists, tLineADVManager );
                        tLineParameters.mGeometries = tLineDesignFactory.get_geometries();
                        Geometry_Engine_Test tLineEngine( tMesh, tLineParameters );
                        tCoordinates( iDimension ) = tLineEngine.get_advs();
                    }

                    // without an effect of its own, a variable is one of the fixed ones
                    const uint     tNumADVs  = tGeometryEngine.get_advs().size();
                    Vector< real > tGradient = tGeometryEngine.apply_adv_filter_transpose( Vector< real >( tNumADVs, 1.0 ) );
                    Vector< real > tA        = random_vector( tNumADVs, 6 );
                    Vector< real > tB        = tA;
                    uint           tNumFixed = 0;
                    for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                    {
                        const real tDistance = std::hypot( tCoordinates( 0 )( iADV ) + 0.1 - 0.5, tCoordinates( 1 )( iADV ) + 0.1 - 0.5 );
                        if ( tGradient( iADV ) == 0.0 )
                        {
                            tNumFixed++;
                            tB( iADV ) = 0.3;
                            CHECK( tDistance < 0.4 + 0.5 * tSpacing );
                        }
                        else
                        {
                            CHECK( tDistance > 0.4 - 0.5 * tSpacing );
                        }
                    }
                    if ( par_rank() == 0 )
                    {
                        CHECK( tNumFixed > 4 );
                    }

                    // the fixed variables change nothing
                    const Vector< real > tFilteredA = tGeometryEngine.apply_adv_filter( tA );
                    const Vector< real > tFilteredB = tGeometryEngine.apply_adv_filter( tB );
                    for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                    {
                        CHECK( tFilteredA( iADV ) == tFilteredB( iADV ) );
                        if ( tRadius == 0.0 )
                        {
                            CHECK( tFilteredA( iADV ) == ( tGradient( iADV ) == 0.0 ? -0.7 : tA( iADV ) ) );
                        }
                    }

                    // the transposed filter is the derivative: compare with a step of all variables
                    const Vector< real > tDirection = random_vector( tNumADVs, 7 );
                    const Vector< real > tWeights   = random_vector( tNumADVs, 8 );
                    Vector< real >       tStepped   = tA;
                    for ( uint iADV = 0; iADV < tNumADVs; iADV++ )
                    {
                        tStepped( iADV ) += tDirection( iADV );
                    }
                    const real tChange = dot( tGeometryEngine.apply_adv_filter( tStepped ), tWeights ) - dot( tFilteredA, tWeights );
                    CHECK( tChange == Approx( dot( tGeometryEngine.apply_adv_filter_transpose( tWeights ), tDirection ) ).margin( 1e-12 ) );
                }

                // the name has to be that of another design
                Submodule_Parameter_Lists tFieldParameterLists = create_level_set_parameters( false, 0.0 );
                tFieldParameterLists.set( "fixed_inside", "nothing" );
                Geometry_Engine_Parameters tGeometryEngineParameters;
                ADV_Manager                tADVManager;
                Design_Factory             tDesignFactory( tFieldParameterLists, tADVManager );
                tGeometryEngineParameters.mGeometries = tDesignFactory.get_geometries();
                CHECK_THROWS( Geometry_Engine_Test( tMesh, tGeometryEngineParameters ) );
            }

            delete tMesh;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
