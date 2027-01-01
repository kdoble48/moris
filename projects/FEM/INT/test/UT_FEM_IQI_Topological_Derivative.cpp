/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_FEM_IQI_Topological_Derivative.cpp
 *
 * IQI_Topological_Derivative (compliance topological derivative, Amstutz and Andrae 2006 eq. 9 in the local-stress
 * form) on one QUAD4 (unit square) with an affine displacement, so the strain is uniform and set exactly:
 *   - empty hole (r = 0, l = 0) in plane stress: [ ( s1 + s2 )^2 + 2 ( s1 - s2 )^2 ] / E with the principal stresses
 *   - chi = 2 override: -3(r-1)/(2r+1) sigma:eps + delta l (Teixeira et al. 2025, eq. 15), r = 1e-4, both delta
 *   - chi from the model type: PLANE_STRAIN nu = 1/4 gives chi = 2 (eq. 15 without override); nu = 1/3 gives
 *     chi = 5/3, whose value for an empty hole is 8/9 of eq. 15 in pure shear and 4/3 of it under equibiaxial strain
 *   - r = 1 (no contrast) gives dJ = delta l
 * The IQI returns g = s delta dJ (s = output sign), so the checks below compare against s delta dJ.
 *
 */

#include <cmath>
#include <catch.hpp>
#include <memory>

#include "assert.hpp"

#define protected public
#define private public
// FEM/INT/src
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_Constitutive_Model.hpp"
#include "cl_FEM_IQI.hpp"
#include "cl_FEM_Set.hpp"
#undef protected
#undef private

// FEM/INT/src
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Property.hpp"
#include "cl_FEM_CM_Factory.hpp"
#include "cl_FEM_IQI_Factory.hpp"
// MTK/src
#include "cl_MTK_Enums.hpp"

using namespace moris;
using namespace fem;

namespace
{
    //------------------------------------------------------------------------------

    void
    tConstValFunction_UTIQITD(
            Matrix< DDRMat >&           aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            Field_Interpolator_Manager* /*aFIManager*/ )
    {
        aPropMatrix = aParameters( 0 );
    }

    //------------------------------------------------------------------------------

    std::shared_ptr< Property >
    make_const_property_td( real aValue )
    {
        std::shared_ptr< Property > tProp = std::make_shared< Property >();
        tProp->set_parameters( { { { aValue } } } );
        tProp->set_val_function( tConstValFunction_UTIQITD );
        return tProp;
    }

    //------------------------------------------------------------------------------

    /**
     * One QUAD4 unit-square element with a linear elastic CM and a uniform strain ( exx, eyy, exy tensor shear ),
     * the IQI under test built through the factory.
     */
    class TD_Fixture
    {
      public:
        std::shared_ptr< Constitutive_Model > mCM;
        std::shared_ptr< IQI >                mIQI;
        Geometry_Interpolator*                mGI        = nullptr;
        Field_Interpolator_Manager*           mFIManager = nullptr;
        MSI::Equation_Set*                    mSet       = nullptr;

        TD_Fixture(
                real       aE,
                real       aNu,
                Model_Type aModelType,
                real       aExx,
                real       aEyy,
                real       aExy )
        {
            Vector< Vector< MSI::Dof_Type > > tDispDofTypes = { { MSI::Dof_Type::UX, MSI::Dof_Type::UY } };

            // constitutive model
            CM_Factory tCMFactory;
            mCM = tCMFactory.create_CM( Constitutive_Type::STRUC_LIN_ISO );
            mCM->set_dof_type_list( tDispDofTypes );
            mCM->set_property( make_const_property_td( aE ), "YoungsModulus" );
            mCM->set_property( make_const_property_td( aNu ), "PoissonRatio" );
            mCM->set_local_properties();

            // fem set
            mSet = new fem::Set();
            static_cast< fem::Set* >( mSet )->set_set_type( Element_Type::BULK );
            mCM->set_set_pointer( static_cast< fem::Set* >( mSet ) );

            mCM->mSet->mUniqueDofTypeList.resize( 100, MSI::Dof_Type::END_ENUM );
            mCM->mSet->mUniqueDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
            mCM->mSet->mUniqueDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;
            mCM->mSet->mLeaderDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
            mCM->mSet->mLeaderDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;
            mCM->get_global_dof_type_list();

            // model type before the space dimension (as in the FEM model initializer): set_space_dim sizes the
            // Voigt vectors for the model type
            mCM->set_model_type( aModelType );
            mCM->set_space_dim( 2 );

            // unit square geometry
            Matrix< DDRMat > tXHat = { { 0.0, 0.0 }, { 1.0, 0.0 }, { 1.0, 1.0 }, { 0.0, 1.0 } };
            Matrix< DDRMat > tTHat = { { 0.0 }, { 1.0 } };

            mtk::Interpolation_Rule tRule(
                    mtk::Geometry_Type::QUAD,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR );

            mGI = new Geometry_Interpolator( tRule );
            mGI->set_coeff( tXHat, tTHat );

            // affine displacement u = grad u * x with grad u = [ exx exy ; exy eyy ]: uniform strain,
            // engineering shear 2 exy; same coefficients at both time nodes
            Matrix< DDRMat > tUHat( 8, 2, 0.0 );
            for ( uint iTime = 0; iTime < 2; iTime++ )
            {
                for ( uint iNode = 0; iNode < 4; iNode++ )
                {
                    real tX = tXHat( iNode, 0 );
                    real tY = tXHat( iNode, 1 );

                    tUHat( 4 * iTime + iNode, 0 ) = aExx * tX + aExy * tY;
                    tUHat( 4 * iTime + iNode, 1 ) = aExy * tX + aEyy * tY;
                }
            }

            Vector< Field_Interpolator* > tFIs( 1 );
            tFIs( 0 ) = new Field_Interpolator( 2, tRule, mGI, tDispDofTypes( 0 ) );
            tFIs( 0 )->set_coeff( tUHat );

            Vector< Vector< gen::PDV_Type > >   tDummyDv;
            Vector< Vector< mtk::Field_Type > > tDummyField;
            mFIManager = new Field_Interpolator_Manager( tDispDofTypes, tDummyDv, tDummyField, mSet );

            mFIManager->mFI                     = tFIs;
            mFIManager->mIPGeometryInterpolator = mGI;
            mFIManager->mIGGeometryInterpolator = mGI;

            mCM->mSet->mLeaderFIManager = mFIManager;
            mCM->set_field_interpolator_manager( mFIManager );

            // IQI under test, through the factory
            IQI_Factory tIQIFactory;
            mIQI = tIQIFactory.create_IQI( IQI_Type::TOPOLOGICAL_DERIVATIVE );
            mIQI->set_constitutive_model( mCM, "Elast", mtk::Leader_Follower::LEADER );
            mIQI->set_name( "TD" );
            mIQI->set_set_pointer( static_cast< fem::Set* >( mSet ) );
            mIQI->set_field_interpolator_manager( mFIManager );

            // evaluation point (the strain is uniform, so any point gives the same state)
            Matrix< DDRMat > tParamPoint = { { 0.1 }, { -0.3 }, { 0.0 } };
            mCM->reset_eval_flags();
            mFIManager->set_space_time( tParamPoint );
        }

        ~TD_Fixture()
        {
            delete mFIManager;
            delete mGI;
        }

        // IQI value for the given parameters ( r / delta / l / chi / s )
        real
        evaluate( const Vector< Matrix< DDRMat > >& aParameters )
        {
            mIQI->set_parameters( aParameters );
            mCM->reset_eval_flags();

            Matrix< DDRMat > tQI;
            mIQI->compute_QI( tQI );
            REQUIRE( tQI.numel() == 1 );
            return tQI( 0 );
        }

        // in-plane sigma:eps from the CM (independent of the IQI)
        real
        flux_strain()
        {
            const Matrix< DDRMat >& tFlux   = mCM->flux();
            const Matrix< DDRMat >& tStrain = mCM->strain();
            uint                    tShear  = tFlux.numel() - 1;
            return tFlux( 0 ) * tStrain( 0 ) + tFlux( 1 ) * tStrain( 1 ) + tFlux( tShear ) * tStrain( tShear );
        }
    };

    //------------------------------------------------------------------------------

    bool
    close_relative( real aValue, real aReference, real aTolerance )
    {
        return std::abs( aValue - aReference ) <= aTolerance * std::max( 1.0, std::abs( aReference ) );
    }

    //------------------------------------------------------------------------------
}    // namespace

//------------------------------------------------------------------------------

TEST_CASE( "IQI_Topological_Derivative_Factory", "[moris],[fem],[IQI_Topological_Derivative]" )
{
    // enum string round trip (the string list is generated by ENUM_MACRO)
    CHECK( IQI_Type_String::values( static_cast< uint >( IQI_Type::TOPOLOGICAL_DERIVATIVE ) ) == "TOPOLOGICAL_DERIVATIVE" );

    // the factory builds the class and sets its type
    IQI_Factory            tIQIFactory;
    std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::TOPOLOGICAL_DERIVATIVE );
    REQUIRE( tIQI != nullptr );
    CHECK( tIQI->get_fem_IQI_type() == IQI_Type::TOPOLOGICAL_DERIVATIVE );
}

//------------------------------------------------------------------------------

TEST_CASE( "IQI_Topological_Derivative_Empty_Hole_Plane_Stress", "[moris],[fem],[IQI_Topological_Derivative]" )
{
    // exx, eyy, exy (tensor shear)
    const Matrix< DDRMat > tStrains = {
        { -0.48, 1.66, 0.55 },
        { 0.19, 0.43, 0.14 },
        { 0.64, 0.76, -1.41 },
        { 0.74, 0.70, 0.10 }
    };

    const real tE  = 2.7;
    const real tNu = 0.21;

    for ( uint iState = 0; iState < tStrains.n_rows(); iState++ )
    {
        const real tExx = tStrains( iState, 0 );
        const real tEyy = tStrains( iState, 1 );
        const real tExy = tStrains( iState, 2 );

        // Hooke's law in plane stress
        const real tSxx = tE / ( 1.0 - tNu * tNu ) * ( tExx + tNu * tEyy );
        const real tSyy = tE / ( 1.0 - tNu * tNu ) * ( tEyy + tNu * tExx );
        const real tSxy = tE / ( 1.0 + tNu ) * tExy;

        // ( s1 + s2 )^2 and ( s1 - s2 )^2 of the principal stresses
        const real tSumSquared        = std::pow( tSxx + tSyy, 2 );
        const real tDifferenceSquared = std::pow( tSxx - tSyy, 2 ) + 4.0 * tSxy * tSxy;

        const real tDJ = ( tSumSquared + 2.0 * tDifferenceSquared ) / tE;

        TD_Fixture tFixture( tE, tNu, Model_Type::PLANE_STRESS, tExx, tEyy, tExy );

        // a hole has delta = -1, so the default output sign s = +1 gives g = -dJ and s = -1 gives g = dJ
        CHECK( close_relative( tFixture.evaluate( { { { 0.0 } }, { { -1.0 } } } ), -tDJ, 1.0e-10 ) );
        CHECK( close_relative( tFixture.evaluate( { { { 0.0 } }, { { -1.0 } }, { { 0.0 } }, { { 0.0 } }, { { -1.0 } } } ), tDJ, 1.0e-10 ) );
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "IQI_Topological_Derivative_Chi_Override", "[moris],[fem],[IQI_Topological_Derivative]" )
{
    // eq. 15 of Teixeira et al. (2025), dJ = -3(r-1)/(2r+1) sigma:eps + delta l; the CM alone
    // would give chi = 1.8
    TD_Fixture tFixture( 1.7, 0.3, Model_Type::PLANE_STRAIN, 0.31, -0.12, 0.27 );

    const real tR  = 1.0e-4;
    const real tL  = 0.7;
    const real tSE = tFixture.flux_strain();

    REQUIRE( tSE > 0.0 );

    for ( real tDelta : { -1.0, 1.0 } )
    {
        for ( real tSign : { 1.0, -1.0 } )
        {
            const real tDJ = -3.0 * ( tR - 1.0 ) / ( 2.0 * tR + 1.0 ) * tSE + tDelta * tL;

            const real tG = tFixture.evaluate( { { { tR } }, { { tDelta } }, { { tL } }, { { 2.0 } }, { { tSign } } } );

            CHECK( close_relative( tG, tSign * tDelta * tDJ, 1.0e-12 ) );
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "IQI_Topological_Derivative_Chi_From_Model_Type", "[moris],[fem],[IQI_Topological_Derivative]" )
{
    SECTION( "plane strain nu = 1/4: chi = 2, equals the chi = 2 override" )
    {
        TD_Fixture tFixture( 1.3, 0.25, Model_Type::PLANE_STRAIN, 0.4, 0.15, -0.22 );

        for ( real tDelta : { -1.0, 1.0 } )
        {
            const real tFromCM   = tFixture.evaluate( { { { 1.0e-4 } }, { { tDelta } }, { { 0.5 } } } );
            const real tOverride = tFixture.evaluate( { { { 1.0e-4 } }, { { tDelta } }, { { 0.5 } }, { { 2.0 } } } );

            CHECK( close_relative( tFromCM, tOverride, 1.0e-12 ) );
        }
    }

    SECTION( "plane strain nu = 1/3: chi = 5/3, ratio to eq. 15 is 8/9 in pure shear" )
    {
        // pure shear: exx = -eyy, tr( eps ) = tr( sigma ) = 0
        TD_Fixture tFixture( 1.3, 1.0 / 3.0, Model_Type::PLANE_STRAIN, 0.2, -0.2, 0.0 );

        const real tFromCM = tFixture.evaluate( { { { 0.0 } }, { { -1.0 } } } );
        const real tEq15   = tFixture.evaluate( { { { 0.0 } }, { { -1.0 } }, { { 0.0 } }, { { 2.0 } } } );

        // independent value of eq. 15 at r = 0: 3 sigma:eps, output g = -dJ
        CHECK( close_relative( tEq15, -3.0 * tFixture.flux_strain(), 1.0e-12 ) );
        CHECK( close_relative( tFromCM / tEq15, 8.0 / 9.0, 1.0e-12 ) );
    }

    SECTION( "plane strain nu = 1/3: ratio to eq. 15 is 4/3 under equibiaxial strain" )
    {
        // equibiaxial in-plane stress: exx = eyy, no shear
        TD_Fixture tFixture( 1.3, 1.0 / 3.0, Model_Type::PLANE_STRAIN, 0.2, 0.2, 0.0 );

        const real tFromCM = tFixture.evaluate( { { { 0.0 } }, { { -1.0 } } } );
        const real tEq15   = tFixture.evaluate( { { { 0.0 } }, { { -1.0 } }, { { 0.0 } }, { { 2.0 } } } );

        CHECK( close_relative( tFromCM / tEq15, 4.0 / 3.0, 1.0e-12 ) );
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "IQI_Topological_Derivative_No_Contrast", "[moris],[fem],[IQI_Topological_Derivative]" )
{
    // r = 1 means no change of material, so dJ = delta l whatever the strain and chi
    TD_Fixture tFixture( 2.0, 0.3, Model_Type::PLANE_STRESS, 0.5, -0.3, 0.4 );

    const real tL = 1.25;

    for ( real tDelta : { -1.0, 1.0 } )
    {
        // chi from the CM
        CHECK( close_relative( tFixture.evaluate( { { { 1.0 } }, { { tDelta } }, { { tL } } } ), tDelta * tDelta * tL, 1.0e-14 ) );

        // chi override
        CHECK( close_relative( tFixture.evaluate( { { { 1.0 } }, { { tDelta } }, { { tL } }, { { 2.0 } } } ), tDelta * tDelta * tL, 1.0e-14 ) );
    }
}

//------------------------------------------------------------------------------
