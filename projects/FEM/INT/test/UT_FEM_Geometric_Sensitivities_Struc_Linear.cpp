/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_FEM_Geometric_Sensitivities_Struc_Linear.cpp
 *
 * Analytical geometric sensitivities (dR/dp and dQI/dp wrt the IG vertex coordinates) of the linear
 * structural IWGs and IQIs, checked against the finite difference geometry path
 * (IWG::compute_dRdp_FD_geometry, IQI::compute_dQIdp_FD_geometry) on a cut configuration:
 * an IG simplex (bulk) or an IG facet (side set) inside a rectangular IP element, in 2D and 3D,
 * for linear and quadratic Lagrange interpolation.
 *
 * Spatially varying properties (MB-062, IQI audit B-5): with space derivative functions the analytical path includes
 * their spatial variation and must match FD; without, the IWG/IQI must report no analytical support (FD fallback).
 */

#include <random>
#include <string>
#include <catch.hpp>
#include <memory>
#include "assert.hpp"

#define protected public
#define private public
// FEM/INT/src
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_FEM_IWG.hpp"
#include "cl_FEM_IQI.hpp"
#include "cl_FEM_Set.hpp"
#include "cl_FEM_Cluster.hpp"
#include "cl_FEM_CM_Struc_Linear.hpp"
#include "fn_FEM_Geometric_Sensitivity.hpp"
#undef protected
#undef private
// MTK/src
#include "cl_MTK_Enums.hpp"
#include "cl_MTK_Integrator.hpp"
#include "cl_MTK_Integration_Rule.hpp"
// LINALG/src
#include "fn_norm.hpp"
#include "fn_max.hpp"
#include "fn_trans.hpp"
// FEM/INT/src
#include "cl_FEM_Enums.hpp"
#include "cl_FEM_Field_Interpolator.hpp"
#include "cl_FEM_Geometry_Interpolator.hpp"
#include "cl_FEM_Property.hpp"
#include "cl_FEM_CM_Factory.hpp"
#include "cl_FEM_SP_Factory.hpp"
#include "cl_FEM_IWG_Factory.hpp"
#include "cl_FEM_IQI_Factory.hpp"

using namespace moris;
using namespace fem;

namespace
{
    //------------------------------------------------------------------------------

    // displacement dof type group (named: a single-element nested brace list is ambiguous)
    const Vector< Vector< MSI::Dof_Type > > tGeoSensDispDofTypes = { { MSI::Dof_Type::UX } };

    //------------------------------------------------------------------------------

    // relative FD perturbation of the IG vertex coordinates
    const real tGeoSensPerturbation = 1.0e-6;

    // required agreement between analytical and FD geometric sensitivities
    const real tGeoSensTolerance = 1.0e-6;

    //------------------------------------------------------------------------------

    void
    tConstValFunc_GeoSens(
            Matrix< DDRMat >&           aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            Field_Interpolator_Manager* aFIManager )
    {
        aPropMatrix = aParameters( 0 );
    }

    //------------------------------------------------------------------------------

    // linear variation in space of the varying properties: P(x) = P0 + sum_i slope_i x_i, slopes per entry
    real
    geo_sens_slope(
            uint aEntry,
            uint aDirection )
    {
        return 0.05 * ( 1.0 + aEntry ) * ( 1.0 + 0.7 * aDirection ) * ( ( aEntry + aDirection ) % 2 == 0 ? 1.0 : -1.0 );
    }

    //------------------------------------------------------------------------------

    // spatially varying value: P(x) = P0 * ( 1 + sum_i slope_i x_i ) + 0.02 x_0^2, entry-wise (smooth, nonlinear)
    void
    tVaryingValFunc_GeoSens(
            Matrix< DDRMat >&           aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            Field_Interpolator_Manager* aFIManager )
    {
        const Matrix< DDRMat >& tX = aFIManager->get_IG_geometry_interpolator()->valx();

        aPropMatrix = aParameters( 0 );
        for ( uint iEntry = 0; iEntry < aPropMatrix.numel(); iEntry++ )
        {
            real tFactor = 1.0;
            for ( uint iDir = 0; iDir < tX.numel(); iDir++ )
            {
                tFactor += geo_sens_slope( iEntry, iDir ) * tX( iDir );
            }
            aPropMatrix( iEntry ) = aParameters( 0 )( iEntry ) * tFactor + 0.02 * tX( 0 ) * tX( 0 );
        }
    }

    //------------------------------------------------------------------------------

    // its space derivative, layout of Field_Interpolator::gradx: ( number of space dimensions x number of entries )
    void
    tVaryingDerFunc_GeoSens(
            Matrix< DDRMat >&           aPropMatrix,
            Vector< Matrix< DDRMat > >& aParameters,
            Field_Interpolator_Manager* aFIManager )
    {
        const Matrix< DDRMat >& tX = aFIManager->get_IG_geometry_interpolator()->valx();

        const uint tSpaceDim   = tX.numel();
        const uint tNumEntries = aParameters( 0 ).numel();

        aPropMatrix.set_size( tSpaceDim, tNumEntries, 0.0 );
        for ( uint iEntry = 0; iEntry < tNumEntries; iEntry++ )
        {
            for ( uint iDir = 0; iDir < tSpaceDim; iDir++ )
            {
                aPropMatrix( iDir, iEntry ) = aParameters( 0 )( iEntry ) * geo_sens_slope( iEntry, iDir );
            }
            aPropMatrix( 0, iEntry ) += 0.04 * tX( 0 );
        }
    }

    //------------------------------------------------------------------------------

    // rectangular IP element [0,2] x [0,1.5] ( x [0,1] )
    real
    ip_element_length( uint aDirection )
    {
        const real tLengths[ 3 ] = { 2.0, 1.5, 1.0 };
        return tLengths[ aDirection ];
    }

    //------------------------------------------------------------------------------

    // IP element nodal coordinates from the reference coordinates of the interpolation rule
    Matrix< DDRMat >
    rectangular_ip_coordinates(
            Geometry_Interpolator& aIPGI,
            uint                   aSpaceDim )
    {
        aIPGI.set_param_coeff();
        Matrix< DDRMat > tXiHat = aIPGI.get_space_param_coeff();

        Matrix< DDRMat > tXHat( tXiHat.n_rows(), aSpaceDim, 0.0 );
        for ( uint iNode = 0; iNode < tXiHat.n_rows(); iNode++ )
        {
            for ( uint iDim = 0; iDim < aSpaceDim; iDim++ )
            {
                tXHat( iNode, iDim ) = 0.5 * ( tXiHat( iNode, iDim ) + 1.0 ) * ip_element_length( iDim );
            }
        }
        return tXHat;
    }

    //------------------------------------------------------------------------------

    // IP parametric coordinates of physical points inside the rectangular IP element
    Matrix< DDRMat >
    ip_param_coordinates( const Matrix< DDRMat >& aX )
    {
        Matrix< DDRMat > tXi( aX.n_rows(), aX.n_cols(), 0.0 );
        for ( uint iRow = 0; iRow < aX.n_rows(); iRow++ )
        {
            for ( uint iDim = 0; iDim < aX.n_cols(); iDim++ )
            {
                tXi( iRow, iDim ) = 2.0 * aX( iRow, iDim ) / ip_element_length( iDim ) - 1.0;
            }
        }
        return tXi;
    }

    //------------------------------------------------------------------------------

    // deterministic, non-polynomial displacement coefficients
    Matrix< DDRMat >
    displacement_coefficients(
            uint aNumBases,
            uint aNumFields )
    {
        Matrix< DDRMat > tUHat( aNumBases, aNumFields, 0.0 );
        for ( uint iBase = 0; iBase < aNumBases; iBase++ )
        {
            for ( uint iField = 0; iField < aNumFields; iField++ )
            {
                tUHat( iBase, iField ) = 0.1 * std::sin( 1.3 * iBase + 0.7 * iField + 0.2 ) + 0.03 * ( ( iBase + 2 * iField ) % 5 );
            }
        }
        return tUHat;
    }

    //------------------------------------------------------------------------------

    // IG cell vertex coordinates: a triangle/tetrahedron (bulk) or a segment/triangle (side) inside the IP element
    Matrix< DDRMat >
    ig_cell_coordinates(
            uint aSpaceDim,
            bool aIsSide )
    {
        if ( aSpaceDim == 2 )
        {
            if ( aIsSide )
            {
                return { { 0.3, 0.2 }, { 1.6, 0.9 } };
            }
            return { { 0.3, 0.2 }, { 1.6, 0.4 }, { 0.7, 1.2 } };
        }

        if ( aIsSide )
        {
            return { { 0.3, 0.2, 0.1 }, { 1.5, 0.3, 0.4 }, { 0.6, 1.2, 0.7 } };
        }
        return { { 0.3, 0.2, 0.1 }, { 1.5, 0.3, 0.2 }, { 0.6, 1.2, 0.3 }, { 0.7, 0.5, 0.8 } };
    }

    //------------------------------------------------------------------------------

    // max abs difference relative to max abs reference value
    real
    relative_difference(
            const Matrix< DDRMat >& aValue,
            const Matrix< DDRMat >& aReference )
    {
        real tMaxDiff = 0.0;
        real tMaxRef  = 0.0;
        for ( uint iEntry = 0; iEntry < aReference.numel(); iEntry++ )
        {
            tMaxDiff = std::max( tMaxDiff, std::abs( aValue( iEntry ) - aReference( iEntry ) ) );
            tMaxRef  = std::max( tMaxRef, std::abs( aReference( iEntry ) ) );
        }
        return tMaxDiff / std::max( tMaxRef, 1.0e-30 );
    }

    //------------------------------------------------------------------------------

    /**
     * The geometric setup shared by the IWG and IQI checks: IP/IG geometry interpolators, the displacement
     * field interpolator, the integration rule and the pdv assembly map of the IG cell.
     */
    class Geo_Sens_Setup
    {
      public:
        uint mSpaceDim;
        uint mOrder;
        bool mIsSide;

        Geometry_Interpolator* mIPGI = nullptr;
        Geometry_Interpolator* mIGGI = nullptr;

        Vector< Vector< MSI::Dof_Type > > mDofTypes;

        Matrix< DDRMat > mIntegPoints;
        Matrix< DDRMat > mIntegWeights;
        Matrix< DDSMat > mGeoLocalAssembly;

        uint mNumDofs = 0;
        uint mNumPdvs = 0;

        Geo_Sens_Setup(
                uint aSpaceDim,
                uint aOrder,
                bool aIsSide )
                : mSpaceDim( aSpaceDim )
                , mOrder( aOrder )
                , mIsSide( aIsSide )
        {
            // IP element: rectangular quad / hex
            mtk::Geometry_Type tIPGeometryType = aSpaceDim == 2 ? mtk::Geometry_Type::QUAD : mtk::Geometry_Type::HEX;

            mtk::Interpolation_Order tOrder = aOrder == 1 ? mtk::Interpolation_Order::LINEAR : mtk::Interpolation_Order::QUADRATIC;

            mtk::Interpolation_Rule tIPRule(
                    tIPGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tOrder,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR );

            mIPGI = new Geometry_Interpolator( tIPRule, mtk::CellShape::RECTANGULAR, false, false );

            Matrix< DDRMat > tTHat = { { 0.0 }, { 1.0 } };
            Matrix< DDRMat > tXHat = rectangular_ip_coordinates( *mIPGI, aSpaceDim );
            mIPGI->set_coeff( tXHat, tTHat );

            // IG cell: linear simplex (bulk) or facet (side)
            mtk::Geometry_Type tIGGeometryType;
            if ( aSpaceDim == 2 )
            {
                tIGGeometryType = aIsSide ? mtk::Geometry_Type::LINE : mtk::Geometry_Type::TRI;
            }
            else
            {
                tIGGeometryType = aIsSide ? mtk::Geometry_Type::TRI : mtk::Geometry_Type::TET;
            }

            mtk::Interpolation_Rule tIGRule(
                    tIGGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR );

            mIGGI = new Geometry_Interpolator( tIGRule, tIPRule, mtk::CellShape::GENERAL, aIsSide, false );

            Matrix< DDRMat > tXIG = ig_cell_coordinates( aSpaceDim, aIsSide );

            mIGGI->set_space_coeff( tXIG );
            mIGGI->set_time_coeff( tTHat );
            mIGGI->set_space_param_coeff( ip_param_coordinates( tXIG ) );
            mIGGI->set_time_param_coeff( { { -1.0 }, { 1.0 } } );

            // integration rule on the IG cell
            mtk::Integration_Order tIntegOrder;
            if ( aSpaceDim == 2 )
            {
                tIntegOrder = aIsSide ? mtk::Integration_Order::BAR_3 : mtk::Integration_Order::TRI_3;
            }
            else
            {
                tIntegOrder = aIsSide ? mtk::Integration_Order::TRI_3 : mtk::Integration_Order::TET_4;
            }

            mtk::Integration_Rule tIntegRule(
                    tIGGeometryType,
                    mtk::Integration_Type::GAUSS,
                    tIntegOrder,
                    mtk::Geometry_Type::LINE,
                    mtk::Integration_Type::GAUSS,
                    mtk::Integration_Order::BAR_1 );

            mtk::Integrator tIntegrator( tIntegRule );
            tIntegrator.get_points( mIntegPoints );
            tIntegrator.get_weights( mIntegWeights );

            // all IG vertex coordinates are active pdvs
            uint tNumVertices = tXIG.n_rows();
            mGeoLocalAssembly.set_size( tNumVertices, aSpaceDim, -1 );
            for ( uint iVertex = 0; iVertex < tNumVertices; iVertex++ )
            {
                for ( uint iDim = 0; iDim < aSpaceDim; iDim++ )
                {
                    mGeoLocalAssembly( iVertex, iDim ) = iVertex * aSpaceDim + iDim;
                }
            }
            mNumPdvs = tNumVertices * aSpaceDim;

            // displacement dofs
            if ( aSpaceDim == 2 )
            {
                mDofTypes = { { MSI::Dof_Type::UX, MSI::Dof_Type::UY } };
            }
            else
            {
                mDofTypes = { { MSI::Dof_Type::UX, MSI::Dof_Type::UY, MSI::Dof_Type::UZ } };
            }
        }

        ~Geo_Sens_Setup()
        {
            delete mIPGI;
            delete mIGGI;
        }

        // create the displacement field interpolator on the IP element
        Field_Interpolator*
        create_displacement_FI()
        {
            mtk::Geometry_Type tIPGeometryType = mSpaceDim == 2 ? mtk::Geometry_Type::QUAD : mtk::Geometry_Type::HEX;

            mtk::Interpolation_Order tOrder = mOrder == 1 ? mtk::Interpolation_Order::LINEAR : mtk::Interpolation_Order::QUADRATIC;

            mtk::Interpolation_Rule tFIRule(
                    tIPGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tOrder,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR );

            Field_Interpolator* tFI = new Field_Interpolator( mSpaceDim, tFIRule, mIPGI, mDofTypes( 0 ) );

            uint tNumBases = tFI->get_number_of_space_time_bases();
            tFI->set_coeff( displacement_coefficients( tNumBases, mSpaceDim ) );

            mNumDofs = tNumBases * mSpaceDim;

            return tFI;
        }

        // create a scalar field interpolator on the IP element, the only residual dof type of the IWG
        Field_Interpolator*
        create_scalar_FI( MSI::Dof_Type aDofType )
        {
            mtk::Geometry_Type tIPGeometryType = mSpaceDim == 2 ? mtk::Geometry_Type::QUAD : mtk::Geometry_Type::HEX;

            mtk::Interpolation_Order tOrder = mOrder == 1 ? mtk::Interpolation_Order::LINEAR : mtk::Interpolation_Order::QUADRATIC;

            mtk::Interpolation_Rule tFIRule(
                    tIPGeometryType,
                    mtk::Interpolation_Type::LAGRANGE,
                    tOrder,
                    mtk::Interpolation_Type::LAGRANGE,
                    mtk::Interpolation_Order::LINEAR );

            Field_Interpolator* tFI = new Field_Interpolator( 1, tFIRule, mIPGI, { aDofType } );

            mNumDofs = tFI->get_number_of_space_time_bases();
            tFI->set_coeff( displacement_coefficients( mNumDofs, 1 ) );

            return tFI;
        }

        // let the scalar dof type own the residual (the displacements keep index 0 in the FI manager)
        void
        populate_set_scalar_dof_maps(
                Set*          aSet,
                MSI::Dof_Type aDofType )
        {
            aSet->mUniqueDofTypeMap( static_cast< int >( aDofType ) ) = 1;
            aSet->mLeaderDofTypeMap( static_cast< int >( aDofType ) ) = 1;

            const Matrix< DDSMat > tRange = { { 0, static_cast< sint >( mNumDofs ) - 1 } };

            aSet->mResDofAssemblyMap = { tRange, tRange };
        }

        // set the set maps for the displacement dof type
        void
        populate_set_dof_maps( Set* aSet )
        {
            aSet->mUniqueDofTypeList.resize( 100, MSI::Dof_Type::END_ENUM );

            aSet->mUniqueDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
            aSet->mUniqueDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;

            aSet->mLeaderDofTypeMap.set_size( static_cast< int >( MSI::Dof_Type::END_ENUM ) + 1, 1, -1 );
            aSet->mLeaderDofTypeMap( static_cast< int >( MSI::Dof_Type::UX ) ) = 0;

            aSet->mResDofAssemblyMap.resize( 1 );
            aSet->mResDofAssemblyMap( 0 ) = { { 0, static_cast< sint >( mNumDofs ) - 1 } };

            aSet->mJacDofAssemblyMap.resize( 1 );
            aSet->mJacDofAssemblyMap( 0 ) = { { 0, static_cast< sint >( mNumDofs ) - 1 } };

            aSet->mResidual.resize( 1 );
            aSet->mResidual( 0 ).set_size( mNumDofs, 1, 0.0 );
            aSet->mJacobian.set_size( mNumDofs, mNumDofs, 0.0 );
        }

        // set the evaluation point and return the integration weight
        real
        set_evaluation_point(
                Field_Interpolator_Manager& aFIManager,
                uint                        aGP )
        {
            Matrix< DDRMat > tLocalIntegPoint = mIntegPoints.get_column( aGP );
            aFIManager.set_space_time_from_local_IG_point( tLocalIntegPoint );

            return mIntegWeights( aGP ) * mIGGI->det_J();
        }
    };

    //------------------------------------------------------------------------------

    // elastic CM, plane stress in 2D
    // how a test property varies in space
    enum class Geo_Sens_Variation
    {
        CONSTANT,            // parameter-only value function
        VARYING_WITH_DER,    // spatially varying, with space derivative function
        VARYING_NO_DER       // spatially varying, without space derivative function
    };

    //------------------------------------------------------------------------------

    // property with the given value (at the origin) and spatial variation
    std::shared_ptr< Property >
    create_property(
            const Matrix< DDRMat >& aValue,
            Geo_Sens_Variation      aVariation )
    {
        std::shared_ptr< Property > tProp = std::make_shared< Property >();
        tProp->set_parameters( { aValue } );

        if ( aVariation == Geo_Sens_Variation::CONSTANT )
        {
            tProp->set_val_function( tConstValFunc_GeoSens );
        }
        else
        {
            tProp->set_val_function( tVaryingValFunc_GeoSens );
        }

        if ( aVariation == Geo_Sens_Variation::VARYING_WITH_DER )
        {
            tProp->set_space_derivative_functions( { tVaryingDerFunc_GeoSens } );
        }

        return tProp;
    }

    //------------------------------------------------------------------------------

    std::shared_ptr< Constitutive_Model >
    create_elastic_CM(
            uint               aSpaceDim,
            Model_Type         aModelType = Model_Type::PLANE_STRESS,
            Geo_Sens_Variation aVariation = Geo_Sens_Variation::CONSTANT )
    {
        std::shared_ptr< Property > tPropEMod = create_property( { { 2.0 } }, aVariation );
        std::shared_ptr< Property > tPropNu   = create_property( { { 0.3 } }, aVariation );

        CM_Factory tCMFactory;

        std::shared_ptr< Constitutive_Model > tCM = tCMFactory.create_CM( Constitutive_Type::STRUC_LIN_ISO );

        tCM->set_dof_type_list( tGeoSensDispDofTypes );
        tCM->set_property( tPropEMod, "YoungsModulus" );
        tCM->set_property( tPropNu, "PoissonRatio" );
        tCM->set_local_properties();
        tCM->set_model_type( aModelType );
        tCM->set_space_dim( aSpaceDim );

        return tCM;
    }

    //------------------------------------------------------------------------------

    // constant property
    std::shared_ptr< Property >
    create_const_property( const Matrix< DDRMat >& aValue )
    {
        std::shared_ptr< Property > tProp = std::make_shared< Property >();
        tProp->set_parameters( { aValue } );
        tProp->set_val_function( tConstValFunc_GeoSens );
        return tProp;
    }

    //------------------------------------------------------------------------------

    /**
     * compare analytical and FD dR/dp_geo of an IWG at all integration points of the IG cell
     * @return max relative difference over the integration points
     */
    real
    check_IWG_geometric_sensitivities(
            const std::shared_ptr< IWG >& aIWG,
            uint                          aSpaceDim,
            uint                          aOrder,
            bool                          aIsSide,
            bool                          aExpectAnalytical = true,
            MSI::Dof_Type                 aScalarDofType    = MSI::Dof_Type::UNDEFINED )
    {
        Geo_Sens_Setup tSetup( aSpaceDim, aOrder, aIsSide );

        // set
        Set* tSet = new Set();
        tSet->set_set_type( aIsSide ? Element_Type::SIDESET : Element_Type::BULK );
        aIWG->set_set_pointer( tSet );

        // field interpolators and set maps
        Vector< Field_Interpolator* > tFIs( 1, tSetup.create_displacement_FI() );
        tSetup.populate_set_dof_maps( tSet );

        // residual of a scalar field that depends on the displacements
        Vector< Vector< MSI::Dof_Type > > tDofTypes = tGeoSensDispDofTypes;
        if ( aScalarDofType != MSI::Dof_Type::UNDEFINED )
        {
            tDofTypes.push_back( { aScalarDofType } );
            tFIs.push_back( tSetup.create_scalar_FI( aScalarDofType ) );
            tSetup.populate_set_scalar_dof_maps( tSet, aScalarDofType );
            tSet->mResidual( 0 ).set_size( tSetup.mNumDofs, 1, 0.0 );
        }

        aIWG->get_global_dof_type_list();
        aIWG->mRequestedLeaderGlobalDofTypes = tDofTypes;

        // field interpolator manager
        Vector< Vector< gen::PDV_Type > >   tDummyDv;
        Vector< Vector< mtk::Field_Type > > tDummyField;
        Field_Interpolator_Manager          tFIManager( tDofTypes, tDummyDv, tDummyField, tSet );

        tFIManager.mFI                     = tFIs;
        tFIManager.mIPGeometryInterpolator = tSetup.mIPGI;
        tFIManager.mIGGeometryInterpolator = tSetup.mIGGI;

        tSet->mLeaderFIManager = &tFIManager;
        aIWG->set_field_interpolator_manager( &tFIManager );

        // geometry sensitivities
        tSet->mdRdp.resize( 2 );
        tSet->mdRdp( 1 ).set_size( tSetup.mNumDofs, tSetup.mNumPdvs, 0.0 );

        // the cluster measure contribution is shared by the FD and the analytical path
        aIWG->mActiveCMEAFlag = false;

        Vector< Matrix< IndexMat > > tVertexIndices( 0 );

        real tMaxError = 0.0;
        for ( uint iGP = 0; iGP < tSetup.mIntegPoints.n_cols(); iGP++ )
        {
            real tWStar = tSetup.set_evaluation_point( tFIManager, iGP );

            if ( aIsSide )
            {
                Matrix< DDRMat > tNormal;
                tSetup.mIGGI->get_normal( tNormal );
                aIWG->set_normal( tNormal );
            }

            // FD reference
            aIWG->reset_eval_flags();
            tSet->mdRdp( 1 ).fill( 0.0 );
            aIWG->compute_dRdp_FD_geometry(
                    tWStar,
                    tGeoSensPerturbation,
                    FDScheme_Type::POINT_3_CENTRAL,
                    tSetup.mGeoLocalAssembly,
                    tVertexIndices );
            Matrix< DDRMat > tdRdpFD = tSet->mdRdp( 1 );

            // the IWG must report analytical geometric sensitivities, or the FD fallback
            aIWG->reset_eval_flags();
            REQUIRE( aIWG->has_analytical_dRdp_geometry() == aExpectAnalytical );

            // analytical, or the FD fallback through the dispatcher
            aIWG->reset_eval_flags();
            tSet->mdRdp( 1 ).fill( 0.0 );
            aIWG->compute_dRdp_geometry(
                    tWStar,
                    tGeoSensPerturbation,
                    FDScheme_Type::POINT_3_CENTRAL,
                    tSetup.mGeoLocalAssembly,
                    tVertexIndices );
            Matrix< DDRMat > tdRdp = tSet->mdRdp( 1 );

            REQUIRE( norm( tdRdpFD ) > 0.0 );

            tMaxError = std::max( tMaxError, relative_difference( tdRdp, tdRdpFD ) );
        }

        // the FI manager deletes the field interpolators
        tFIManager.mIPGeometryInterpolator = nullptr;
        tFIManager.mIGGeometryInterpolator = nullptr;
        tSet->mLeaderFIManager             = nullptr;
        delete tSet;

        return tMaxError;
    }

    //------------------------------------------------------------------------------

    /**
     * compare analytical and FD dQI/dp_geo of an IQI at all integration points of the IG cell
     * @return max relative difference over the integration points
     */
    real
    check_IQI_geometric_sensitivities(
            const std::shared_ptr< IQI >& aIQI,
            uint                          aSpaceDim,
            uint                          aOrder,
            bool                          aExpectAnalytical = true )
    {
        Geo_Sens_Setup tSetup( aSpaceDim, aOrder, false );

        // set
        Set* tSet = new Set();
        tSet->set_set_type( Element_Type::BULK );
        aIQI->set_name( "QI" );
        aIQI->set_set_pointer( tSet );

        // field interpolators and set maps
        Vector< Field_Interpolator* > tFIs( 1, tSetup.create_displacement_FI() );
        tSetup.populate_set_dof_maps( tSet );

        aIQI->mRequestedLeaderGlobalDofTypes = tGeoSensDispDofTypes;

        // QI storage
        tSet->mRequestedIQINamesAssemblyMap[ "QI" ] = 0;
        tSet->mQI.resize( 1 );
        tSet->mQI( 0 ).set_size( 1, 1, 0.0 );

        // field interpolator manager
        Vector< Vector< gen::PDV_Type > >   tDummyDv;
        Vector< Vector< mtk::Field_Type > > tDummyField;
        Field_Interpolator_Manager          tFIManager( tGeoSensDispDofTypes, tDummyDv, tDummyField, tSet );

        tFIManager.mFI                     = tFIs;
        tFIManager.mIPGeometryInterpolator = tSetup.mIPGI;
        tFIManager.mIGGeometryInterpolator = tSetup.mIGGI;

        tSet->mLeaderFIManager = &tFIManager;
        aIQI->set_field_interpolator_manager( &tFIManager );

        // geometry sensitivities
        tSet->mdQIdp.resize( 2 );
        tSet->mdQIdp( 1 ).resize( 1 );
        tSet->mdQIdp( 1 )( 0 ).set_size( 1, tSetup.mNumPdvs, 0.0 );

        // the cluster measure contribution is shared by the FD and the analytical path
        aIQI->mActiveCMEAFlag = false;

        Vector< Matrix< IndexMat > > tVertexIndices( 0 );

        real tMaxError = 0.0;
        for ( uint iGP = 0; iGP < tSetup.mIntegPoints.n_cols(); iGP++ )
        {
            real tWStar = tSetup.set_evaluation_point( tFIManager, iGP );

            // FD reference
            aIQI->reset_eval_flags();
            tSet->mdQIdp( 1 )( 0 ).fill( 0.0 );
            aIQI->compute_dQIdp_FD_geometry(
                    tWStar,
                    tGeoSensPerturbation,
                    FDScheme_Type::POINT_3_CENTRAL,
                    tSetup.mGeoLocalAssembly,
                    tVertexIndices );
            Matrix< DDRMat > tdQIdpFD = tSet->mdQIdp( 1 )( 0 );

            // the IQI must report analytical geometric sensitivities, or the FD fallback
            aIQI->reset_eval_flags();
            REQUIRE( aIQI->has_analytical_dQIdp_geometry() == aExpectAnalytical );

            // analytical, or the FD fallback through the dispatcher
            aIQI->reset_eval_flags();
            tSet->mdQIdp( 1 )( 0 ).fill( 0.0 );
            aIQI->compute_dQIdp_geometry(
                    tWStar,
                    tGeoSensPerturbation,
                    FDScheme_Type::POINT_3_CENTRAL,
                    tSetup.mGeoLocalAssembly,
                    tVertexIndices );
            Matrix< DDRMat > tdQIdp = tSet->mdQIdp( 1 )( 0 );

            REQUIRE( norm( tdQIdpFD ) > 0.0 );

            tMaxError = std::max( tMaxError, relative_difference( tdQIdp, tdQIdpFD ) );
        }

        tFIManager.mIPGeometryInterpolator = nullptr;
        tFIManager.mIGGeometryInterpolator = nullptr;
        tSet->mLeaderFIManager             = nullptr;
        delete tSet;

        return tMaxError;
    }

    //------------------------------------------------------------------------------
}    // namespace

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Test_Strain_Layout", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Test_Strain_Layout]" )
{
    // the strain-displacement matrix built from dN/dx must reproduce CM_Struc_Linear::testStrain()
    for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
    {
        Vector< Model_Type > tModelTypes = { Model_Type::PLANE_STRESS };
        if ( iSpaceDim == 2 )
        {
            tModelTypes.push_back( Model_Type::PLANE_STRAIN );
        }

        for ( Model_Type tModelType : tModelTypes )
        {
            Geo_Sens_Setup tSetup( iSpaceDim, 2, false );

            Set tSet;
            tSet.set_set_type( Element_Type::BULK );

            Vector< Field_Interpolator* > tFIs( 1, tSetup.create_displacement_FI() );
            tSetup.populate_set_dof_maps( &tSet );

            Vector< Vector< gen::PDV_Type > >   tDummyDv;
            Vector< Vector< mtk::Field_Type > > tDummyField;
            Field_Interpolator_Manager          tFIManager( tGeoSensDispDofTypes, tDummyDv, tDummyField, &tSet );
            tFIManager.mFI                     = tFIs;
            tFIManager.mIPGeometryInterpolator = tSetup.mIPGI;
            tFIManager.mIGGeometryInterpolator = tSetup.mIGGI;

            std::shared_ptr< Constitutive_Model > tCM = create_elastic_CM( iSpaceDim, tModelType );
            tCM->set_field_interpolator_manager( &tFIManager );

            tSetup.set_evaluation_point( tFIManager, 0 );
            tCM->reset_eval_flags();

            CM_Struc_Linear* tCMStrucLinear = dynamic_cast< CM_Struc_Linear* >( tCM.get() );
            REQUIRE( tCMStrucLinear != nullptr );
            REQUIRE( tCMStrucLinear->has_spatial_strain_derivatives() );

            Matrix< DDRMat > tB;
            tCMStrucLinear->build_test_strain_from_gradient( tFIs( 0 )->dnNdxn( 1 ), tB );

            CHECK( relative_difference( tB, tCM->testStrain() ) < 1.0e-14 );

            tFIManager.mIPGeometryInterpolator = nullptr;
            tFIManager.mIGGeometryInterpolator = nullptr;
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IWG_Struc_Linear_Bulk", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IWG_Bulk]" )
{
    for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
    {
        for ( uint iOrder = 1; iOrder < 3; iOrder++ )
        {
            IWG_Factory tIWGFactory;

            std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_LINEAR_BULK );
            tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
            tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
            tIWG->set_constitutive_model( create_elastic_CM( iSpaceDim ), "ElastLinIso" );

            // bedding and body load
            tIWG->set_property( create_const_property( { { 0.7 } } ), "Bedding" );
            tIWG->set_property( create_const_property( Matrix< DDRMat >( iSpaceDim, 1, 0.4 ) ), "Load" );

            real tError = check_IWG_geometric_sensitivities( tIWG, iSpaceDim, iOrder, false );

            std::cout << "Analytic_Geo_Sens IWG_Struc_Linear_Bulk dim " << iSpaceDim << " order " << iOrder
                      << " max rel. error vs FD " << tError << '\n';

            CHECK( tError < tGeoSensTolerance );
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IWG_Struc_Linear_Bulk_Plane_Strain", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IWG_Bulk]" )
{
    IWG_Factory tIWGFactory;

    std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_LINEAR_BULK );
    tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
    tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
    tIWG->set_constitutive_model( create_elastic_CM( 2, Model_Type::PLANE_STRAIN ), "ElastLinIso" );

    real tError = check_IWG_geometric_sensitivities( tIWG, 2, 2, false );

    std::cout << "Analytic_Geo_Sens IWG_Struc_Linear_Bulk plane strain max rel. error vs FD " << tError << '\n';

    CHECK( tError < tGeoSensTolerance );
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IWG_Struc_Linear_Neumann", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IWG_Neumann]" )
{
    for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
    {
        for ( uint iOrder = 1; iOrder < 3; iOrder++ )
        {
            IWG_Factory tIWGFactory;

            std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_LINEAR_NEUMANN );
            tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
            tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );

            // traction and pressure
            Matrix< DDRMat > tTraction( iSpaceDim, 1, 0.3 );
            tTraction( 0 ) = -0.6;
            tIWG->set_property( create_const_property( tTraction ), "Traction" );
            tIWG->set_property( create_const_property( { { 0.8 } } ), "Pressure" );

            real tError = check_IWG_geometric_sensitivities( tIWG, iSpaceDim, iOrder, true );

            std::cout << "Analytic_Geo_Sens IWG_Struc_Linear_Neumann dim " << iSpaceDim << " order " << iOrder
                      << " max rel. error vs FD " << tError << '\n';

            CHECK( tError < tGeoSensTolerance );
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IWG_Struc_Linear_Dirichlet", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IWG_Dirichlet]" )
{
    Vector< IWG_Type > tIWGTypes = {
        IWG_Type::STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE,
        IWG_Type::STRUC_LINEAR_DIRICHLET_UNSYMMETRIC_NITSCHE
    };

    for ( IWG_Type tIWGType : tIWGTypes )
    {
        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            for ( uint iOrder = 1; iOrder < 3; iOrder++ )
            {
                std::shared_ptr< Constitutive_Model > tCM = create_elastic_CM( iSpaceDim );

                // Nitsche parameter, constant through its (empty) cluster
                std::shared_ptr< Property > tPropEMod = create_const_property( { { 2.0 } } );

                SP_Factory tSPFactory;

                std::shared_ptr< Stabilization_Parameter > tSPNitsche =
                        tSPFactory.create_SP( Stabilization_Type::DIRICHLET_NITSCHE );
                tSPNitsche->set_parameters( { { { 100.0 } } } );
                tSPNitsche->set_property( tPropEMod, "Material", mtk::Leader_Follower::LEADER );

                Cluster tCluster;
                tSPNitsche->set_cluster( &tCluster );

                IWG_Factory tIWGFactory;

                std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( tIWGType );
                tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
                tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                tIWG->set_stabilization_parameter( tSPNitsche, "DirichletNitsche" );
                tIWG->set_constitutive_model( tCM, "ElastLinIso" );

                Matrix< DDRMat > tImposedDisp( iSpaceDim, 1, 0.05 );
                tIWG->set_property( create_const_property( tImposedDisp ), "Dirichlet" );

                real tError = check_IWG_geometric_sensitivities( tIWG, iSpaceDim, iOrder, true );

                std::cout << "Analytic_Geo_Sens IWG_Struc_Linear_Dirichlet type " << static_cast< uint >( tIWGType )
                          << " dim " << iSpaceDim << " order " << iOrder << " max rel. error vs FD " << tError << '\n';

                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IQI_Volume", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IQI_Volume]" )
{
    for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
    {
        IQI_Factory tIQIFactory;

        std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::VOLUME );
        tIQI->set_property( create_const_property( { { 1.3 } } ), "Density", mtk::Leader_Follower::LEADER );

        real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, 1 );

        std::cout << "Analytic_Geo_Sens IQI_Volume dim " << iSpaceDim << " max rel. error vs FD " << tError << '\n';

        CHECK( tError < tGeoSensTolerance );
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IQI_Strain_Energy", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IQI_Strain_Energy]" )
{
    for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
    {
        for ( uint iOrder = 1; iOrder < 3; iOrder++ )
        {
            IQI_Factory tIQIFactory;

            std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::STRAIN_ENERGY );
            tIQI->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
            tIQI->set_constitutive_model( create_elastic_CM( iSpaceDim ), "Elast", mtk::Leader_Follower::LEADER );
            tIQI->set_property( create_const_property( { { 0.7 } } ), "Bedding", mtk::Leader_Follower::LEADER );

            real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, iOrder );

            std::cout << "Analytic_Geo_Sens IQI_Strain_Energy dim " << iSpaceDim << " order " << iOrder
                      << " max rel. error vs FD " << tError << '\n';

            CHECK( tError < tGeoSensTolerance );
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IQI_Max_Stress", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IQI_Max_Stress]" )
{
    // P-norm ( Exponent ) and shifted KS ( KSParameter ) integrands
    for ( uint iAggregation = 0; iAggregation < 2; iAggregation++ )
    {
        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            for ( uint iOrder = 1; iOrder < 3; iOrder++ )
            {
                IQI_Factory tIQIFactory;

                std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::MAX_VON_MISES_STRESS );
                tIQI->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                tIQI->set_constitutive_model( create_elastic_CM( iSpaceDim ), "ElastLinIso", mtk::Leader_Follower::LEADER );
                tIQI->set_property( create_const_property( { { 0.5 } } ), "ReferenceValue", mtk::Leader_Follower::LEADER );
                if ( iAggregation == 0 )
                {
                    tIQI->set_property( create_const_property( { { 8.0 } } ), "Exponent", mtk::Leader_Follower::LEADER );
                    tIQI->set_property( create_const_property( { { 0.0 } } ), "Shift", mtk::Leader_Follower::LEADER );
                }
                else
                {
                    tIQI->set_property( create_const_property( { { 5.0 } } ), "KSParameter", mtk::Leader_Follower::LEADER );
                    tIQI->set_property( create_const_property( { { 2.0 } } ), "Shift", mtk::Leader_Follower::LEADER );
                }

                real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, iOrder );

                std::cout << "Analytic_Geo_Sens IQI_Max_Stress " << ( iAggregation == 0 ? "P-norm" : "KS" ) << " dim " << iSpaceDim
                          << " order " << iOrder << " max rel. error vs FD " << tError << '\n';

                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

// spatially varying properties (MB-062, IQI audit B-5)

TEST_CASE( "Analytic_Geo_Sens_Varying_IWG_Struc_Linear_Bulk", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Varying]" )
{
    // E(x), nu(x), bedding(x), load(x), thickness(x): with space derivatives (analytical), without one (FD fallback)
    Vector< Geo_Sens_Variation > tVariations = { Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER };

    for ( Geo_Sens_Variation tVariation : tVariations )
    {
        const bool tExpectAnalytical = tVariation == Geo_Sens_Variation::VARYING_WITH_DER;

        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            Vector< Model_Type > tModelTypes = { Model_Type::PLANE_STRESS };
            if ( iSpaceDim == 2 )
            {
                tModelTypes.push_back( Model_Type::PLANE_STRAIN );
            }

            for ( Model_Type tModelType : tModelTypes )
            {
                for ( uint iOrder = 1; iOrder < 3; iOrder++ )
                {
                    IWG_Factory tIWGFactory;

                    std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_LINEAR_BULK );
                    tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
                    tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                    tIWG->set_constitutive_model( create_elastic_CM( iSpaceDim, tModelType, tVariation ), "ElastLinIso" );

                    // the IWG properties vary in space with a derivative; only the CM properties switch
                    tIWG->set_property( create_property( { { 0.7 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Bedding" );
                    tIWG->set_property( create_property( Matrix< DDRMat >( iSpaceDim, 1, 0.4 ), Geo_Sens_Variation::VARYING_WITH_DER ), "Load" );
                    tIWG->set_property( create_property( { { 1.2 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Thickness" );

                    real tError = check_IWG_geometric_sensitivities( tIWG, iSpaceDim, iOrder, false, tExpectAnalytical );

                    std::cout << "Analytic_Geo_Sens Varying IWG_Struc_Linear_Bulk analytical " << tExpectAnalytical
                              << " dim " << iSpaceDim << " model " << static_cast< uint >( tModelType ) << " order " << iOrder
                              << " max rel. error vs FD " << tError << '\n';

                    CHECK( tError < tGeoSensTolerance );
                }
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Varying_IWG_Struc_Linear_Neumann", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Varying]" )
{
    // traction(x), pressure(x), thickness(x)
    Vector< Geo_Sens_Variation > tVariations = { Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER };

    for ( Geo_Sens_Variation tVariation : tVariations )
    {
        const bool tExpectAnalytical = tVariation == Geo_Sens_Variation::VARYING_WITH_DER;

        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            for ( uint iOrder = 1; iOrder < 3; iOrder++ )
            {
                IWG_Factory tIWGFactory;

                std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_LINEAR_NEUMANN );
                tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
                tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );

                Matrix< DDRMat > tTraction( iSpaceDim, 1, 0.3 );
                tTraction( 0 ) = -0.6;
                tIWG->set_property( create_property( tTraction, tVariation ), "Traction" );
                tIWG->set_property( create_property( { { 0.8 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Pressure" );
                tIWG->set_property( create_property( { { 1.2 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Thickness" );

                real tError = check_IWG_geometric_sensitivities( tIWG, iSpaceDim, iOrder, true, tExpectAnalytical );

                std::cout << "Analytic_Geo_Sens Varying IWG_Struc_Linear_Neumann analytical " << tExpectAnalytical
                          << " dim " << iSpaceDim << " order " << iOrder << " max rel. error vs FD " << tError << '\n';

                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Varying_IWG_Struc_Linear_Dirichlet", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Varying]" )
{
    // E(x), nu(x) in the CM and in the Nitsche SP, imposed displacement u_D(x)
    Vector< Geo_Sens_Variation > tVariations = { Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER };

    Vector< IWG_Type > tIWGTypes = {
        IWG_Type::STRUC_LINEAR_DIRICHLET_SYMMETRIC_NITSCHE,
        IWG_Type::STRUC_LINEAR_DIRICHLET_UNSYMMETRIC_NITSCHE
    };

    for ( Geo_Sens_Variation tVariation : tVariations )
    {
        const bool tExpectAnalytical = tVariation == Geo_Sens_Variation::VARYING_WITH_DER;

        for ( IWG_Type tIWGType : tIWGTypes )
        {
            for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
            {
                for ( uint iOrder = 1; iOrder < 3; iOrder++ )
                {
                    std::shared_ptr< Constitutive_Model > tCM = create_elastic_CM( iSpaceDim, Model_Type::PLANE_STRESS, Geo_Sens_Variation::VARYING_WITH_DER );

                    SP_Factory tSPFactory;

                    std::shared_ptr< Stabilization_Parameter > tSPNitsche =
                            tSPFactory.create_SP( Stabilization_Type::DIRICHLET_NITSCHE );
                    tSPNitsche->set_parameters( { { { 100.0 } } } );
                    tSPNitsche->set_property( create_property( { { 2.0 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Material", mtk::Leader_Follower::LEADER );

                    Cluster tCluster;
                    tSPNitsche->set_cluster( &tCluster );

                    IWG_Factory tIWGFactory;

                    std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( tIWGType );
                    tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
                    tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                    tIWG->set_stabilization_parameter( tSPNitsche, "DirichletNitsche" );
                    tIWG->set_constitutive_model( tCM, "ElastLinIso" );

                    Matrix< DDRMat > tImposedDisp( iSpaceDim, 1, 0.05 );
                    tIWG->set_property( create_property( tImposedDisp, tVariation ), "Dirichlet" );

                    real tError = check_IWG_geometric_sensitivities( tIWG, iSpaceDim, iOrder, true, tExpectAnalytical );

                    std::cout << "Analytic_Geo_Sens Varying IWG_Struc_Linear_Dirichlet analytical " << tExpectAnalytical
                              << " type " << static_cast< uint >( tIWGType ) << " dim " << iSpaceDim << " order " << iOrder
                              << " max rel. error vs FD " << tError << '\n';

                    CHECK( tError < tGeoSensTolerance );
                }
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Varying_IQI_Max_Stress", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Varying]" )
{
    // E(x), nu(x): analytical with space derivatives (dC/dx eps term), FD fallback without;
    // a spatially varying aggregation property (ReferenceValue(x)) always takes the FD fallback
    struct Max_Stress_Case
    {
        Geo_Sens_Variation mCMVariation;
        Geo_Sens_Variation mRefVariation;
        bool               mExpectAnalytical;
    };
    Vector< Max_Stress_Case > tCases = {
        { Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::CONSTANT, true },
        { Geo_Sens_Variation::VARYING_NO_DER, Geo_Sens_Variation::CONSTANT, false },
        { Geo_Sens_Variation::CONSTANT, Geo_Sens_Variation::VARYING_WITH_DER, false }
    };

    for ( const Max_Stress_Case& tCase : tCases )
    {
        // P-norm ( Exponent ) and shifted KS ( KSParameter ) integrands
        for ( uint iAggregation = 0; iAggregation < 2; iAggregation++ )
        {
            for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
            {
                IQI_Factory tIQIFactory;

                std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::MAX_VON_MISES_STRESS );
                tIQI->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                tIQI->set_constitutive_model( create_elastic_CM( iSpaceDim, Model_Type::PLANE_STRESS, tCase.mCMVariation ), "ElastLinIso", mtk::Leader_Follower::LEADER );
                tIQI->set_property( create_property( { { 0.5 } }, tCase.mRefVariation ), "ReferenceValue", mtk::Leader_Follower::LEADER );
                if ( iAggregation == 0 )
                {
                    tIQI->set_property( create_const_property( { { 8.0 } } ), "Exponent", mtk::Leader_Follower::LEADER );
                    tIQI->set_property( create_const_property( { { 0.0 } } ), "Shift", mtk::Leader_Follower::LEADER );
                }
                else
                {
                    tIQI->set_property( create_const_property( { { 5.0 } } ), "KSParameter", mtk::Leader_Follower::LEADER );
                    tIQI->set_property( create_const_property( { { 2.0 } } ), "Shift", mtk::Leader_Follower::LEADER );
                }

                real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, 1, tCase.mExpectAnalytical );

                std::cout << "Analytic_Geo_Sens Varying IQI_Max_Stress " << ( iAggregation == 0 ? "P-norm" : "KS" )
                          << " analytical " << tCase.mExpectAnalytical << " dim " << iSpaceDim
                          << " max rel. error vs FD " << tError << '\n';

                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Varying_IQI_Volume", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Varying]" )
{
    // density rho(x)
    Vector< Geo_Sens_Variation > tVariations = { Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER };

    for ( Geo_Sens_Variation tVariation : tVariations )
    {
        const bool tExpectAnalytical = tVariation == Geo_Sens_Variation::VARYING_WITH_DER;

        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            IQI_Factory tIQIFactory;

            std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::VOLUME );
            tIQI->set_property( create_property( { { 1.3 } }, tVariation ), "Density", mtk::Leader_Follower::LEADER );

            real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, 1, tExpectAnalytical );

            std::cout << "Analytic_Geo_Sens Varying IQI_Volume analytical " << tExpectAnalytical << " dim " << iSpaceDim
                      << " max rel. error vs FD " << tError << '\n';

            CHECK( tError < tGeoSensTolerance );
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Varying_IQI_Strain_Energy", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Varying]" )
{
    // E(x), nu(x), bedding(x), thickness(x)
    Vector< Geo_Sens_Variation > tVariations = { Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER };

    for ( Geo_Sens_Variation tVariation : tVariations )
    {
        const bool tExpectAnalytical = tVariation == Geo_Sens_Variation::VARYING_WITH_DER;

        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            for ( uint iOrder = 1; iOrder < 3; iOrder++ )
            {
                IQI_Factory tIQIFactory;

                std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::STRAIN_ENERGY );
                tIQI->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                tIQI->set_constitutive_model( create_elastic_CM( iSpaceDim, Model_Type::PLANE_STRESS, tVariation ), "Elast", mtk::Leader_Follower::LEADER );
                tIQI->set_property( create_property( { { 0.7 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Bedding", mtk::Leader_Follower::LEADER );
                tIQI->set_property( create_property( { { 1.2 } }, Geo_Sens_Variation::VARYING_WITH_DER ), "Thickness", mtk::Leader_Follower::LEADER );

                real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, iOrder, tExpectAnalytical );

                std::cout << "Analytic_Geo_Sens Varying IQI_Strain_Energy analytical " << tExpectAnalytical
                          << " dim " << iSpaceDim << " order " << iOrder << " max rel. error vs FD " << tError << '\n';

                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IWG_Struc_Stress", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IWG_Struc_Stress]" )
{
    const Vector< Vector< MSI::Dof_Type > > tStressDofTypes = { { MSI::Dof_Type::STRESS_DOF } };

    for ( Geo_Sens_Variation tVariation : { Geo_Sens_Variation::CONSTANT, Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER } )
    {
        // without the space derivatives of the properties, the FD path is used
        const bool tExpectAnalytical = tVariation != Geo_Sens_Variation::VARYING_NO_DER;

        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            for ( uint iOrder = 1; iOrder < 3; iOrder++ )
            {
                IWG_Factory tIWGFactory;

                std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_VON_MISES_STRESS );
                tIWG->set_residual_dof_type( tStressDofTypes );
                tIWG->set_dof_type_list( { { MSI::Dof_Type::UX }, { MSI::Dof_Type::STRESS_DOF } }, mtk::Leader_Follower::LEADER );
                tIWG->set_constitutive_model( create_elastic_CM( iSpaceDim, Model_Type::PLANE_STRESS, tVariation ), "ElastLinIso", mtk::Leader_Follower::LEADER );
                tIWG->set_property( create_property( { { 1.3 } }, tVariation ), "Thickness", mtk::Leader_Follower::LEADER );

                const real tError = check_IWG_geometric_sensitivities(
                        tIWG, iSpaceDim, iOrder, false, tExpectAnalytical, MSI::Dof_Type::STRESS_DOF );

                CAPTURE( static_cast< int >( tVariation ), iSpaceDim, iOrder, tError );
                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_IQI_Max_Dof", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_IQI_Max_Dof]" )
{
    for ( Geo_Sens_Variation tVariation : { Geo_Sens_Variation::CONSTANT, Geo_Sens_Variation::VARYING_WITH_DER, Geo_Sens_Variation::VARYING_NO_DER } )
    {
        const bool tExpectAnalytical = tVariation != Geo_Sens_Variation::VARYING_NO_DER;

        for ( uint iSpaceDim = 2; iSpaceDim < 4; iSpaceDim++ )
        {
            for ( uint iOrder = 1; iOrder < 3; iOrder++ )
            {
                IQI_Factory tIQIFactory;

                // ( UY / 0.2 + 1 )^4 with a weight that varies in space
                std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::MAX_DOF );
                tIQI->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
                tIQI->set_quantity_dof_type( { MSI::Dof_Type::UX, MSI::Dof_Type::UY } );
                tIQI->set_output_type_index( 1 );
                tIQI->set_parameters( { { { 0.2 } }, { { 4.0 } }, { { -1.0 } }, { { 1.0 } } } );
                tIQI->set_property( create_property( { { 0.7 } }, tVariation ), "Weight", mtk::Leader_Follower::LEADER );

                const real tError = check_IQI_geometric_sensitivities( tIQI, iSpaceDim, iOrder, tExpectAnalytical );

                CAPTURE( static_cast< int >( tVariation ), iSpaceDim, iOrder, tError );
                CHECK( tError < tGeoSensTolerance );
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Element_Without_Volume", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Element_Without_Volume]" )
{
    // a cut can leave a tetrahedron whose four vertices lie in one plane: its volume is zero, but the derivatives of the volume are not
    Geo_Sens_Setup tSetup( 3, 1, false );

    const Matrix< DDRMat > tXIG = { { 0.3, 0.2, 0.25 }, { 1.5, 0.3, 0.25 }, { 0.6, 1.2, 0.25 }, { 0.7, 0.5, 0.25 } };
    tSetup.mIGGI->set_space_coeff( tXIG );
    tSetup.mIGGI->set_space_param_coeff( ip_param_coordinates( tXIG ) );

    Set* tSet = new Set();
    tSet->set_set_type( Element_Type::BULK );
    tSet->mIntegPoints  = tSetup.mIntegPoints;
    tSet->mIntegWeights = tSetup.mIntegWeights;

    Vector< Field_Interpolator* > tFIs( 1, tSetup.create_displacement_FI() );
    tSetup.populate_set_dof_maps( tSet );

    Vector< Vector< gen::PDV_Type > >   tDummyDv;
    Vector< Vector< mtk::Field_Type > > tDummyField;
    Field_Interpolator_Manager          tFIManager( tGeoSensDispDofTypes, tDummyDv, tDummyField, tSet );

    tFIManager.mFI                     = tFIs;
    tFIManager.mIPGeometryInterpolator = tSetup.mIPGI;
    tFIManager.mIGGeometryInterpolator = tSetup.mIGGI;
    tSet->mLeaderFIManager             = &tFIManager;

    REQUIRE( tSetup.set_evaluation_point( tFIManager, 0 ) == 0.0 );

    // volume
    IQI_Factory            tIQIFactory;
    std::shared_ptr< IQI > tIQI = tIQIFactory.create_IQI( IQI_Type::VOLUME );
    tIQI->set_name( "QI" );
    tIQI->set_set_pointer( tSet );
    tIQI->set_field_interpolator_manager( &tFIManager );
    tIQI->mActiveCMEAFlag                     = false;
    tSet->mRequestedIQINamesAssemblyMap[ "QI" ] = 0;
    tSet->mQI.resize( 1 );
    tSet->mQI( 0 ).set_size( 1, 1, 0.0 );
    tSet->mdQIdp.resize( 2 );
    tSet->mdQIdp( 1 ).resize( 1 );
    tSet->mdQIdp( 1 )( 0 ).set_size( 1, tSetup.mNumPdvs, 0.0 );

    tIQI->compute_dQIdp_FD_geometry_elementwise_bulk( tGeoSensPerturbation, FDScheme_Type::POINT_3_CENTRAL, tSetup.mGeoLocalAssembly );

    // moving the fourth vertex out of the plane adds a third of the area of the opposite face; in-plane moves add nothing
    const real              tArea   = 0.5 * ( 1.2 * 1.0 - 0.1 * 0.3 );
    const Matrix< DDRMat >& tdVdp   = tSet->mdQIdp( 1 )( 0 );
    real                    tZTotal = 0.0;
    for ( uint iVertex = 0; iVertex < 4; iVertex++ )
    {
        CHECK( std::abs( tdVdp( 3 * iVertex ) ) < 1.0e-9 );
        CHECK( std::abs( tdVdp( 3 * iVertex + 1 ) ) < 1.0e-9 );
        tZTotal += tdVdp( 3 * iVertex + 2 );
    }
    CHECK( std::abs( tdVdp( 11 ) ) == Approx( tArea / 3.0 ).epsilon( 1.0e-6 ) );
    CHECK( std::abs( tZTotal ) < 1.0e-9 );

    // residual of the bulk IWG
    IWG_Factory            tIWGFactory;
    std::shared_ptr< IWG > tIWG = tIWGFactory.create_IWG( IWG_Type::STRUC_LINEAR_BULK );
    tIWG->set_residual_dof_type( tGeoSensDispDofTypes );
    tIWG->set_dof_type_list( tGeoSensDispDofTypes, mtk::Leader_Follower::LEADER );
    tIWG->set_constitutive_model( create_elastic_CM( 3 ), "ElastLinIso" );
    tIWG->set_set_pointer( tSet );
    tIWG->get_global_dof_type_list();
    tIWG->mRequestedLeaderGlobalDofTypes = tGeoSensDispDofTypes;
    tIWG->set_field_interpolator_manager( &tFIManager );
    tIWG->mActiveCMEAFlag = false;
    tSet->mdRdp.resize( 2 );
    tSet->mdRdp( 1 ).set_size( tSetup.mNumDofs, tSetup.mNumPdvs, 0.0 );

    tIWG->compute_dRdp_FD_geometry_elementwise_bulk( tGeoSensPerturbation, FDScheme_Type::POINT_3_CENTRAL, tSetup.mGeoLocalAssembly );

    const real tNorm = norm( tSet->mdRdp( 1 ) );
    CHECK( std::isfinite( tNorm ) );
    CHECK( tNorm > 0.0 );

    // the FI manager deletes the field interpolators
    tFIManager.mIPGeometryInterpolator = nullptr;
    tFIManager.mIGGeometryInterpolator = nullptr;
    tSet->mLeaderFIManager             = nullptr;
    delete tSet;
}

//------------------------------------------------------------------------------

TEST_CASE( "Analytic_Geo_Sens_Flat_Element", "[fem],[Analytic_Geo_Sens],[Analytic_Geo_Sens_Flat_Element]" )
{
    // elements whose vertices lie in one plane have no relative derivative of the volume and must be found, also when rounding leaves
    // them a small volume; elements that are only thin must not be mistaken for them
    Geo_Sens_Setup tSetup( 3, 1, false );

    std::mt19937                         tRandom( 1 );
    std::uniform_int_distribution< int > tCoordinate( 1, 19 );
    std::uniform_int_distribution< int > tWeight( 1, 9 );

    uint tNumThin = 0;
    for ( uint iTet = 0; iTet < 2000; iTet++ )
    {
        // three vertices, and a fourth one in their plane
        Matrix< DDRMat > tVertices( 4, 3, 0.0 );
        const real       tWeights[ 3 ] = { (real)tWeight( tRandom ), (real)tWeight( tRandom ), (real)tWeight( tRandom ) };
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            for ( uint iVertex = 0; iVertex < 3; iVertex++ )
            {
                tVertices( iVertex, iDim ) = 0.1 * tCoordinate( tRandom );
                tVertices( 3, iDim ) += tWeights[ iVertex ] * tVertices( iVertex, iDim );
            }
            tVertices( 3, iDim ) /= tWeights[ 0 ] + tWeights[ 1 ] + tWeights[ 2 ];
        }
        tSetup.mIGGI->set_space_coeff( tVertices );
        tSetup.mIGGI->set_space_time( tSetup.mIntegPoints.get_column( 0 ) );
        REQUIRE( is_flat_ig_cell( tSetup.mIGGI ) );

        // move the fourth vertex by a hundred-millionth of the size of the element
        tVertices( 3, 2 ) += 1.0e-8;
        tSetup.mIGGI->set_space_coeff( tVertices );
        tSetup.mIGGI->set_space_time( tSetup.mIntegPoints.get_column( 0 ) );

        // three vertices in a line, or in a plane with the direction of the move
        if ( is_flat_ig_cell( tSetup.mIGGI ) )
        {
            continue;
        }
        tNumThin++;

        Matrix< DDRMat > tdMeasure;
        REQUIRE_NOTHROW( eval_ig_measure_derivatives( tSetup.mIGGI, false, tdMeasure ) );

        // the volume is proportional to that distance
        REQUIRE( tdMeasure( 3, 2 ) * 1.0e-8 == Approx( 1.0 ).epsilon( 1.0e-5 ) );
    }
    CHECK( tNumThin > 1900 );
}
