/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * Embedded_Plate_Bracket.cpp
 *
 * A solid block on a wall carries a thin plate that is rotated about all three axes.
 * The plate has no thickness in the mesh: its stretch, bending and shear stiffness are integrated
 * over a surface that cuts the background grid. See example_documentation.dox.
 *
 * Units: mm, N, MPa.
 *
 * Environment variables, for studies only (the test uses the defaults):
 *   BRACKET_CELL   cell size along x, mostly along the plate (default 5)
 *   BRACKET_REFINE halve the cells at the joint n times      (default 0)
 *   BRACKET_SOLID  1 = mesh the plate as an ordinary solid   (default 0)
 */

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_Bitset.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_HMR_Element.hpp"
#include "cl_MSI_Equation_Object.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "cl_DLA_Solver_Interface.hpp"
#include "parameters.hpp"
#include "fn_trans.hpp"

#include "AztecOO.h"

#ifdef __cplusplus
extern "C" {
#endif

namespace moris
{
    //------------------------------------------------------------------------------
    // Settings

    static real
    get_setting( const char* aName, real aDefault )
    {
        const char* tValue = std::getenv( aName );
        return tValue ? std::atof( tValue ) : aDefault;
    }

    // The plate bends where it leaves the block, so the cells are short along x. They can be long across and through the plate.
    // With local refinement at the joint, the cells start as cubes of 10 instead.
    const uint tRefine        = (uint)get_setting( "BRACKET_REFINE", 0.0 );
    const real tCellSize[ 3 ] = { get_setting( "BRACKET_CELL", tRefine > 0 ? 10.0 : 5.0 ), tRefine > 0 ? 10.0 : 14.0, 10.0 };
    const real tCell          = tCellSize[ 2 ];    // through the plate
    const bool tSolidPlate    = get_setting( "BRACKET_SOLID", 0.0 ) > 0.5;

    // steel
    const real tEmod = 210000.0;
    const real tNu   = 0.3;

    // plate
    const real tThickness = 6.0;
    const real tWidth     = 80.0;
    const real tLength    = 150.0;    // from the block to the tip, along the plate's center line
    const real tForce     = 1000.0;   // total, straight down, spread evenly over the plate

    // block: from the wall x = 0 to tBlockFront, and these ranges in y and z
    const real tBlockFront    = 60.7;
    const real tBlockMin[ 2 ] = { 11.3, 12.1 };
    const real tBlockMax[ 2 ] = { 111.3, 112.1 };

    // plate frame: yaw, pitch and roll. e1 runs along the plate, e2 across it, n is its normal
    const real tYaw   = 0.20;
    const real tPitch = 0.35;
    const real tRoll  = 0.15;
    const real ca = std::cos( tYaw ), sa = std::sin( tYaw ), cb = std::cos( tPitch ), sb = std::sin( tPitch ), cc = std::cos( tRoll ), sc = std::sin( tRoll );

    const real e1[ 3 ] = { ca * cb, sa * cb, sb };
    const real e2[ 3 ] = { -ca * sb * sc - sa * cc, -sa * sb * sc + ca * cc, cb * sc };
    const real n[ 3 ]  = { -ca * sb * cc + sa * sc, -sa * sb * cc - ca * sc, cb * cc };

    // middle of the joint, on the front face of the block
    const real tJoint[ 3 ] = { tBlockFront, 58.6, 63.4 };

    // The surface needs grid functions on one side only. This thin layer below it supplies them; it has no stiffness of its own.
    const real tLayer = 0.3 * tCell / std::pow( 2.0, tRefine );

    // surface loads and thin-plate factors
    const real tPressure = tForce / ( tWidth * tLength );
    const real tShearMod = tEmod / ( 2.0 * ( 1.0 + tNu ) );
    const real tThin     = tThickness * tThickness / ( tThickness * tThickness + 0.3 * tCell * tCell );    // avoids shear locking
    const real tSoft     = tEmod * tThickness / tCell * tThin;                                             // scale of the stabilization

    static real
    distance( const real* aDir, const Matrix< DDRMat >& aX )
    {
        return aDir[ 0 ] * ( aX( 0 ) - tJoint[ 0 ] ) + aDir[ 1 ] * ( aX( 1 ) - tJoint[ 1 ] ) + aDir[ 2 ] * ( aX( 2 ) - tJoint[ 2 ] );
    }

    //------------------------------------------------------------------------------
    // Geometry. A positive value sets the bit of the geometry.

    real Plate_Top( const Matrix< DDRMat >& aX, const Vector< real >& ) { return distance( n, aX ) - ( tSolidPlate ? 0.5 * tThickness : 0.0 ); }
    real Plate_Bottom( const Matrix< DDRMat >& aX, const Vector< real >& ) { return distance( n, aX ) + ( tSolidPlate ? 0.5 * tThickness : tLayer ); }
    real Plate_Tip( const Matrix< DDRMat >& aX, const Vector< real >& ) { return distance( e1, aX ) - tLength; }
    real Plate_Left( const Matrix< DDRMat >& aX, const Vector< real >& ) { return distance( e2, aX ) + 0.5 * tWidth; }
    real Plate_Right( const Matrix< DDRMat >& aX, const Vector< real >& ) { return distance( e2, aX ) - 0.5 * tWidth; }
    real Block_Front( const Matrix< DDRMat >& aX, const Vector< real >& ) { return aX( 0 ) - tBlockFront; }
    real Block_Y0( const Matrix< DDRMat >& aX, const Vector< real >& ) { return aX( 1 ) - tBlockMin[ 0 ]; }
    real Block_Y1( const Matrix< DDRMat >& aX, const Vector< real >& ) { return aX( 1 ) - tBlockMax[ 0 ]; }
    real Block_Z0( const Matrix< DDRMat >& aX, const Vector< real >& ) { return aX( 2 ) - tBlockMin[ 1 ]; }
    real Block_Z1( const Matrix< DDRMat >& aX, const Vector< real >& ) { return aX( 2 ) - tBlockMax[ 1 ]; }

    // Smaller cells along the joint, where the plate goes over into the block: 1 = refine, 0 = keep
    sint
    Refine_Joint( hmr::Element* aElement, const Matrix< DDRMat >& )
    {
        Matrix< DDRMat > tCorners = aElement->get_vertex_coords();
        Matrix< DDRMat > tCenter( 1, 3, 0.0 );
        real             tSize = 0.0;
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            real tMin = tCorners( 0, iDim );
            real tMax = tMin;
            for ( uint iNode = 1; iNode < tCorners.n_rows(); iNode++ )
            {
                tMin = std::min( tMin, tCorners( iNode, iDim ) );
                tMax = std::max( tMax, tCorners( iNode, iDim ) );
            }
            tCenter( iDim ) = 0.5 * ( tMin + tMax );
            tSize           = std::max( tSize, tMax - tMin );
        }

        return std::abs( tCenter( 0 ) - tBlockFront ) < 1.5 * tSize
            && std::abs( distance( n, tCenter ) ) < 1.5 * tSize
            && std::abs( distance( e2, tCenter ) ) < 0.5 * tWidth + tSize;
    }

    // 0 = empty, 1 = block and plate layer, 2 = empty space above the plate.
    // Block and plate share phase 1, so they share one displacement field and the joint carries force and moment.
    uint
    Phase_Index( const Bitset< 10 >& aSigns )
    {
        if ( !aSigns.test( 5 ) )
        {
            return ( aSigns.test( 6 ) && !aSigns.test( 7 ) && aSigns.test( 8 ) && !aSigns.test( 9 ) ) ? 1 : 0;
        }

        if ( aSigns.test( 2 ) || !aSigns.test( 3 ) || aSigns.test( 4 ) || !aSigns.test( 1 ) )
        {
            return 0;
        }

        return aSigns.test( 0 ) ? 2 : 1;
    }

    //------------------------------------------------------------------------------
    // Weak forms

    static Matrix< DDRMat >
    get_point( fem::Field_Interpolator_Manager* aFIManager )
    {
        return aFIManager->get_IG_geometry_interpolator()->valx();
    }

    static bool
    is_block( fem::Field_Interpolator_Manager* aFIManager )
    {
        return get_point( aFIManager )( 0 ) < tBlockFront;
    }

    // side set iside_b0_1_b1_2 also holds the part of the block's front face above the plate
    static bool
    is_plate_surface( fem::Field_Interpolator_Manager* aFIManager )
    {
        Matrix< DDRMat > tX = get_point( aFIManager );
        return !tSolidPlate && std::abs( distance( n, tX ) ) < 1.0e-6 * tCell && tX( 0 ) > tBlockFront + 1.0e-6 * tCell;
    }

    // A weak form with the stiffness B^T * C * B. The rows of B are built from global derivatives of the shape functions.
    struct Weak_Form
    {
        const Matrix< DDRMat >& mG;    // first derivatives:  x, y, z
        const Matrix< DDRMat >& mH;    // second derivatives: xx, yy, zz, yz, xz, xy
        uint                    mNumBases;
        Matrix< DDRMat >        mB;
        Matrix< DDRMat >        mC;

        Weak_Form( fem::Field_Interpolator* aFI, uint aNumRows )
                : mG( aFI->dnNdxn( 1 ) )
                , mH( aFI->dnNdxn( 2 ) )
                , mNumBases( mG.n_cols() )
                , mB( aNumRows, 3 * mNumBases, 0.0 )
                , mC( aNumRows, aNumRows, 0.0 )
        {
        }

        // add the derivative along a of the displacement component along v
        void
        first( uint aRow, const real* a, const real* v )
        {
            for ( uint iBase = 0; iBase < mNumBases; iBase++ )
            {
                real tDer = a[ 0 ] * mG( 0, iBase ) + a[ 1 ] * mG( 1, iBase ) + a[ 2 ] * mG( 2, iBase );
                for ( uint iDim = 0; iDim < 3; iDim++ ) mB( aRow, iDim * mNumBases + iBase ) += v[ iDim ] * tDer;
            }
        }

        // add the second derivative along a and b of the displacement component along v
        void
        second( uint aRow, const real* a, const real* b, const real* v )
        {
            for ( uint iBase = 0; iBase < mNumBases; iBase++ )
            {
                real tDer = a[ 0 ] * b[ 0 ] * mH( 0, iBase ) + a[ 1 ] * b[ 1 ] * mH( 1, iBase ) + a[ 2 ] * b[ 2 ] * mH( 2, iBase )
                          + ( a[ 1 ] * b[ 2 ] + a[ 2 ] * b[ 1 ] ) * mH( 3, iBase )
                          + ( a[ 0 ] * b[ 2 ] + a[ 2 ] * b[ 0 ] ) * mH( 4, iBase )
                          + ( a[ 0 ] * b[ 1 ] + a[ 1 ] * b[ 0 ] ) * mH( 5, iBase );
                for ( uint iDim = 0; iDim < 3; iDim++ ) mB( aRow, iDim * mNumBases + iBase ) += v[ iDim ] * tDer;
            }
        }
    };

    static fem::Field_Interpolator*
    get_displacement( fem::Field_Interpolator_Manager* aFIManager )
    {
        return aFIManager->get_field_interpolators_for_type( MSI::Dof_Type::UX );
    }

    // Reissner-Mindlin plate. The rotation is the normal derivative of the displacement, so there are no rotation unknowns.
    static Weak_Form
    get_plate_form( fem::Field_Interpolator_Manager* aFIManager )
    {
        Weak_Form tForm( get_displacement( aFIManager ), 8 );
        if ( !is_plate_surface( aFIManager ) ) return tForm;

        // stretch: 11, 22, 12
        tForm.first( 0, e1, e1 );
        tForm.first( 1, e2, e2 );
        tForm.first( 2, e1, e2 );
        tForm.first( 2, e2, e1 );

        // bending: change of the in-plane strains through the thickness
        tForm.second( 3, e1, n, e1 );
        tForm.second( 4, e2, n, e2 );
        tForm.second( 5, e1, n, e2 );
        tForm.second( 5, e2, n, e1 );

        // transverse shear
        tForm.first( 6, n, e1 );
        tForm.first( 6, e1, n );
        tForm.first( 7, n, e2 );
        tForm.first( 7, e2, n );

        // plane stress in the plate
        const real tPlane = tEmod / ( 1.0 - tNu * tNu );
        for ( uint iPart = 0; iPart < 2; iPart++ )
        {
            const uint i       = 3 * iPart;
            const real tFactor = iPart == 0 ? tThickness : std::pow( tThickness, 3 ) / 12.0;

            tForm.mC( i, i )         = tFactor * tPlane;
            tForm.mC( i + 1, i + 1 ) = tFactor * tPlane;
            tForm.mC( i, i + 1 )     = tFactor * tPlane * tNu;
            tForm.mC( i + 1, i )     = tFactor * tPlane * tNu;
            tForm.mC( i + 2, i + 2 ) = tFactor * tShearMod;
        }
        tForm.mC( 6, 6 ) = 5.0 / 6.0 * tShearMod * tThickness * tThin;
        tForm.mC( 7, 7 ) = tForm.mC( 6, 6 );

        return tForm;
    }

    // Isotropic solid in the block. In the plate layer the same law, but a thousand times softer than the plate, plus a weak
    // term on the second normal derivative. Together they keep the field steady away from the surface.
    static Weak_Form
    get_bulk_form( fem::Field_Interpolator_Manager* aFIManager )
    {
        const bool tSolid          = tSolidPlate || is_block( aFIManager );
        const real tSoftness       = tSolid ? 1.0 : 1.0e-3 * tSoft / tEmod;
        const real tAxes[ 3 ][ 3 ] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
        const real tLambda         = tEmod * tNu / ( ( 1.0 + tNu ) * ( 1.0 - 2.0 * tNu ) );

        Weak_Form tForm( get_displacement( aFIManager ), tSolid ? 6 : 9 );
        for ( uint i = 0; i < 3; i++ )
        {
            // normal strains, then engineering shear strains
            tForm.first( i, tAxes[ i ], tAxes[ i ] );
            tForm.first( 3 + i, tAxes[ ( i + 1 ) % 3 ], tAxes[ ( i + 2 ) % 3 ] );
            tForm.first( 3 + i, tAxes[ ( i + 2 ) % 3 ], tAxes[ ( i + 1 ) % 3 ] );

            for ( uint j = 0; j < 3; j++ ) tForm.mC( i, j ) = tSoftness * tLambda;
            tForm.mC( i, i ) += 2.0 * tSoftness * tShearMod;
            tForm.mC( 3 + i, 3 + i ) = tSoftness * tShearMod;

            if ( !tSolid )
            {
                tForm.second( 6 + i, n, n, tAxes[ i ] );
                tForm.mC( 6 + i, 6 + i ) = 1.0e-3 * tSoft * tCell * tCell;
            }
        }

        return tForm;
    }

    // stiffness * displacement coefficients. The coefficients are ordered: all x, all y, all z.
    static Matrix< DDRMat >
    get_residual( const Weak_Form& aForm, fem::Field_Interpolator_Manager* aFIManager )
    {
        const Matrix< DDRMat >& tCoeff = get_displacement( aFIManager )->get_coeff();
        Matrix< DDRMat >        tU( tCoeff.numel(), 1 );
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            for ( uint iBase = 0; iBase < tCoeff.n_rows(); iBase++ ) tU( iDim * tCoeff.n_rows() + iBase ) = tCoeff( iBase, iDim );
        }

        Matrix< DDRMat > tStress = aForm.mC * ( aForm.mB * tU );
        return trans( aForm.mB ) * tStress;
    }

    // Moris asks for the residual and for its derivative with respect to the displacement coefficients.

    void
    Plate_Residual( Matrix< DDRMat >& aR, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        aR = get_residual( get_plate_form( aFIManager ), aFIManager );
    }

    void
    Plate_Stiffness( Matrix< DDRMat >& aK, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        Weak_Form tForm = get_plate_form( aFIManager );
        aK              = trans( tForm.mB ) * tForm.mC * tForm.mB;
    }

    void
    Bulk_Residual( Matrix< DDRMat >& aR, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        aR = get_residual( get_bulk_form( aFIManager ), aFIManager );

        // the solid plate carries the same total force as a body load
        if ( tSolidPlate && !is_block( aFIManager ) )
        {
            const Matrix< DDRMat >& tN = get_displacement( aFIManager )->N();
            for ( uint i = 0; i < aR.numel(); i++ ) aR( i ) += tPressure / tThickness * tN( 2, i );
        }
    }

    void
    Bulk_Stiffness( Matrix< DDRMat >& aK, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        Weak_Form tForm = get_bulk_form( aFIManager );
        aK              = trans( tForm.mB ) * tForm.mC * tForm.mB;
    }

    // The wall holds the block: penalty on the displacement
    static const real tWallPenalty = 1.0e4 * tEmod / tCell;

    void
    Wall_Residual( Matrix< DDRMat >& aR, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        fem::Field_Interpolator* tFI = get_displacement( aFIManager );
        aR                           = tWallPenalty * trans( tFI->N() ) * tFI->val();
    }

    void
    Wall_Stiffness( Matrix< DDRMat >& aK, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        fem::Field_Interpolator* tFI = get_displacement( aFIManager );
        aK                           = tWallPenalty * trans( tFI->N() ) * tFI->N();
    }

    void
    Plate_Load( Matrix< DDRMat >& aLoad, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        aLoad.set_size( 3, 1, 0.0 );
        if ( is_plate_surface( aFIManager ) ) aLoad( 2 ) = -tPressure;
    }

    // integrals over the plate: area, and downward displacement times area
    void
    Plate_Area( Matrix< DDRMat >& aValue, Vector< Matrix< DDRMat > >&, fem::Field_Interpolator_Manager* aFIManager )
    {
        bool tActive = tSolidPlate ? !is_block( aFIManager ) : is_plate_surface( aFIManager );
        aValue.set_size( 1, 1, tActive ? ( tSolidPlate ? 1.0 / tThickness : 1.0 ) : 0.0 );
    }

    void
    Plate_Sag( Matrix< DDRMat >& aValue, Vector< Matrix< DDRMat > >& aParameters, fem::Field_Interpolator_Manager* aFIManager )
    {
        Plate_Area( aValue, aParameters, aFIManager );
        aValue( 0 ) *= -get_displacement( aFIManager )->val()( 2 );
    }

    void
    Func_Const( Matrix< DDRMat >& aValue, Vector< Matrix< DDRMat > >& aParameters, fem::Field_Interpolator_Manager* )
    {
        aValue = aParameters( 0 );
    }

    bool
    Output_Criterion( tsa::Time_Solver* )
    {
        return true;
    }

    //------------------------------------------------------------------------------
    // Mesh sets

    const std::string tBulkSets  = "HMR_dummy_n_p1,HMR_dummy_c_p1";
    const std::string tPlateSet  = "iside_b0_1_b1_2";
    const std::string tWallSets  = "SideSet_4_n_p1,SideSet_4_c_p1";
    const std::string tGhostSet  = "ghost_p1";
    const std::string tDofs      = "UX,UY,UZ";

    //------------------------------------------------------------------------------
    // Parameter lists

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", false );
    }

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        const real     tSize[ 3 ] = { 220.0, 130.0, 170.0 };
        Vector< uint > tNumCells( 3 );
        Vector< real > tDims( 3 );
        for ( uint i = 0; i < 3; i++ )
        {
            tNumCells( i ) = (uint)std::ceil( tSize[ i ] / tCellSize[ i ] - 1.0e-9 );
            tDims( i )     = tNumCells( i ) * tCellSize[ i ];
        }

        aParameterLists.set( "number_of_elements_per_dimension", tNumCells );
        aParameterLists.set( "domain_dimensions", tDims );
        aParameterLists.set( "domain_offset", Vector< real >{ 0.0, 0.0, 0.0 } );
        aParameterLists.set( "lagrange_output_meshes", "0" );

        // bending needs second derivatives: quadratic B-splines
        aParameterLists.set( "lagrange_orders", "2" );
        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "bspline_orders", "2" );
        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "lagrange_to_bspline", "0" );

        aParameterLists.set( "refinement_function_names", "Refine_Joint" );
    }

    void
    XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "enrich_mesh_indices", "0" );
        aParameterLists.set( "ghost_stab", true );
    }

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "number_of_phases", 3 );
        aParameterLists.set( "phase_function_name", "Phase_Index" );

        for ( std::string tName : { "Plate_Top", "Plate_Bottom", "Plate_Tip", "Plate_Left", "Plate_Right",    //
                      "Block_Front", "Block_Y0", "Block_Y1", "Block_Z0", "Block_Z1" } )
        {
            aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
            aParameterLists.set( "field_function_name", tName );

            if ( tName == "Plate_Top" && tRefine > 0 )
            {
                aParameterLists.set( "number_of_refinements", tRefine );
                aParameterLists.set( "refinement_mesh_index", 0u );
                aParameterLists.set( "refinement_function_index", 0 );
            }
        }
    }

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        // stiffness terms
        for ( std::string tName : { "Plate", "Bulk", "Wall" } )
        {
            aParameterLists( FEM::PROPERTIES ).add_parameter_list();
            aParameterLists.set( "property_name", "Prop" + tName );
            aParameterLists.set( "function_parameters", "1.0" );
            aParameterLists.set( "value_function", tName + "_Residual" );
            aParameterLists.set( "dof_derivative_functions", tName + "_Stiffness" );
            aParameterLists.set( "dof_dependencies", tDofs );

            aParameterLists( FEM::IWG ).add_parameter_list();
            aParameterLists.set( "IWG_name", "IWG" + tName );
            aParameterLists.set( "IWG_type", fem::IWG_Type::USER_DEFINED );
            aParameterLists.set( "dof_residual", tDofs );
            aParameterLists.set( "leader_dof_dependencies", tDofs );
            aParameterLists.set( "leader_properties", "Prop" + tName + ",WeakForm" );
            aParameterLists.set( "mesh_set_names", tName == "Plate" ? tPlateSet : ( tName == "Bulk" ? tBulkSets : tWallSets ) );
        }

        // load on the plate
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropLoad" );
        aParameterLists.set( "function_parameters", "1.0" );
        aParameterLists.set( "value_function", "Plate_Load" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGLoad" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", tDofs );
        aParameterLists.set( "leader_dof_dependencies", tDofs );
        aParameterLists.set( "leader_properties", "PropLoad,Traction" );
        aParameterLists.set( "mesh_set_names", tPlateSet );

        // ghost stabilization
        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropGhost" );
        aParameterLists.set( "function_parameters", std::to_string( tSolidPlate ? tEmod : tSoft ) );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "SPGhost" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
        aParameterLists.set( "function_parameters", "0.001" );
        aParameterLists.set( "leader_properties", "PropGhost,Material" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGGhost" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
        aParameterLists.set( "dof_residual", tDofs );
        aParameterLists.set( "leader_dof_dependencies", tDofs );
        aParameterLists.set( "follower_dof_dependencies", tDofs );
        aParameterLists.set( "stabilization_parameters", "SPGhost,GhostSP" );
        aParameterLists.set( "mesh_set_names", tGhostSet );

        // displacements for output
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", std::string( "IQIU" ) + "XYZ"[ iDim ] );
            aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
            aParameterLists.set( "dof_quantity", tDofs );
            aParameterLists.set( "leader_dof_dependencies", tDofs );
            aParameterLists.set( "vectorial_field_index", (sint)iDim );
            aParameterLists.set( "mesh_set_names", tBulkSets );
        }

        // plate area, and its integral of the downward displacement
        for ( std::string tName : { "Plate_Area", "Plate_Sag" } )
        {
            aParameterLists( FEM::PROPERTIES ).add_parameter_list();
            aParameterLists.set( "property_name", "Prop" + tName );
            aParameterLists.set( "function_parameters", "1.0" );
            aParameterLists.set( "value_function", tName );

            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", "IQI" + tName );
            aParameterLists.set( "IQI_type", fem::IQI_Type::PROPERTY );
            aParameterLists.set( "leader_dof_dependencies", tDofs );
            aParameterLists.set( "leader_properties", "Prop" + tName + ",Property" );
            aParameterLists.set( "mesh_set_names", tSolidPlate ? tBulkSets : tPlateSet );
        }

        aParameterLists( FEM::COMPUTATION );
    }

    void
    SOLParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );
        aParameterLists.set( "Solver_Type", "Amesos_Klu" );

        // coarse and fine B-splines are redundant in the thin layer below the plate, which makes the matrix singular
        if ( tRefine > 0 ) aParameterLists.set( "AddToDiag", 1.0e-6 );

        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", true );
        aParameterLists.set( "NLA_rel_res_norm_drop", 1.0e-6 );
        aParameterLists.set( "NLA_max_iter", 2 );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", tDofs );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", tDofs );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "Output_Criterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    void
    MSIParameterList( Module_Parameter_Lists& )
    {
    }

    void
    VISParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "Embedded_Plate_Bracket.exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", tBulkSets + "," + tPlateSet );
        aParameterLists.set( "Field_Names", "UX,UY,UZ,PLATE_AREA,PLATE_SAG" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,NODAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "IQIUX,IQIUY,IQIUZ,IQIPlate_Area,IQIPlate_Sag" );
        aParameterLists.set( "Save_Frequency", 1 );
    }

    void
    MORISGENERALParameterList( Module_Parameter_Lists& )
    {
    }
}    // namespace moris

#ifdef __cplusplus
}
#endif
