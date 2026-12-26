// Bolted lug bracket, written by make_joint.py. 1 length unit = 100 mm, forces in N, half model (symmetry plane z = 0.5).

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <fstream>
#include <vector>

#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_FEM_Field_Interpolator_Manager.hpp"
#include "cl_TSA_Time_Solver.hpp"
#include "parameters.hpp"


extern "C" {

namespace moris
{

    // Moris cannot place an interface exactly on a node, so a field value is never zero.
    real
    Nonzero( real aValue )
    {
        return std::abs( aValue ) < 1.0e-8 ? 1.0e-8 : aValue;
    }

    void
    Func_Const(
            Matrix< DDRMat >&                  aPropMatrix,
            Vector< Matrix< DDRMat > >&        aParameters,
            fem::Field_Interpolator_Manager*   aFIManager )
    {
        aPropMatrix = aParameters( 0 );
    }

    // wall side of a bolt pad: this is where the bolts clamp the part to the wall
    void
    Func_Select_Pads(
            Matrix< DDRMat >&                  aPropMatrix,
            Vector< Matrix< DDRMat > >&        aParameters,
            fem::Field_Interpolator_Manager*   aFIManager )
    {
        const Matrix< DDRMat > x = aFIManager->get_IG_geometry_interpolator()->valx();
        const real tLow  = std::hypot( x( 1 ) - 0.2, x( 2 ) - 0.2 );
        const real tHigh = std::hypot( x( 1 ) - 1.1333333333333333, x( 2 ) - 0.2 );
        const real tOn   = std::min( tLow, tHigh ) < 0.14 ? 1.0 : 0.0;
        aPropMatrix.set_size( 3, 3, 0.0 );
        for ( uint i = 0; i < 3; ++i ) aPropMatrix( i, i ) = tOn;
    }

    // web: distance to a staggered pattern of voids, or the design of a coarser run (nodal values on a regular grid)
    const std::string tSeedFile = "";

    real
    Field_Material(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< real >&   aGeometryParameters )
    {
        const real x = aCoordinates( 0 ), y = aCoordinates( 1 ), z = aCoordinates( 2 );
        const real tBound = 1.5 * 0.08333333333333333;
        real tValue;
        if ( tSeedFile.empty() )
        {
            // rows of ball shaped holes, two layers per half. The outer skin starts empty: material there could only be thin slivers beside the tool space
            const real tPx = 2.75 / 7, tPy = 1.3333333333333333 / 3, tR = 0.15;
            const int  tRow   = std::min( std::max( (int)std::floor( y / tPy ), 0 ), 2 );
            tValue = z - 0.07;
            for ( int tLayer = 0; tLayer < 2; tLayer++ )
            {
                const real tShift = ( 0 && ( tRow + tLayer ) % 2 ) ? 0.5 * tPx : 0.0;
                const real tGapX  = x - tShift - tPx * ( std::floor( ( x - tShift ) / tPx ) + 0.5 );
                const real tGapY  = y - tPy * ( tRow + 0.5 );
                const real tGapZ  = z - ( tLayer == 0 ? 0.05 : 0.42 );
                tValue = std::min( tValue, std::sqrt( tGapX * tGapX + tGapY * tGapY + tGapZ * tGapZ ) - tR );
            }
        }
        else
        {
            static int tN[ 3 ] = { 0, 0, 0 };
            static real tH = 0.0;
            static std::vector< real > tSeed;
            if ( tSeed.empty() )
            {
                std::ifstream tFile( tSeedFile );
                tFile >> tN[ 0 ] >> tN[ 1 ] >> tN[ 2 ] >> tH;
                real tNext;
                while ( tFile >> tNext ) tSeed.push_back( tNext );
                MORIS_ERROR( (int)tSeed.size() == tN[ 0 ] * tN[ 1 ] * tN[ 2 ], "seed file has the wrong size" );
            }
            real tX[ 3 ] = { x / tH, y / tH, z / tH };
            int  tI[ 3 ];
            for ( int d = 0; d < 3; d++ )
            {
                tX[ d ] = std::min( std::max( tX[ d ], 0.0 ), tN[ d ] - 1.0 );
                tI[ d ] = std::min( (int)tX[ d ], tN[ d ] - 2 );
                tX[ d ] -= tI[ d ];
            }
            tValue = 0.0;
            for ( int c = 0; c < 8; c++ )
            {
                int a = c & 1, b = ( c >> 1 ) & 1, e = c >> 2;
                tValue += ( a ? tX[ 0 ] : 1 - tX[ 0 ] ) * ( b ? tX[ 1 ] : 1 - tX[ 1 ] ) * ( e ? tX[ 2 ] : 1 - tX[ 2 ] )
                        * tSeed[ tI[ 0 ] + a + tN[ 0 ] * ( tI[ 1 ] + b + tN[ 1 ] * ( tI[ 2 ] + e ) ) ];
            }
        }
        return Nonzero( std::min( std::max( tValue, -tBound ), tBound ) );
    }

    // symmetry plane z = 0.5: only UZ is fixed
    void
    Func_Select_UZ(
            Matrix< DDRMat >&                  aPropMatrix,
            Vector< Matrix< DDRMat > >&        aParameters,
            fem::Field_Interpolator_Manager*   aFIManager )
    {
        aPropMatrix.set_size( 3, 3, 0.0 );
        aPropMatrix( 2, 2 ) = 1.0;
    }

    // bearing pressure of the pin on the lower half of its hole, cosine shaped
    void
    Func_Traction_load(
            Matrix< DDRMat >&                  aPropMatrix,
            Vector< Matrix< DDRMat > >&        aParameters,
            fem::Field_Interpolator_Manager*   aFIManager )
    {
        const Matrix< DDRMat > x = aFIManager->get_IG_geometry_interpolator()->valx();
        const real tX = x( 0 ) - 2.4, tY = x( 1 ) - 0.6666666666666666, tR = std::hypot( tX, tY );
        const real tPressure = aParameters( 0 )( 0 ) * std::max( -tY / tR, 0.0 );
        aPropMatrix = { { tPressure * tX / tR }, { tPressure * tY / tR }, { 0.0 } };
    }

    bool
    Output_Criterion( tsa::Time_Solver* aTimeSolver )
    {
        return true;
    }

    // Criteria: strain energy, material volume, removed volume, length or area of the free interface.
    // Both parts of the objective are scaled by their value in the first design.
    real tEnergyScale    = 0.0;
    real tPerimeterScale = 0.0;

    const real tPerimeterPenalty = 0.05;
    const real tVolumeFraction   = 0.18655;

    void
    Set_Scales( const Vector< real >& aCriteria )
    {
        if ( tEnergyScale == 0.0 )
        {
            tEnergyScale    = 1.0 / 1.6456;
            tPerimeterScale = aCriteria( 3 ) > 0.0 ? tPerimeterPenalty / 5.13 : 0.0;
        }
    }

    // Limit that applies now, as a fraction of the space. Without it the first steps remove material so fast that the pin is cut off.
    real
    Volume_Limit( const Vector< real >& aCriteria )
    {
        return std::max( tVolumeFraction, 0.92 * aCriteria( 1 ) / ( aCriteria( 1 ) + aCriteria( 2 ) ) );
    }

    Matrix< DDSMat >
    get_constraint_types()
    {
        return Matrix< DDSMat >( 1, 1, 1 );
    }

    Matrix< DDRMat >
    compute_objectives( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        Set_Scales( aCriteria );

        return { { tEnergyScale * aCriteria( 0 ) + tPerimeterScale * aCriteria( 3 ) } };
    }

    Matrix< DDRMat >
    compute_constraints( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return { { aCriteria( 1 ) / ( Volume_Limit( aCriteria ) * ( aCriteria( 1 ) + aCriteria( 2 ) ) ) - 1.0 } };
    }

    Matrix< DDRMat >
    compute_dobjective_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    Matrix< DDRMat >
    compute_dobjective_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        Set_Scales( aCriteria );

        return { { tEnergyScale, 0.0, 0.0, tPerimeterScale } };
    }

    Matrix< DDRMat >
    compute_dconstraint_dadv( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        return Matrix< DDRMat >( 1, aADVs.size(), 0.0 );
    }

    Matrix< DDRMat >
    compute_dconstraint_dcriteria( const Vector< real >& aADVs, const Vector< real >& aCriteria )
    {
        const real tTotal = aCriteria( 1 ) + aCriteria( 2 );
        const real tScale = 1.0 / ( Volume_Limit( aCriteria ) * tTotal * tTotal );

        return { { 0.0, tScale * aCriteria( 2 ), -tScale * aCriteria( 1 ), 0.0 } };
    }

    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", true );
        aParameterLists.set( "problem", "user_defined" );
        aParameterLists.set( "library", "./NC.so" );

        aParameterLists( OPT::ALGORITHMS ).add_parameter_list( opt::Optimization_Algorithm_Type::MMA );
        aParameterLists.set( "max_its", 60 );
        aParameterLists.set( "step_size", 0.03 );
        aParameterLists.set( "restart_keep_state", true );
        aParameterLists.set( "penalty", 100.0 );
    }

    void
    HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "number_of_elements_per_dimension", Vector< uint >{ 33, 16, 6 } );
        aParameterLists.set( "domain_dimensions", Vector< real >{ 2.75, 1.3333333333333333, 0.5 } );
        aParameterLists.set( "domain_offset", Vector< real >{ 0.0, 0.0, 0.0 } );
        aParameterLists.set( "refinement_buffer", 1 );
        aParameterLists.set( "staircase_buffer", 1 );
        aParameterLists.set( "pattern_initial_refinement", Vector< uint >{ 0 } );

        aParameterLists( HMR::LAGRANGE_MESHES ).add_parameter_list();
        aParameterLists.set( "order", 1 );

        aParameterLists( HMR::BSPLINE_MESHES ).add_parameter_list();
        aParameterLists.set( "orders", Vector< uint >{ 1 } );

        aParameterLists( HMR::BSPLINE_MESHES ).add_parameter_list();
        aParameterLists.set( "orders", Vector< uint >{ 1 } );
    }

    void
    XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "ghost_stab", true );
        aParameterLists.set( "enrich_mesh_indices", "0,1" );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
    }

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "phase_table", "0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;0;3;3;3;3;1;1;1;1;0;0;0;0;0;0;0;0;0;0;0;0;2;1;2;1;0;0;0;0;0;0;2;1" );
        aParameterLists.set( "output_mesh_file", "gen.exo" );
        aParameterLists.set( "time_offset", 1.0 );
        aParameterLists.set( "IQI_types", Vector< std::string >{ "IQIStrainEnergy", "IQIVolume", "IQIVolumeRemoved", "IQIPerimeter" } );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "zone_low" );
        aParameterLists.set( "center_x", 1.5 );
        aParameterLists.set( "center_y", 0.2 );
        aParameterLists.set( "center_z", 0.2 );
        aParameterLists.set( "axis_x", 1.0 );
        aParameterLists.set( "axis_y", 0.0 );
        aParameterLists.set( "axis_z", 0.0 );
        aParameterLists.set( "radius", 0.14 );
        aParameterLists.set( "height", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "zone_high" );
        aParameterLists.set( "center_x", 1.5 );
        aParameterLists.set( "center_y", 1.1333333333333333 );
        aParameterLists.set( "center_z", 0.2 );
        aParameterLists.set( "axis_x", 1.0 );
        aParameterLists.set( "axis_y", 0.0 );
        aParameterLists.set( "axis_z", 0.0 );
        aParameterLists.set( "radius", 0.14 );
        aParameterLists.set( "height", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::PLANE ) );
        aParameterLists.set( "name", "pad_face" );
        aParameterLists.set( "center_x", 0.15 );
        aParameterLists.set( "center_y", 0.0 );
        aParameterLists.set( "center_z", 0.0 );
        aParameterLists.set( "normal_x", 1.0 );
        aParameterLists.set( "normal_y", 0.0 );
        aParameterLists.set( "normal_z", 0.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::PLANE ) );
        aParameterLists.set( "name", "tool_end" );
        aParameterLists.set( "center_x", 0.8 );
        aParameterLists.set( "center_y", 0.0 );
        aParameterLists.set( "center_z", 0.0 );
        aParameterLists.set( "normal_x", 1.0 );
        aParameterLists.set( "normal_y", 0.0 );
        aParameterLists.set( "normal_z", 0.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::BOX ) );
        aParameterLists.set( "name", "side" );
        aParameterLists.set( "center_x", 1.0 );
        aParameterLists.set( "size_x", 8.0 );
        aParameterLists.set( "center_y", 0.6666666666666666 );
        aParameterLists.set( "size_y", 1.1933333333333334 );
        aParameterLists.set( "center_z", -1.8 );
        aParameterLists.set( "size_z", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "bolt_low" );
        aParameterLists.set( "center_x", -1.69 );
        aParameterLists.set( "center_y", 0.2 );
        aParameterLists.set( "center_z", 0.2 );
        aParameterLists.set( "axis_x", 1.0 );
        aParameterLists.set( "axis_y", 0.0 );
        aParameterLists.set( "axis_z", 0.0 );
        aParameterLists.set( "radius", 0.0675 );
        aParameterLists.set( "height", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "bolt_high" );
        aParameterLists.set( "center_x", -1.69 );
        aParameterLists.set( "center_y", 1.1333333333333333 );
        aParameterLists.set( "center_z", 0.2 );
        aParameterLists.set( "axis_x", 1.0 );
        aParameterLists.set( "axis_y", 0.0 );
        aParameterLists.set( "axis_z", 0.0 );
        aParameterLists.set( "radius", 0.0675 );
        aParameterLists.set( "height", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "pin_zone" );
        aParameterLists.set( "center_x", 2.4 );
        aParameterLists.set( "center_y", 0.6666666666666666 );
        aParameterLists.set( "center_z", 0.5 );
        aParameterLists.set( "axis_z", 1.0 );
        aParameterLists.set( "radius", 0.25 );
        aParameterLists.set( "height", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::PLANE ) );
        aParameterLists.set( "name", "lug_side" );
        aParameterLists.set( "center_x", 0.0 );
        aParameterLists.set( "center_y", 0.0 );
        aParameterLists.set( "center_z", 0.3 );
        aParameterLists.set( "normal_x", 0.0 );
        aParameterLists.set( "normal_y", 0.0 );
        aParameterLists.set( "normal_z", -1.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::CYLINDER ) );
        aParameterLists.set( "name", "pin_hole" );
        aParameterLists.set( "center_x", 2.4 );
        aParameterLists.set( "center_y", 0.6666666666666666 );
        aParameterLists.set( "center_z", 0.5 );
        aParameterLists.set( "axis_z", 1.0 );
        aParameterLists.set( "radius", 0.1251 );
        aParameterLists.set( "height", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::BOX ) );
        aParameterLists.set( "name", "fork" );
        aParameterLists.set( "center_x", 2.4 );
        aParameterLists.set( "size_x", 0.336 );
        aParameterLists.set( "center_y", -0.33333333333333337 );
        aParameterLists.set( "size_y", 2.0 );
        aParameterLists.set( "center_z", 0.5 );
        aParameterLists.set( "size_z", 4.0 );
        aParameterLists.set( "use_analytic_intersection", true );

        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::USER_DEFINED ) );
        aParameterLists.set( "name", "web" );
        aParameterLists.set( "field_function_name", "Field_Material" );
        aParameterLists.set( "discretization_mesh_index", 0 );
        aParameterLists.set( "adv_filter_radius", 0.16666666666666666 );
        aParameterLists.set( "discretization_lower_bound", -0.125 );
        aParameterLists.set( "discretization_upper_bound", 0.125 );
    }

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        // Boundary conditions name mesh sets directly instead of phases.
        aParameterLists.hack_for_legacy_fem();

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropYoungs" );
        aParameterLists.set( "function_parameters", "690000000.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropPoisson" );
        aParameterLists.set( "function_parameters", "0.33" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::CONSTITUTIVE_MODELS ).add_parameter_list();
        aParameterLists.set( "constitutive_name", "CMElastic" );
        aParameterLists.set( "dof_dependencies", std::pair< std::string, std::string >( "UX,UY,UZ", "Displacement" ) );
        aParameterLists.set( "constitutive_type", fem::Constitutive_Type::STRUC_LIN_ISO );
        aParameterLists.set( "properties", "PropYoungs,YoungsModulus;PropPoisson,PoissonRatio" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropBedding" );
        aParameterLists.set( "function_parameters", "1.725" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGBulk" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_BULK );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,ElastLinIso" );
        aParameterLists.set( "leader_properties", "PropBedding,Bedding" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "SPNitsche" );
        aParameterLists.set( "function_parameters", "100.0" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::DIRICHLET_NITSCHE );
        aParameterLists.set( "leader_properties", "PropYoungs,Material" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropFixed_wall" );
        aParameterLists.set( "function_parameters", "0.0;0.0;0.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropSelectPads" );
        aParameterLists.set( "value_function", "Func_Select_Pads" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGFixed_wall" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_DIRICHLET_UNSYMMETRIC_NITSCHE );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropFixed_wall,Dirichlet;PropSelectPads,Select" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,ElastLinIso" );
        aParameterLists.set( "stabilization_parameters", "SPNitsche,DirichletNitsche" );
        aParameterLists.set( "mesh_set_names", "SideSet_4_n_p1,SideSet_4_c_p1" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropSelectUZ" );
        aParameterLists.set( "value_function", "Func_Select_UZ" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGSymmetry" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_DIRICHLET_UNSYMMETRIC_NITSCHE );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropFixed_wall,Dirichlet;PropSelectUZ,Select" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,ElastLinIso" );
        aParameterLists.set( "stabilization_parameters", "SPNitsche,DirichletNitsche" );
        aParameterLists.set( "mesh_set_names", "SideSet_6_n_p1,SideSet_6_c_p1" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropTraction_load" );
        aParameterLists.set( "value_function", "Func_Traction_load" );
        aParameterLists.set( "function_parameters", "127222.17673213057" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGLoad_load" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::STRUC_LINEAR_NEUMANN );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropTraction_load,Traction" );
        aParameterLists.set( "mesh_set_names", "iside_b0_1_b1_3" );

        aParameterLists( FEM::STABILIZATION ).add_parameter_list();
        aParameterLists.set( "stabilization_name", "SPGhost" );
        aParameterLists.set( "function_parameters", "0.01" );
        aParameterLists.set( "stabilization_type", fem::Stabilization_Type::GHOST_DISPL );
        aParameterLists.set( "leader_properties", "PropYoungs,Material" );

        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "IWG_name", "IWGGhost" );
        aParameterLists.set( "IWG_type", fem::IWG_Type::GHOST_NORMAL_FIELD );
        aParameterLists.set( "dof_residual", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "follower_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "stabilization_parameters", "SPGhost,GhostSP" );
        aParameterLists.set( "mesh_set_names", "ghost_p1" );

        aParameterLists( FEM::PROPERTIES ).add_parameter_list();
        aParameterLists.set( "property_name", "PropUnit" );
        aParameterLists.set( "function_parameters", "1.0" );
        aParameterLists.set( "value_function", "Func_Const" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUX" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 0 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUY" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 1 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIUZ" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::DOF );
        aParameterLists.set( "dof_quantity", "UX,UY,UZ" );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "vectorial_field_index", 2 );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIStrainEnergy" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::STRAIN_ENERGY );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_constitutive_models", "CMElastic,Elast" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIVolume" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIVolumeRemoved" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "HMR_dummy_n_p2,HMR_dummy_c_p2" );

        aParameterLists( FEM::IQI ).add_parameter_list();
        aParameterLists.set( "IQI_name", "IQIPerimeter" );
        aParameterLists.set( "IQI_type", fem::IQI_Type::VOLUME );
        aParameterLists.set( "leader_dof_dependencies", "UX,UY,UZ" );
        aParameterLists.set( "leader_properties", "PropUnit,Density" );
        aParameterLists.set( "mesh_set_names", "iside_b0_1_b1_2" );

        aParameterLists( FEM::COMPUTATION );
    }

    void
    SOLParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists( SOL::LINEAR_ALGORITHMS ).add_parameter_list( sol::SolverType::AMESOS_IMPL );
        aParameterLists.set( "Solver_Type", "Amesos_Mumps" );

        aParameterLists( SOL::LINEAR_SOLVERS ).add_parameter_list();

        aParameterLists( SOL::NONLINEAR_ALGORITHMS ).add_parameter_list();
        aParameterLists.set( "NLA_combined_res_jac_assembly", true );
        aParameterLists.set( "NLA_rel_res_norm_drop", 1.0 );
        aParameterLists.set( "NLA_max_iter", 1 );

        aParameterLists( SOL::NONLINEAR_SOLVERS ).add_parameter_list();
        aParameterLists.set( "NLA_DofTypes", "UX,UY,UZ" );

        aParameterLists( SOL::TIME_SOLVER_ALGORITHMS ).add_parameter_list();

        aParameterLists( SOL::TIME_SOLVERS ).add_parameter_list();
        aParameterLists.set( "TSA_DofTypes", "UX,UY,UZ" );
        aParameterLists.set( "TSA_Output_Indices", "0" );
        aParameterLists.set( "TSA_Output_Criteria", "Output_Criterion" );

        aParameterLists( SOL::PRECONDITIONERS ).add_parameter_list( sol::PreconditionerType::NONE );
    }

    void
    MSIParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "UX", 1 );
        aParameterLists.set( "UY", 1 );
        aParameterLists.set( "UZ", 1 );
    }

    void
    VISParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "File_Name", std::pair< std::string, std::string >( "./", "NC.exo" ) );
        aParameterLists.set( "Mesh_Type", vis::VIS_Mesh_Type::STANDARD );
        aParameterLists.set( "Set_Names", "HMR_dummy_n_p1,HMR_dummy_c_p1" );
        aParameterLists.set( "Field_Names", "UX,UY,UZ,STRAIN_ENERGY,VOLUME" );
        aParameterLists.set( "Field_Type", "NODAL,NODAL,NODAL,GLOBAL,GLOBAL" );
        aParameterLists.set( "IQI_Names", "IQIUX,IQIUY,IQIUZ,IQIStrainEnergy,IQIVolume" );
        aParameterLists.set( "Save_Frequency", 1 );
        aParameterLists.set( "Time_Offset", 10.0 );
    }

    void
    MORISGENERALParameterList( Module_Parameter_Lists& aParameterLists )
    {
    }

}    // namespace moris
}
