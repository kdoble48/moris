/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_SDF_BVH.cpp
 *
 */

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include <catch.hpp>

// core
#include "moris_typedefs.hpp"
#include "paths.hpp"

// comm
#include "cl_Communication_Manager.hpp"    // COM/src
#include "cl_Communication_Tools.hpp"      // COM/src

// linalg
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "fn_cross.hpp"
#include "fn_norm.hpp"
#include "fn_trans.hpp"

// SDF
#include "cl_SDF_BVH.hpp"
#include "cl_SDF_Object.hpp"
#include "fn_SDF_Raycast.hpp"
#include "SDF_Tools.hpp"

namespace moris::sdf
{
    //-------------------------------------------------------------------------------
    // Test meshes. They are written as .obj files because that is how an Object is created.
    //-------------------------------------------------------------------------------

    namespace
    {
        const real gPi = 3.14159265358979323846;

        struct Test_Mesh
        {
            uint                               mDimension = 3;
            std::vector< std::vector< real > > mVertices;
            std::vector< std::vector< uint > > mFacets;    // zero based

            std::string
            write( const std::string& aName ) const
            {
                std::string   tPath = ( std::filesystem::temp_directory_path() / ( "moris_ut_SDF_BVH_" + aName + ".obj" ) ).string();
                std::ofstream tFile( tPath );
                tFile << std::setprecision( 9 );
                for ( const auto& tVertex : mVertices )
                {
                    tFile << "v";
                    for ( real tCoordinate : tVertex ) tFile << " " << tCoordinate;
                    tFile << "\n";
                }
                for ( const auto& tFacet : mFacets )
                {
                    tFile << "f";
                    for ( uint tVertex : tFacet ) tFile << " " << tVertex + 1;
                    tFile << "\n";
                }
                return tPath;
            }
        };

        //-------------------------------------------------------------------------------

        /**
         * Closed surface x( u, v ) that is periodic in u and v, e.g. a torus. 2 * aNumU * aNumV triangles
         */
        template< typename Surface >
        Test_Mesh
        create_periodic_surface( uint aNumU, uint aNumV, Surface aSurface )
        {
            Test_Mesh tMesh;
            for ( uint iU = 0; iU < aNumU; ++iU )
            {
                for ( uint iV = 0; iV < aNumV; ++iV )
                {
                    tMesh.mVertices.push_back( aSurface( 2.0 * gPi * iU / aNumU, 2.0 * gPi * iV / aNumV ) );
                }
            }
            for ( uint iU = 0; iU < aNumU; ++iU )
            {
                for ( uint iV = 0; iV < aNumV; ++iV )
                {
                    uint t00 = iU * aNumV + iV;
                    uint t10 = ( ( iU + 1 ) % aNumU ) * aNumV + iV;
                    uint t01 = iU * aNumV + ( iV + 1 ) % aNumV;
                    uint t11 = ( ( iU + 1 ) % aNumU ) * aNumV + ( iV + 1 ) % aNumV;
                    tMesh.mFacets.push_back( { t00, t10, t11 } );
                    tMesh.mFacets.push_back( { t00, t11, t01 } );
                }
            }
            return tMesh;
        }

        //-------------------------------------------------------------------------------

        Test_Mesh
        create_torus( uint aNumU, uint aNumV, real aMajorRadius = 1.0, real aMinorRadius = 0.4 )
        {
            // center is off the origin and not a round number, so that grid points do not line up with vertices
            return create_periodic_surface( aNumU, aNumV, [ = ]( real aU, real aV ) {
                real tRadius = aMajorRadius + aMinorRadius * std::cos( aV );
                return std::vector< real >{ 0.11 + tRadius * std::cos( aU ), -0.07 + tRadius * std::sin( aU ), 0.03 + aMinorRadius * std::sin( aV ) };
            } );
        }

        //-------------------------------------------------------------------------------

        /**
         * Sphere from a latitude-longitude grid with two pole vertices. 2 * aNumLongitude * ( aNumLatitude - 1 ) triangles
         */
        Test_Mesh
        create_sphere( uint aNumLongitude, uint aNumLatitude, real aRadius = 1.0 )
        {
            Test_Mesh tMesh;
            for ( uint iLatitude = 1; iLatitude < aNumLatitude; ++iLatitude )
            {
                real tTheta = gPi * iLatitude / aNumLatitude;
                for ( uint iLongitude = 0; iLongitude < aNumLongitude; ++iLongitude )
                {
                    real tPhi = 2.0 * gPi * iLongitude / aNumLongitude;
                    tMesh.mVertices.push_back( { 0.013 + aRadius * std::sin( tTheta ) * std::cos( tPhi ), 0.021 + aRadius * std::sin( tTheta ) * std::sin( tPhi ), -0.017 + aRadius * std::cos( tTheta ) } );
                }
            }
            uint tNorth = tMesh.mVertices.size();
            tMesh.mVertices.push_back( { 0.013, 0.021, -0.017 + aRadius } );
            uint tSouth = tMesh.mVertices.size();
            tMesh.mVertices.push_back( { 0.013, 0.021, -0.017 - aRadius } );

            for ( uint iLongitude = 0; iLongitude < aNumLongitude; ++iLongitude )
            {
                uint tNext = ( iLongitude + 1 ) % aNumLongitude;
                tMesh.mFacets.push_back( { tNorth, iLongitude, tNext } );
                uint tLast = ( aNumLatitude - 2 ) * aNumLongitude;
                tMesh.mFacets.push_back( { tSouth, tLast + tNext, tLast + iLongitude } );
                for ( uint iLatitude = 0; iLatitude + 2 < aNumLatitude; ++iLatitude )
                {
                    uint t00 = iLatitude * aNumLongitude + iLongitude;
                    uint t01 = iLatitude * aNumLongitude + tNext;
                    uint t10 = t00 + aNumLongitude;
                    uint t11 = t01 + aNumLongitude;
                    tMesh.mFacets.push_back( { t00, t10, t11 } );
                    tMesh.mFacets.push_back( { t00, t11, t01 } );
                }
            }
            return tMesh;
        }

        //-------------------------------------------------------------------------------

        /**
         * Block [ 0, 2 ] x [ 0, 1 ] x [ 0, 0.5 ] with a square hole [ 0.8, 1.2 ] x [ 0.3, 0.7 ] through it in z
         */
        Test_Mesh
        create_drilled_block()
        {
            Test_Mesh tMesh;
            real      tOuter[ 4 ][ 2 ] = { { 0.0, 0.0 }, { 2.0, 0.0 }, { 2.0, 1.0 }, { 0.0, 1.0 } };
            real      tInner[ 4 ][ 2 ] = { { 0.8, 0.3 }, { 1.2, 0.3 }, { 1.2, 0.7 }, { 0.8, 0.7 } };

            // vertex index = 8 * level + 4 * ( 0: outer, 1: inner ) + corner
            for ( real tZ : { 0.0, 0.5 } )
            {
                for ( auto& tCorner : tOuter ) tMesh.mVertices.push_back( { tCorner[ 0 ], tCorner[ 1 ], tZ } );
                for ( auto& tCorner : tInner ) tMesh.mVertices.push_back( { tCorner[ 0 ], tCorner[ 1 ], tZ } );
            }

            auto tAddQuad = [ & ]( uint aA, uint aB, uint aC, uint aD ) {
                tMesh.mFacets.push_back( { aA, aB, aC } );
                tMesh.mFacets.push_back( { aA, aC, aD } );
            };

            for ( uint iCorner = 0; iCorner < 4; ++iCorner )
            {
                uint tNext = ( iCorner + 1 ) % 4;

                // bottom and top rings
                tAddQuad( iCorner, tNext, 4 + tNext, 4 + iCorner );
                tAddQuad( 8 + iCorner, 8 + 4 + iCorner, 8 + 4 + tNext, 8 + tNext );

                // outer and inner walls
                tAddQuad( iCorner, 8 + iCorner, 8 + tNext, tNext );
                tAddQuad( 4 + iCorner, 4 + tNext, 8 + 4 + tNext, 8 + 4 + iCorner );
            }
            return tMesh;
        }

        bool
        is_inside_drilled_block( const real* aPoint )
        {
            bool tInBlock = aPoint[ 0 ] > 0.0 and aPoint[ 0 ] < 2.0 and aPoint[ 1 ] > 0.0 and aPoint[ 1 ] < 1.0 and aPoint[ 2 ] > 0.0 and aPoint[ 2 ] < 0.5;
            bool tInHole  = aPoint[ 0 ] >= 0.8 and aPoint[ 0 ] <= 1.2 and aPoint[ 1 ] >= 0.3 and aPoint[ 1 ] <= 0.7;
            return tInBlock and not tInHole;
        }

        //-------------------------------------------------------------------------------

        /**
         * Closed polygon with aNumPoints tips, radius varies between aInnerRadius and 1. Not convex if aInnerRadius < 1.
         */
        Test_Mesh
        create_star( uint aNumVertices, uint aNumTips, real aInnerRadius )
        {
            Test_Mesh tMesh;
            tMesh.mDimension = 2;
            for ( uint iVertex = 0; iVertex < aNumVertices; ++iVertex )
            {
                real tAngle  = 2.0 * gPi * iVertex / aNumVertices;
                real tRadius = aInnerRadius + ( 1.0 - aInnerRadius ) * 0.5 * ( 1.0 + std::cos( aNumTips * tAngle ) );
                tMesh.mVertices.push_back( { 0.031 + tRadius * std::cos( tAngle ), -0.017 + tRadius * std::sin( tAngle ) } );
                tMesh.mFacets.push_back( { iVertex, ( iVertex + 1 ) % aNumVertices } );
            }
            return tMesh;
        }

        //-------------------------------------------------------------------------------

        /**
         * The way an edge was intersected with the surface mesh in gen::Surface_Mesh_Geometry before the search tree:
         * shift, rotate and scale the whole object so that the edge is the first coordinate axis from 0 to 2,
         * cast along that axis, and reset the object.
         *
         * @return local coordinate ( -1 at first point, 1 at second point ) of the first intersection, or MORIS_REAL_MAX
         */
        real
        intersect_edge_legacy(
                Object&                 aObject,
                const Matrix< DDRMat >& aFirstPoint,
                const Matrix< DDRMat >& aSecondPoint,
                bool                    aAsIntended = false )
        {
            uint tDimension = aObject.get_dimension();

            Vector< real > tShift( tDimension );
            for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
            {
                tShift( iAxis ) = -1.0 * aFirstPoint( iAxis );
            }
            aObject.shift( tShift );

            Matrix< DDRMat > tTransformationMatrix( 3, 3 );
            Matrix< DDRMat > tParentVector( 3, 1, 0.0 );
            for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
            {
                tParentVector( iAxis ) = aSecondPoint( iAxis ) - aFirstPoint( iAxis );
            }
            real tParentVectorNorm = norm( tParentVector );
            tParentVector          = tParentVector / tParentVectorNorm;

            tTransformationMatrix.set_column( 2, cross( tParentVector, { { 1.0, 0.0, 0.0 } } ) );
            uint tRotationAxis = 0;
            if ( norm( tTransformationMatrix.get_column( 2 ) ) < MORIS_REAL_EPS )
            {
                tTransformationMatrix.set_column( 2, cross( tParentVector, { { 0.0, 1.0, 0.0 } } ) );
                tRotationAxis = 1;
                if ( norm( tTransformationMatrix.get_column( 2 ) ) < MORIS_REAL_EPS && tDimension > 2 )
                {
                    tTransformationMatrix.set_column( 2, cross( tParentVector, { { 0.0, 0.0, 1.0 } } ) );
                    tRotationAxis = 2;
                }
            }
            tTransformationMatrix.set_column( 2, tTransformationMatrix.get_column( 2 ) / norm( tTransformationMatrix.get_column( 2 ) ) );
            tTransformationMatrix.set_column( 1, cross( tParentVector, tTransformationMatrix.get_column( 2 ) ) );
            tTransformationMatrix.set_column( 0, tParentVector );
            if ( tDimension == 2 )
            {
                tTransformationMatrix.resize( 2, 2 );
            }

            // The columns of the matrix are the new basis vectors, so coordinates in the new basis are obtained with its
            // transpose, and the edge is then the first axis. The original code applied the matrix itself and cast along
            // tRotationAxis, which is only the same if the matrix is symmetric and tRotationAxis is 0.
            if ( aAsIntended )
            {
                tTransformationMatrix = trans( tTransformationMatrix );
                tRotationAxis         = 0;
            }
            aObject.rotate( tTransformationMatrix );

            Vector< real > tScaling( tDimension, 2.0 / tParentVectorNorm );
            aObject.scale( tScaling );

            Matrix< DDRMat > tCastPoint( tDimension, 1 );
            tCastPoint.fill( 0.0 );
            Vector< real > tLocalCoordinate;
            if ( aAsIntended and tDimension == 3 )
            {
                // The legacy 3D function removes entries from its lists while looping over them and compares against
                // the wrong facet, so it drops valid intersections and keeps some behind the point.
                // Use its building blocks and filter correctly.
                Vector< uint >   tCandidateFacets   = preselect_triangles( aObject, tCastPoint, tRotationAxis );
                Vector< Facet* > tIntersectedFacets = intersect_triangles( tCandidateFacets, aObject, tCastPoint, tRotationAxis );
                for ( real tCoordinate : intersect_ray_with_facets( tIntersectedFacets, tCastPoint, tRotationAxis ) )
                {
                    if ( tCoordinate >= 0.0 )
                    {
                        tLocalCoordinate.push_back( tCoordinate );
                    }
                }
            }
            else
            {
                tLocalCoordinate = compute_distance_to_facets_legacy( aObject, tCastPoint, tRotationAxis );
            }

            aObject.reset_coordinates();

            return tLocalCoordinate.size() == 0 ? MORIS_REAL_MAX : tLocalCoordinate( 0 ) - 1.0;
        }

        //-------------------------------------------------------------------------------

        Matrix< DDRMat >
        to_matrix( const real* aPoint, uint aDimension )
        {
            Matrix< DDRMat > tPoint( aDimension, 1 );
            for ( uint iAxis = 0; iAxis < aDimension; ++iAxis )
            {
                tPoint( iAxis ) = aPoint[ iAxis ];
            }
            return tPoint;
        }

        //-------------------------------------------------------------------------------

        struct Comparison
        {
            uint mNumPoints         = 0;
            uint mNumInside         = 0;
            uint mLegacyMismatches  = 0;    // search tree vs. legacy raycast
            uint mWindingMismatches = 0;    // search tree vs. winding number
            uint mNotAxisCast       = 0;    // queries that were not decided by a single axis cast
        };

        /**
         * Classifies random points in the bounding box of the object, enlarged by 10%, with the search tree,
         * the legacy raycast, and the winding number
         */
        Comparison
        compare_on_random_points( Object& aObject, uint aNumPoints, uint aSeed, bool aCompareToLegacy = true )
        {
            uint       tDimension = aObject.get_dimension();
            const BVH& tBVH       = get_bvh( aObject );

            real tMin[ 3 ] = { MORIS_REAL_MAX, MORIS_REAL_MAX, MORIS_REAL_MAX };
            real tMax[ 3 ] = { -MORIS_REAL_MAX, -MORIS_REAL_MAX, -MORIS_REAL_MAX };
            for ( uint iFacet = 0; iFacet < aObject.get_num_facets(); ++iFacet )
            {
                for ( uint iAxis = 0; iAxis < tDimension; ++iAxis )
                {
                    tMin[ iAxis ] = std::min( tMin[ iAxis ], aObject.get_facet_min_coord( iFacet, iAxis ) );
                    tMax[ iAxis ] = std::max( tMax[ iAxis ], aObject.get_facet_max_coord( iFacet, iAxis ) );
                }
            }

            std::mt19937                           tGenerator( aSeed );
            std::uniform_real_distribution< real > tUniform( -0.05, 1.05 );

            Comparison tComparison;
            tComparison.mNumPoints = aNumPoints;

            for ( uint iPoint = 0; iPoint < aNumPoints; ++iPoint )
            {
                real tPoint[ 3 ] = { 0.0, 0.0, 0.0 };
                for ( uint iAxis = 0; iAxis < tDimension; ++iAxis )
                {
                    tPoint[ iAxis ] = tMin[ iAxis ] + tUniform( tGenerator ) * ( tMax[ iAxis ] - tMin[ iAxis ] );
                }

                BVH_Resolution tResolution;
                BVH_Region     tRegion = tBVH.get_region( tPoint, &tResolution );
                bool           tInside = tRegion == BVH_Region::INSIDE;

                tComparison.mNumInside += tInside;
                tComparison.mNotAxisCast += tResolution != BVH_Resolution::AXIS_CAST;
                tComparison.mWindingMismatches += tInside != ( std::abs( tBVH.compute_winding_number( tPoint ) ) > 0.5 );

                // the wrapper must agree with the tree, and with the legacy raycast
                Matrix< DDRMat > tMatrixPoint = to_matrix( tPoint, tDimension );
                tComparison.mLegacyMismatches += ( raycast_point( aObject, tMatrixPoint ) == INSIDE ) != tInside;
                if ( aCompareToLegacy )
                {
                    tComparison.mLegacyMismatches += ( raycast_point_legacy( aObject, tMatrixPoint ) == INSIDE ) != tInside;
                }
            }

            return tComparison;
        }
    }    // namespace

    //-------------------------------------------------------------------------------

    TEST_CASE(
            "gen::sdf::BVH",
            "[geomeng],[sdf],[BVH]" )
    {
        if ( par_size() == 1 )
        {
            std::string tMorisRoot = moris::get_base_moris_dir();

            SECTION( "SDF BVH: matches legacy raycast on the existing test meshes" )
            {
                Object tTetrahedron( tMorisRoot + "projects/GEN/SDF/test/data/tetrahedron.obj" );
                Object tRhombus( tMorisRoot + "projects/GEN/SDF/test/data/rhombus.obj" );

                Comparison tComparison = compare_on_random_points( tTetrahedron, 5000, 1 );
                CHECK( tComparison.mLegacyMismatches == 0 );
                CHECK( tComparison.mWindingMismatches == 0 );
                CHECK( tComparison.mNotAxisCast == 0 );
                CHECK( tComparison.mNumInside > 500 );

                tComparison = compare_on_random_points( tRhombus, 5000, 2 );
                CHECK( tComparison.mLegacyMismatches == 0 );
                CHECK( tComparison.mWindingMismatches == 0 );
                CHECK( tComparison.mNotAxisCast == 0 );
                CHECK( tComparison.mNumInside > 500 );

                // the search tree does not move the object
                Matrix< DDRMat > tCoordinates = tTetrahedron.get_facet( 2 ).get_vertex_coords();
                CHECK( std::abs( tCoordinates( 0, 0 ) - 1.5 ) < 1e-12 );
            }

            SECTION( "SDF BVH: matches legacy raycast on random points, 3D" )
            {
                // convex
                Object     tSphere( create_sphere( 24, 12 ).write( "sphere" ) );
                Comparison tComparison = compare_on_random_points( tSphere, 3000, 3 );
                CHECK( tComparison.mLegacyMismatches == 0 );
                CHECK( tComparison.mWindingMismatches == 0 );
                CHECK( tComparison.mNotAxisCast == 0 );

                // not convex: rays cross the surface up to four times
                Object tTorus( create_torus( 32, 16 ).write( "torus" ) );
                tComparison = compare_on_random_points( tTorus, 3000, 4 );
                CHECK( tComparison.mLegacyMismatches == 0 );
                CHECK( tComparison.mWindingMismatches == 0 );
                CHECK( tComparison.mNotAxisCast == 0 );
                CHECK( tComparison.mNumInside > 300 );
            }

            SECTION( "SDF BVH: block with a hole, regression for points in a span that is not the last" )
            {
                Object     tBlock( create_drilled_block().write( "drilled_block" ) );
                const BVH& tBVH = get_bvh( tBlock );

                std::mt19937                           tGenerator( 5 );
                std::uniform_real_distribution< real > tUniform( -0.1, 1.1 );

                uint tNumWrong       = 0;
                uint tNumLegacyWrong = 0;
                uint tNumInside      = 0;
                for ( uint iPoint = 0; iPoint < 3000; ++iPoint )
                {
                    real tPoint[ 3 ] = { 2.0 * tUniform( tGenerator ), tUniform( tGenerator ), 0.5 * tUniform( tGenerator ) };
                    bool tExpected   = is_inside_drilled_block( tPoint );

                    tNumInside += tExpected;
                    tNumWrong += ( tBVH.get_region( tPoint ) == BVH_Region::INSIDE ) != tExpected;
                    tNumWrong += ( raycast_point( tBlock, to_matrix( tPoint, 3 ) ) == INSIDE ) != tExpected;
                    tNumLegacyWrong += ( raycast_point_legacy( tBlock, to_matrix( tPoint, 3 ) ) == INSIDE ) != tExpected;
                }

                CHECK( tNumWrong == 0 );
                CHECK( tNumLegacyWrong == 0 );
                CHECK( tNumInside > 1000 );
            }

            SECTION( "SDF BVH: matches legacy raycast on random points, 2D" )
            {
                Object     tCircle( create_star( 64, 5, 1.0 ).write( "circle" ) );
                Comparison tComparison = compare_on_random_points( tCircle, 3000, 6 );
                CHECK( tComparison.mLegacyMismatches == 0 );
                CHECK( tComparison.mWindingMismatches == 0 );
                CHECK( tComparison.mNotAxisCast == 0 );

                Object tStar( create_star( 200, 5, 0.4 ).write( "star" ) );
                tComparison = compare_on_random_points( tStar, 3000, 7 );
                CHECK( tComparison.mLegacyMismatches == 0 );
                CHECK( tComparison.mWindingMismatches == 0 );
                CHECK( tComparison.mNotAxisCast == 0 );
                CHECK( tComparison.mNumInside > 300 );
            }

            SECTION( "SDF BVH: rays through edges and vertices" )
            {
                // unit cube, each face split along a diagonal
                std::vector< real > tCorners;
                auto                tAddTriangle = [ & ]( std::initializer_list< uint > aCorners ) {
                    for ( uint tCorner : aCorners )
                    {
                        tCorners.push_back( tCorner & 1 ? 1.0 : 0.0 );
                        tCorners.push_back( tCorner & 2 ? 1.0 : 0.0 );
                        tCorners.push_back( tCorner & 4 ? 1.0 : 0.0 );
                    }
                };
                uint tFaces[ 6 ][ 4 ] = { { 0, 2, 3, 1 }, { 4, 5, 7, 6 }, { 0, 1, 5, 4 }, { 2, 6, 7, 3 }, { 0, 4, 6, 2 }, { 1, 3, 7, 5 } };
                for ( auto& tFace : tFaces )
                {
                    tAddTriangle( { tFace[ 0 ], tFace[ 1 ], tFace[ 2 ] } );
                    tAddTriangle( { tFace[ 0 ], tFace[ 2 ], tFace[ 3 ] } );
                }
                BVH tCube( 3, tCorners );

                // Lattice that contains the cube corners, edge midpoints and face centers: every axis cast from a lattice
                // point passes exactly through a vertex, an edge, or a face diagonal, or lies in the plane of a face.
                uint tNumWrong    = 0;
                uint tNumChecked  = 0;
                uint tNotAxisCast = 0;
                for ( int i = -2; i <= 6; ++i )
                {
                    for ( int j = -2; j <= 6; ++j )
                    {
                        for ( int k = -2; k <= 6; ++k )
                        {
                            real tPoint[ 3 ] = { 0.25 * i, 0.25 * j, 0.25 * k };

                            bool tStrictlyInside  = i > 0 and i < 4 and j > 0 and j < 4 and k > 0 and k < 4;
                            bool tStrictlyOutside = i < 0 or i > 4 or j < 0 or j > 4 or k < 0 or k > 4;
                            if ( not tStrictlyInside and not tStrictlyOutside )
                            {
                                // on the surface: must return, any answer is accepted
                                tCube.get_region( tPoint );
                                continue;
                            }

                            BVH_Resolution tResolution;
                            BVH_Region     tRegion = tCube.get_region( tPoint, &tResolution );
                            tNumChecked++;
                            tNumWrong += ( tRegion == BVH_Region::INSIDE ) != tStrictlyInside;
                            tNotAxisCast += tResolution != BVH_Resolution::AXIS_CAST;
                        }
                    }
                }
                CHECK( tNumChecked == 9 * 9 * 9 - ( 5 * 5 * 5 - 3 * 3 * 3 ) );
                CHECK( tNumWrong == 0 );
                CHECK( tNotAxisCast == 0 );

                // a ray along a body diagonal passes through two corners where six triangles meet
                real                   tOrigin[ 3 ]    = { -1.0, -1.0, -1.0 };
                real                   tDirection[ 3 ] = { 1.0, 1.0, 1.0 };
                std::vector< BVH_Hit > tHits;
                tCube.intersect_line( tOrigin, tDirection, 0.0, 10.0, tHits );
                REQUIRE( tHits.size() == 2 );
                CHECK( std::abs( tHits[ 0 ].mParameter - 1.0 ) < 1e-12 );
                CHECK( std::abs( tHits[ 1 ].mParameter - 2.0 ) < 1e-12 );

                // a point on a face is reported as such
                real tOnFace[ 3 ] = { 0.3, 0.6, 1.0 };
                CHECK( tCube.get_region( tOnFace ) == BVH_Region::ON_SURFACE );

                // 2D: the rhombus has its vertices on the coordinate axes
                Object tRhombus( tMorisRoot + "projects/GEN/SDF/test/data/rhombus.obj" );

                // points on a facet and on a vertex are reported as unsure, which GEN reads as on the interface
                Matrix< DDRMat > tPointOnLine   = { { 0.25 }, { 0.25 } };
                Matrix< DDRMat > tPointOnVertex = { { 0.0 }, { -0.5 } };
                CHECK( raycast_point( tRhombus, tPointOnLine ) == UNSURE );
                CHECK( raycast_point( tRhombus, tPointOnVertex ) == UNSURE );
                for ( real tCoordinate : { -0.75, -0.25, 0.0, 0.25, 0.75 } )
                {
                    Matrix< DDRMat > tPointOnX = { { tCoordinate }, { 0.0 } };
                    Matrix< DDRMat > tPointOnY = { { 0.0 }, { tCoordinate } };
                    Object_Region    tExpected = std::abs( tCoordinate ) < 0.5 ? INSIDE : OUTSIDE;
                    CHECK( raycast_point( tRhombus, tPointOnX ) == tExpected );
                    CHECK( raycast_point( tRhombus, tPointOnY ) == tExpected );
                }
            }

            SECTION( "SDF BVH: tree finds the same hits as a loop over all facets" )
            {
                for ( uint tDimension : { 2, 3 } )
                {
                    Object     tObject( tDimension == 3 ? create_torus( 40, 20 ).write( "torus_lines" ) : create_star( 300, 7, 0.3 ).write( "star_lines" ) );
                    const BVH& tBVH = get_bvh( tObject );

                    std::mt19937                           tGenerator( 8 + tDimension );
                    std::uniform_real_distribution< real > tUniform( -1.6, 1.6 );

                    uint tNumDifferent = 0;
                    uint tNumHits      = 0;
                    for ( uint iLine = 0; iLine < 2000; ++iLine )
                    {
                        real tOrigin[ 3 ]    = { tUniform( tGenerator ), tUniform( tGenerator ), tUniform( tGenerator ) };
                        real tDirection[ 3 ] = { tUniform( tGenerator ), tUniform( tGenerator ), tUniform( tGenerator ) };

                        // every fourth line is along a coordinate axis
                        if ( iLine % 4 == 0 )
                        {
                            tDirection[ ( iLine / 4 ) % tDimension ]     = 0.0;
                            tDirection[ ( iLine / 4 + 1 ) % tDimension ] = tDimension == 3 ? 0.0 : tDirection[ ( iLine / 4 + 1 ) % tDimension ];
                            tDirection[ ( iLine / 4 + 2 ) % 3 ]          = tDimension == 3 ? 1.0 : tDirection[ ( iLine / 4 + 2 ) % 3 ];
                        }

                        // alternate between full lines, rays and segments
                        real tLower = iLine % 3 == 0 ? -std::numeric_limits< real >::infinity() : 0.0;
                        real tUpper = iLine % 3 == 2 ? 1.0 : std::numeric_limits< real >::infinity();

                        std::vector< BVH_Hit > tTreeHits;
                        std::vector< BVH_Hit > tAllHits;
                        tBVH.intersect_line( tOrigin, tDirection, tLower, tUpper, tTreeHits );
                        tBVH.intersect_line_all_facets( tOrigin, tDirection, tLower, tUpper, tAllHits );

                        bool tSame = tTreeHits.size() == tAllHits.size();
                        for ( uint iHit = 0; tSame and iHit < tTreeHits.size(); ++iHit )
                        {
                            tSame = tTreeHits[ iHit ].mFacet == tAllHits[ iHit ].mFacet and tTreeHits[ iHit ].mParameter == tAllHits[ iHit ].mParameter;
                        }
                        tNumDifferent += not tSame;
                        tNumHits += tTreeHits.size();

                        // a full line crosses a closed surface an even number of times
                        if ( iLine % 3 == 0 )
                        {
                            tNumDifferent += tTreeHits.size() % 2;
                        }
                    }
                    CHECK( tNumDifferent == 0 );
                    CHECK( tNumHits > 1000 );
                }
            }

            SECTION( "SDF BVH: edge intersection in global coordinates matches legacy transformation" )
            {
                for ( uint tDimension : { 2, 3 } )
                {
                    Object tObject( tDimension == 3 ? create_torus( 24, 12 ).write( "torus_edges" ) : create_star( 60, 5, 0.4 ).write( "star_edges" ) );

                    std::mt19937                           tGenerator( 10 + tDimension );
                    std::uniform_real_distribution< real > tUniform( -1.5, 1.5 );

                    uint tNumDifferent    = 0;
                    uint tNumIntersected  = 0;
                    real tMaxDifference   = 0.0;
                    uint tNumEdges        = 300;
                    uint tNumVerbatimSame = 0;
                    for ( uint iEdge = 0; iEdge < tNumEdges; ++iEdge )
                    {
                        real tFirst[ 3 ]  = { tUniform( tGenerator ), tUniform( tGenerator ), 0.5 * tUniform( tGenerator ) };
                        real tSecond[ 3 ] = { tUniform( tGenerator ), tUniform( tGenerator ), 0.5 * tUniform( tGenerator ) };

                        // half of the edges are along a coordinate axis, like the edges of a background grid
                        if ( iEdge % 2 == 0 )
                        {
                            uint tAxis = ( iEdge / 2 ) % tDimension;
                            for ( uint iAxis = 0; iAxis < 3; ++iAxis )
                            {
                                tSecond[ iAxis ] = iAxis == tAxis ? tFirst[ iAxis ] + 0.3 : tFirst[ iAxis ];
                            }
                        }

                        Matrix< DDRMat > tFirstPoint  = to_matrix( tFirst, tDimension );
                        Matrix< DDRMat > tSecondPoint = to_matrix( tSecond, tDimension );
                        Matrix< DDRMat > tDirection( tDimension, 1 );
                        for ( uint iAxis = 0; iAxis < tDimension; ++iAxis )
                        {
                            tDirection( iAxis ) = tSecond[ iAxis ] - tFirst[ iAxis ];
                        }

                        Vector< real > tParameters = compute_ray_facet_intersections( tObject, tFirstPoint, tDirection );
                        real           tLocal      = tParameters.size() == 0 ? MORIS_REAL_MAX : 2.0 * tParameters( 0 ) - 1.0;
                        real           tLegacy     = intersect_edge_legacy( tObject, tFirstPoint, tSecondPoint, true );

                        // the code as it was before agrees with its intended behavior for some edge directions only
                        real tVerbatim = intersect_edge_legacy( tObject, tFirstPoint, tSecondPoint, false );
                        tNumVerbatimSame += tVerbatim == tLegacy or std::abs( tVerbatim - tLegacy ) < 1e-6 * ( 1.0 + std::abs( tLegacy ) );

                        // In 2D the legacy cast also returns facets behind the first point if the point is in their bounding box.
                        // Those are not intersections of the ray, skip them.
                        if ( tDimension == 2 and tLegacy < -1.0 )
                        {
                            continue;
                        }

                        if ( tLocal == MORIS_REAL_MAX or tLegacy == MORIS_REAL_MAX )
                        {
                            tNumDifferent += tLocal != tLegacy;
                        }
                        else
                        {
                            tNumIntersected++;
                            tMaxDifference = std::max( tMaxDifference, std::abs( tLocal - tLegacy ) );
                            tNumDifferent += std::abs( tLocal - tLegacy ) > 1e-6 * ( 1.0 + std::abs( tLocal ) );
                        }
                    }
                    CHECK( tNumDifferent == 0 );
                    CHECK( tNumIntersected > 50 );
                    CHECK( tMaxDifference < 1e-6 );

                    // documents the state of the code before, not a requirement
                    WARN( tDimension << "D: legacy edge transformation as written agrees with its intended result on "
                                     << tNumVerbatimSame << " of " << tNumEdges << " edges" );
                }
            }

            SECTION( "SDF BVH: segment that grazes a sharp edge is not a cut" )
            {
                // unit cube
                Test_Mesh tMesh;
                for ( uint iCorner = 0; iCorner < 8; ++iCorner )
                {
                    tMesh.mVertices.push_back( { iCorner & 1 ? 1.0 : 0.0, iCorner & 2 ? 1.0 : 0.0, iCorner & 4 ? 1.0 : 0.0 } );
                }
                uint tFaces[ 6 ][ 4 ] = { { 0, 2, 3, 1 }, { 4, 5, 7, 6 }, { 0, 1, 5, 4 }, { 2, 6, 7, 3 }, { 0, 4, 6, 2 }, { 1, 3, 7, 5 } };
                for ( auto& tFace : tFaces )
                {
                    tMesh.mFacets.push_back( { tFace[ 0 ], tFace[ 1 ], tFace[ 2 ] } );
                    tMesh.mFacets.push_back( { tFace[ 0 ], tFace[ 2 ], tFace[ 3 ] } );
                }
                Object tCube( tMesh.write( "cube_grazing" ) );

                // Segments that touch one of the twelve cube edges from outside: both end points are outside.
                // The edge is along tAxis at the corner ( tU, tV ) of the other two axes.
                uint tNumSegments      = 0;
                uint tNumOdd           = 0;
                uint tNumOddIfMerged   = 0;
                uint tNumTouching      = 0;
                for ( uint tAxis = 0; tAxis < 3; ++tAxis )
                {
                    for ( uint iCorner = 0; iCorner < 4; ++iCorner )
                    {
                        real tU = iCorner & 1 ? 1.0 : 0.0;
                        real tV = iCorner & 2 ? 1.0 : 0.0;

                        // direction in the plane across the edge that stays outside of the cube on both sides
                        real tDirectionU = tU > 0.5 ? -1.0 : 1.0;
                        real tDirectionV = tV > 0.5 ? 1.0 : -1.0;

                        for ( real tAlong : { 0.25, 0.5, 0.75 } )
                        {
                            for ( real tHalfLength : { 0.25, 0.5 } )
                            {
                                Matrix< DDRMat > tOrigin( 3, 1 );
                                Matrix< DDRMat > tDirection( 3, 1 );
                                tOrigin( tAxis )                = tAlong;
                                tOrigin( ( tAxis + 1 ) % 3 )    = tU - tHalfLength * tDirectionU;
                                tOrigin( ( tAxis + 2 ) % 3 )    = tV - tHalfLength * tDirectionV;
                                tDirection( tAxis )             = 0.0;
                                tDirection( ( tAxis + 1 ) % 3 ) = 2.0 * tHalfLength * tDirectionU;
                                tDirection( ( tAxis + 2 ) % 3 ) = 2.0 * tHalfLength * tDirectionV;

                                // both end points are outside
                                Matrix< DDRMat > tEnd( 3, 1 );
                                for ( uint iAxis = 0; iAxis < 3; ++iAxis )
                                {
                                    tEnd( iAxis ) = tOrigin( iAxis ) + tDirection( iAxis );
                                }
                                REQUIRE( raycast_point( tCube, tOrigin ) == OUTSIDE );
                                REQUIRE( raycast_point( tCube, tEnd ) == OUTSIDE );

                                // number of hits on the segment, with hits at the same location kept and merged
                                uint tNumKept   = 0;
                                uint tNumMerged = 0;
                                for ( real tParameter : compute_ray_facet_intersections( tCube, tOrigin, tDirection, true ) )
                                {
                                    tNumKept += tParameter <= 1.0;
                                }
                                for ( real tParameter : compute_ray_facet_intersections( tCube, tOrigin, tDirection, false ) )
                                {
                                    tNumMerged += tParameter <= 1.0;
                                }

                                tNumSegments++;
                                tNumOdd += tNumKept % 2;
                                tNumOddIfMerged += tNumMerged % 2;
                                tNumTouching += tNumKept > 0;
                            }
                        }
                    }
                }

                CHECK( tNumSegments == 72 );

                // a segment with both ends outside must never look cut
                CHECK( tNumOdd == 0 );

                // the tie break lets some of the segments touch the edge and some miss it
                CHECK( tNumTouching > 0 );
                CHECK( tNumTouching == tNumOddIfMerged );
            }

            SECTION( "SDF BVH: surface with gaps is resolved by the winding number" )
            {
                // sphere with one in fifty triangles removed
                Test_Mesh tMesh  = create_sphere( 40, 20 );
                Test_Mesh tLeaky = tMesh;
                tLeaky.mFacets.clear();
                for ( uint iFacet = 0; iFacet < tMesh.mFacets.size(); ++iFacet )
                {
                    if ( iFacet % 50 != 7 )
                    {
                        tLeaky.mFacets.push_back( tMesh.mFacets[ iFacet ] );
                    }
                }
                Object     tObject( tLeaky.write( "leaky_sphere" ) );
                const BVH& tBVH = get_bvh( tObject );

                std::mt19937                           tGenerator( 12 );
                std::uniform_real_distribution< real > tUniform( -1.2, 1.2 );

                uint tNumWrong   = 0;
                uint tNumWinding = 0;
                uint tNumOblique = 0;
                uint tNumChecked = 0;
                for ( uint iPoint = 0; iPoint < 20000; ++iPoint )
                {
                    real tPoint[ 3 ] = { tUniform( tGenerator ), tUniform( tGenerator ), tUniform( tGenerator ) };
                    real tRadius     = std::sqrt( std::pow( tPoint[ 0 ] - 0.013, 2 ) + std::pow( tPoint[ 1 ] - 0.021, 2 ) + std::pow( tPoint[ 2 ] + 0.017, 2 ) );

                    // stay away from the surface, where the answer for a surface with holes is a matter of definition
                    if ( std::abs( tRadius - 1.0 ) < 0.2 )
                    {
                        continue;
                    }

                    BVH_Resolution tResolution;
                    BVH_Region     tRegion = tBVH.get_region( tPoint, &tResolution );

                    tNumChecked++;
                    tNumWinding += tResolution == BVH_Resolution::WINDING_NUMBER;
                    tNumOblique += tResolution == BVH_Resolution::OBLIQUE_CAST;
                    tNumWrong += ( tRegion == BVH_Region::INSIDE ) != ( tRadius < 1.0 );

                    // the winding number alone is always right here
                    tNumWrong += ( std::abs( tBVH.compute_winding_number( tPoint ) ) > 0.5 ) != ( tRadius < 1.0 );
                }

                INFO( "checked " << tNumChecked << ", by oblique cast " << tNumOblique << ", by winding number " << tNumWinding );
                CHECK( tNumChecked > 5000 );

                // winding number of the closed sphere: magnitude 1 inside, 0 outside
                Object tClosed( tMesh.write( "closed_sphere" ) );
                real   tCenter[ 3 ]  = { 0.1, -0.2, 0.3 };
                real   tOutside[ 3 ] = { 1.1, -0.9, 0.3 };
                CHECK( std::abs( std::abs( get_bvh( tClosed ).compute_winding_number( tCenter ) ) - 1.0 ) < 1e-10 );
                CHECK( std::abs( get_bvh( tClosed ).compute_winding_number( tOutside ) ) < 1e-10 );

                // with gaps it is close to that
                CHECK( std::abs( std::abs( tBVH.compute_winding_number( tCenter ) ) - 1.0 ) < 0.05 );
                CHECK( std::abs( tBVH.compute_winding_number( tOutside ) ) < 0.05 );

                // a single open patch: every line that is cast
                // through this point crosses the patch
                std::vector< real > tPatch = { 20.0, -10.0, -9.7, -10.0, 20.0, -9.7, -10.0, -10.0, 20.3 };
                BVH                 tOpen( 3, tPatch );
                real                tNearPatch[ 3 ] = { 0.0, 0.0, 0.0 };
                BVH_Resolution      tResolution;
                CHECK( tOpen.get_region( tNearPatch, &tResolution ) == BVH_Region::OUTSIDE );
                CHECK( tResolution == BVH_Resolution::WINDING_NUMBER );

                // A cast can pass through two gaps, or through none of the surface at all for a point inside: it then looks
                // consistent and is wrong. This is a property of ray casting, only the winding number is immune.
                CHECK( tNumWrong < tNumChecked / 100 );
            }
        }
    }

    //-------------------------------------------------------------------------------

    /**
     * Timing of the search tree against the legacy implementation over several mesh sizes.
     * Hidden: run with the test name or the tag [SDF_BVH_benchmark].
     */
    TEST_CASE(
            "gen::sdf::BVH benchmark",
            "[.][SDF_BVH_benchmark]" )
    {
        if ( par_size() == 1 )
        {
            auto tSeconds = []( std::chrono::steady_clock::time_point aStart ) {
                return std::chrono::duration< real >( std::chrono::steady_clock::now() - aStart ).count();
            };

            std::cout << "\nSDF BVH benchmark, torus. Times in microseconds per query.\n"
                      << "    facets  build[ms]  point legacy   point tree   speedup    edge legacy    edge tree   speedup  mismatches\n";

            for ( uint tNumU : { 16, 32, 64, 128, 256, 512 } )
            {
                Object tObject( create_torus( tNumU, tNumU / 2 ).write( "torus_benchmark" ) );
                uint   tNumFacets = tObject.get_num_facets();

                auto       tStart = std::chrono::steady_clock::now();
                const BVH& tBVH   = get_bvh( tObject );
                real       tBuild = tSeconds( tStart );

                // points: nodes of a regular background grid would be similar
                std::mt19937                           tGenerator( 20 );
                std::uniform_real_distribution< real > tUniform( -1.5, 1.5 );

                uint tNumTreePoints   = 20000;
                uint tNumLegacyPoints = std::max( uint( 20 ), std::min( uint( 2000 ), uint( 4000000 / tNumFacets ) ) );

                std::vector< Matrix< DDRMat > > tPoints;
                for ( uint iPoint = 0; iPoint < tNumTreePoints; ++iPoint )
                {
                    real tPoint[ 3 ] = { tUniform( tGenerator ), tUniform( tGenerator ), 0.4 * tUniform( tGenerator ) };
                    tPoints.push_back( to_matrix( tPoint, 3 ) );
                }

                std::vector< Object_Region > tTreeRegions( tNumTreePoints );
                tStart = std::chrono::steady_clock::now();
                for ( uint iPoint = 0; iPoint < tNumTreePoints; ++iPoint )
                {
                    tTreeRegions[ iPoint ] = raycast_point( tObject, tPoints[ iPoint ] );
                }
                real tPointTree = tSeconds( tStart ) / tNumTreePoints;

                uint tMismatches = 0;
                tStart           = std::chrono::steady_clock::now();
                for ( uint iPoint = 0; iPoint < tNumLegacyPoints; ++iPoint )
                {
                    tMismatches += raycast_point_legacy( tObject, tPoints[ iPoint ] ) != tTreeRegions[ iPoint ];
                }
                real tPointLegacy = tSeconds( tStart ) / tNumLegacyPoints;

                // edges of a background grid with spacing 0.05
                uint tNumTreeEdges   = 20000;
                uint tNumLegacyEdges = std::max( uint( 3 ), std::min( uint( 200 ), uint( 200000 / tNumFacets ) ) );

                std::vector< Matrix< DDRMat > > tDirections;
                for ( uint iEdge = 0; iEdge < tNumTreeEdges; ++iEdge )
                {
                    Matrix< DDRMat > tDirection( 3, 1, 0.0 );
                    tDirection( iEdge % 3 ) = 0.05;
                    tDirections.push_back( tDirection );
                }

                std::vector< real > tTreeLocal( tNumTreeEdges );
                tStart = std::chrono::steady_clock::now();
                for ( uint iEdge = 0; iEdge < tNumTreeEdges; ++iEdge )
                {
                    Vector< real > tParameters = compute_ray_facet_intersections( tObject, tPoints[ iEdge ], tDirections[ iEdge ] );
                    tTreeLocal[ iEdge ]        = tParameters.size() == 0 ? MORIS_REAL_MAX : 2.0 * tParameters( 0 ) - 1.0;
                }
                real tEdgeTree = tSeconds( tStart ) / tNumTreeEdges;

                tStart = std::chrono::steady_clock::now();
                for ( uint iEdge = 0; iEdge < tNumLegacyEdges; ++iEdge )
                {
                    Matrix< DDRMat > tSecondPoint( 3, 1 );
                    for ( uint iAxis = 0; iAxis < 3; ++iAxis )
                    {
                        tSecondPoint( iAxis ) = tPoints[ iEdge ]( iAxis ) + tDirections[ iEdge ]( iAxis );
                    }
                    real tLegacy = intersect_edge_legacy( tObject, tPoints[ iEdge ], tSecondPoint, true );
                    if ( tLegacy == MORIS_REAL_MAX or tTreeLocal[ iEdge ] == MORIS_REAL_MAX )
                    {
                        tMismatches += tLegacy != tTreeLocal[ iEdge ];
                    }
                    else
                    {
                        tMismatches += std::abs( tLegacy - tTreeLocal[ iEdge ] ) > 1e-5 * ( 1.0 + std::abs( tLegacy ) );
                    }
                }
                real tEdgeLegacy = tSeconds( tStart ) / tNumLegacyEdges;

                std::cout << std::setw( 10 ) << tNumFacets
                          << std::setw( 11 ) << std::fixed << std::setprecision( 2 ) << 1e3 * tBuild
                          << std::setw( 14 ) << 1e6 * tPointLegacy
                          << std::setw( 13 ) << 1e6 * tPointTree
                          << std::setw( 10 ) << std::setprecision( 0 ) << tPointLegacy / tPointTree
                          << std::setw( 15 ) << std::setprecision( 2 ) << 1e6 * tEdgeLegacy
                          << std::setw( 13 ) << 1e6 * tEdgeTree
                          << std::setw( 10 ) << std::setprecision( 0 ) << tEdgeLegacy / tEdgeTree
                          << std::setw( 12 ) << tMismatches << "\n";

                CHECK( tMismatches == 0 );
                CHECK( tBVH.get_num_facets() == tNumFacets );
            }
            std::cout << std::flush;
        }
    }

    //-------------------------------------------------------------------------------
}    // namespace moris::sdf
