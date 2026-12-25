/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_GEN_Surface_Mesh_Deformation.cpp
 *
 */

/*
 * These tests only need Catch and cl_GEN_Surface_Mesh_Deformation.hpp, so they can be built without MORIS:
 *
 *   echo '#define CATCH_CONFIG_MAIN' > main.cpp && echo '#include "catch.hpp"' >> main.cpp
 *   g++ -std=c++17 -Iinclude -Iprojects/GEN/src/ADV main.cpp projects/GEN/test/ut_GEN_Surface_Mesh_Deformation.cpp
 */

#include "catch.hpp"

#include <random>

#include "cl_GEN_Surface_Mesh_Deformation.hpp"

namespace moris::gen
{
    namespace
    {
        //--------------------------------------------------------------------------------------------------------------
        // Test helpers
        //--------------------------------------------------------------------------------------------------------------

        // A minimal surface mesh: reference vertices and facet connectivity (2 vertices per facet in 2D, 3 in 3D)
        struct Test_Surface_Mesh
        {
            std::size_t                                 mDimension;
            std::vector< Deformation_Point >            mVertices;
            std::vector< std::array< std::size_t, 3 > > mFacets;
        };

        // Rhombus from projects/GEN/SDF/test/data/rhombus.obj
        Test_Surface_Mesh
        create_rhombus()
        {
            return { 2,
                { { 0.5, 0.0, 0.0 }, { 0.0, 0.5, 0.0 }, { -0.5, 0.0, 0.0 }, { 0.0, -0.5, 0.0 } },
                { { 0, 1, 0 }, { 1, 2, 0 }, { 2, 3, 0 }, { 3, 0, 0 } } };
        }

        // Octahedron with unequal semi-axes, so that no facet is aligned with anything
        Test_Surface_Mesh
        create_octahedron()
        {
            return { 3,
                { { 0.6, 0.0, 0.0 }, { -0.5, 0.0, 0.0 }, { 0.0, 0.7, 0.0 }, { 0.0, -0.4, 0.0 }, { 0.0, 0.0, 0.8 }, { 0.0, 0.0, -0.3 } },
                { { 0, 2, 4 }, { 2, 1, 4 }, { 1, 3, 4 }, { 3, 0, 4 }, { 2, 0, 5 }, { 1, 2, 5 }, { 3, 1, 5 }, { 0, 3, 5 } } };
        }

        // Result of intersecting an edge with a deformed surface mesh
        struct Test_Intersection
        {
            bool                    mFound = false;
            std::size_t             mFacet = 0;
            Deformation_Point       mCoordinates{};
            Edge_Facet_Intersection mIntersection{ 2, {}, {}, {} };
        };

        // Deforms the mesh and finds the first intersection along the edge, by checking every facet
        Test_Intersection
        intersect(
                const Test_Surface_Mesh&        aMesh,
                const Surface_Mesh_Deformation& aDeformation,
                const std::vector< double >&    aVariables,
                const Deformation_Point&        aFirstParent,
                const Deformation_Point&        aSecondParent )
        {
            Test_Intersection tResult;
            for ( std::size_t iFacet = 0; iFacet < aMesh.mFacets.size(); iFacet++ )
            {
                std::array< Deformation_Point, 3 > tVertices{};
                for ( std::size_t iVertex = 0; iVertex < aMesh.mDimension; iVertex++ )
                {
                    tVertices[ iVertex ] = aDeformation.deform( aMesh.mVertices[ aMesh.mFacets[ iFacet ][ iVertex ] ], aVariables );
                }
                Edge_Facet_Intersection tIntersection( aMesh.mDimension, aFirstParent, aSecondParent, tVertices );
                if ( tIntersection.mExists
                        and tIntersection.get_min_barycentric( aMesh.mDimension ) >= -1e-12
                        and std::abs( tIntersection.mLocalCoordinate ) <= 1.0
                        and ( not tResult.mFound or tIntersection.mLocalCoordinate < tResult.mIntersection.mLocalCoordinate ) )
                {
                    tResult.mFound        = true;
                    tResult.mFacet        = iFacet;
                    tResult.mIntersection = tIntersection;
                }
            }
            for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
            {
                tResult.mCoordinates[ iAxis ] = aFirstParent[ iAxis ]
                                              + 0.5 * ( 1.0 + tResult.mIntersection.mLocalCoordinate ) * ( aSecondParent[ iAxis ] - aFirstParent[ iAxis ] );
            }
            return tResult;
        }

        // Analytic derivative of the intersection coordinates with respect to every variable: this is the chain rule
        // that Intersection_Node_Surface_Mesh::append_dcoordinate_dadv() implements
        std::vector< Deformation_Point >
        get_dcoordinates_dvariables(
                const Test_Surface_Mesh&        aMesh,
                const Surface_Mesh_Deformation& aDeformation,
                const std::vector< double >&    aVariables,
                const Deformation_Point&        aFirstParent,
                const Deformation_Point&        aSecondParent,
                const Test_Intersection&        aIntersection )
        {
            std::vector< Deformation_Point > tSensitivities( aVariables.size(), Deformation_Point{ 0.0, 0.0, 0.0 } );
            std::vector< Deformation_Point > tVertexDerivatives;
            for ( std::size_t iVertex = 0; iVertex < aMesh.mDimension; iVertex++ )
            {
                aDeformation.deform( aMesh.mVertices[ aMesh.mFacets[ aIntersection.mFacet ][ iVertex ] ], aVariables, tVertexDerivatives );
                Deformation_Point tDxiDVertex = aIntersection.mIntersection.get_dxi_dvertex( iVertex );
                for ( std::size_t iVariable = 0; iVariable < aVariables.size(); iVariable++ )
                {
                    double tDxiDVariable = deformation_dot( tDxiDVertex, tVertexDerivatives[ iVariable ] );
                    for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
                    {
                        tSensitivities[ iVariable ][ iAxis ] += 0.5 * ( aSecondParent[ iAxis ] - aFirstParent[ iAxis ] ) * tDxiDVariable;
                    }
                }
            }
            return tSensitivities;
        }

        // Variables away from their defaults, so that no term of the derivative is trivially zero
        std::vector< double >
        create_random_variables( const Surface_Mesh_Deformation& aDeformation, std::mt19937& aGenerator, double aMagnitude )
        {
            std::uniform_real_distribution< double > tDistribution( -aMagnitude, aMagnitude );
            std::vector< double >                    tVariables = aDeformation.get_default_variables();
            for ( double& iVariable : tVariables )
            {
                iVariable += tDistribution( aGenerator );
            }
            return tVariables;
        }

        void
        check_close( const Deformation_Point& aA, const Deformation_Point& aB, double aTolerance )
        {
            for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
            {
                CHECK( aA[ iAxis ] == Approx( aB[ iAxis ] ).margin( aTolerance ) );
            }
        }

        // The four deformations that the tests loop over
        std::vector< Surface_Mesh_Deformation >
        create_test_deformations( std::size_t aDimension )
        {
            Deformation_Point tCenter = { 0.05, -0.1, aDimension == 3 ? 0.07 : 0.0 };
            Deformation_Point tMin    = { -0.9, -0.8, aDimension == 3 ? -0.7 : 0.0 };
            Deformation_Point tMax    = { 1.0, 0.9, aDimension == 3 ? 1.1 : 0.0 };
            return {
                Surface_Mesh_Deformation( aDimension, tCenter ),
                Surface_Mesh_Deformation( aDimension, tCenter, { 2, 3, 2 }, tMin, tMax, Lattice_Basis::LINEAR ),
                Surface_Mesh_Deformation( aDimension, tCenter, { 2, 3, 2 }, tMin, tMax, Lattice_Basis::BERNSTEIN ),
                Surface_Mesh_Deformation( aDimension, tCenter, { 1, 1, 1 }, tMin, tMax, Lattice_Basis::BERNSTEIN )
            };
        }
    }    // namespace

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Deformation Layout", "[gen], [surface mesh deformation]" )
    {
        // No lattice
        Surface_Mesh_Deformation tAffine2D( 2 );
        Surface_Mesh_Deformation tAffine3D( 3 );
        CHECK( tAffine2D.get_num_variables() == 6 );
        CHECK( tAffine3D.get_num_variables() == 10 );
        CHECK( not tAffine3D.has_lattice() );

        // Lattice
        Surface_Mesh_Deformation tLattice2D( 2, { 0.0, 0.0, 0.0 }, { 2, 3, 7 }, { -1.0, -1.0, 0.0 }, { 1.0, 1.0, 0.0 } );
        Surface_Mesh_Deformation tLattice3D( 3, { 0.0, 0.0, 0.0 }, { 2, 3, 4 }, { -1.0, -1.0, -1.0 }, { 1.0, 1.0, 1.0 } );
        CHECK( tLattice2D.get_num_lattice_control_points() == 12 );
        CHECK( tLattice2D.get_num_variables() == 6 + 24 );
        CHECK( tLattice3D.get_num_lattice_control_points() == 60 );
        CHECK( tLattice3D.get_num_variables() == 10 + 180 );
        CHECK( tLattice3D.get_lattice_index( tLattice3D.get_lattice_control_point( 2, 3, 4 ), 2 ) == tLattice3D.get_num_variables() - 1 );

        // A lattice with zero cells along a used axis is no lattice
        Surface_Mesh_Deformation tNoLattice( 3, { 0.0, 0.0, 0.0 }, { 2, 0, 4 }, { -1.0, -1.0, -1.0 }, { 1.0, 1.0, 1.0 } );
        CHECK( not tNoLattice.has_lattice() );

        // Default variables give the identity
        for ( std::size_t iDimension = 2; iDimension <= 3; iDimension++ )
        {
            for ( const Surface_Mesh_Deformation& iDeformation : create_test_deformations( iDimension ) )
            {
                Deformation_Point tReference = { 0.3, -0.2, iDimension == 3 ? 0.4 : 0.0 };
                check_close( iDeformation.deform( tReference, iDeformation.get_default_variables() ), tReference, 1e-14 );
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Deformation Known Values", "[gen], [surface mesh deformation]" )
    {
        // 2D: stretch x by 2, scale by 3, rotate 90 degrees, translate by (10, 20), all about center (1, 1)
        Surface_Mesh_Deformation tDeformation2D( 2, { 1.0, 1.0, 0.0 } );
        std::vector< double >    tVariables2D                     = tDeformation2D.get_default_variables();
        tVariables2D[ tDeformation2D.get_translation_index( 0 ) ] = 10.0;
        tVariables2D[ tDeformation2D.get_translation_index( 1 ) ] = 20.0;
        tVariables2D[ tDeformation2D.get_rotation_index( 0 ) ]    = std::acos( 0.0 );
        tVariables2D[ tDeformation2D.get_scale_index() ]          = 3.0;
        tVariables2D[ tDeformation2D.get_stretch_index( 0 ) ]     = 2.0;

        // (2, 3) -> from center (1, 2) -> stretched (2, 2) -> scaled (6, 6) -> rotated (-6, 6) -> (1 - 6 + 10, 1 + 6 + 20)
        check_close( tDeformation2D.deform( { 2.0, 3.0, 0.0 }, tVariables2D ), { 5.0, 27.0, 0.0 }, 1e-12 );

        // 3D: rotation of 90 degrees about each axis in turn; R = Rz Ry Rx, so x is applied first
        Surface_Mesh_Deformation tDeformation3D( 3 );
        std::vector< double >    tVariables3D                  = tDeformation3D.get_default_variables();
        tVariables3D[ tDeformation3D.get_rotation_index( 0 ) ] = std::acos( 0.0 );
        check_close( tDeformation3D.deform( { 0.0, 1.0, 0.0 }, tVariables3D ), { 0.0, 0.0, 1.0 }, 1e-12 );
        tVariables3D[ tDeformation3D.get_rotation_index( 1 ) ] = std::acos( 0.0 );
        check_close( tDeformation3D.deform( { 0.0, 1.0, 0.0 }, tVariables3D ), { 1.0, 0.0, 0.0 }, 1e-12 );
        tVariables3D[ tDeformation3D.get_rotation_index( 2 ) ] = std::acos( 0.0 );
        check_close( tDeformation3D.deform( { 0.0, 1.0, 0.0 }, tVariables3D ), { 0.0, 1.0, 0.0 }, 1e-12 );

        // Lattice: a vertex at a control point moves exactly with that control point, for both bases at a box corner
        for ( Lattice_Basis iBasis : { Lattice_Basis::LINEAR, Lattice_Basis::BERNSTEIN } )
        {
            Surface_Mesh_Deformation tLattice( 3, { 0.0, 0.0, 0.0 }, { 2, 2, 2 }, { -1.0, -1.0, -1.0 }, { 1.0, 1.0, 1.0 }, iBasis );
            std::vector< double >    tVariables    = tLattice.get_default_variables();
            std::size_t              tControlPoint = tLattice.get_lattice_control_point( 2, 0, 2 );
            check_close( tLattice.get_lattice_control_point_position( 2, 0, 2 ), { 1.0, -1.0, 1.0 }, 1e-14 );
            tVariables[ tLattice.get_lattice_index( tControlPoint, 0 ) ] = 0.1;
            tVariables[ tLattice.get_lattice_index( tControlPoint, 1 ) ] = 0.2;
            tVariables[ tLattice.get_lattice_index( tControlPoint, 2 ) ] = 0.3;
            check_close( tLattice.deform( { 1.0, -1.0, 1.0 }, tVariables ), { 1.1, -0.8, 1.3 }, 1e-12 );

            // The opposite corner does not move
            check_close( tLattice.deform( { -1.0, 1.0, -1.0 }, tVariables ), { -1.0, 1.0, -1.0 }, 1e-12 );

            // A point outside of the box moves like the nearest point of the box
            check_close( tLattice.deform( { 3.0, -2.0, 1.5 }, tVariables ), { 3.1, -1.8, 1.8 }, 1e-12 );
        }

        // Lattice: the weights sum to one, so moving every control point the same way is a translation
        std::mt19937                             tGenerator( 7 );
        std::uniform_real_distribution< double > tDistribution( -1.5, 1.5 );
        for ( std::size_t iDimension = 2; iDimension <= 3; iDimension++ )
        {
            for ( const Surface_Mesh_Deformation& iDeformation : create_test_deformations( iDimension ) )
            {
                std::vector< double > tVariables = iDeformation.get_default_variables();
                for ( std::size_t iControlPoint = 0; iControlPoint < iDeformation.get_num_lattice_control_points(); iControlPoint++ )
                {
                    for ( std::size_t iAxis = 0; iAxis < iDimension; iAxis++ )
                    {
                        tVariables[ iDeformation.get_lattice_index( iControlPoint, iAxis ) ] = 0.25 * ( (double)iAxis + 1.0 );
                    }
                }
                for ( std::size_t iPoint = 0; iPoint < 20; iPoint++ )
                {
                    Deformation_Point tReference = { tDistribution( tGenerator ), tDistribution( tGenerator ), iDimension == 3 ? tDistribution( tGenerator ) : 0.0 };
                    Deformation_Point tExpected  = tReference;
                    if ( iDeformation.has_lattice() )
                    {
                        tExpected = { tReference[ 0 ] + 0.25, tReference[ 1 ] + 0.5, iDimension == 3 ? tReference[ 2 ] + 0.75 : 0.0 };
                    }
                    check_close( iDeformation.deform( tReference, tVariables ), tExpected, 1e-12 );
                }
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Deformation Derivatives", "[gen], [surface mesh deformation], [sensitivity]" )
    {
        std::mt19937                             tGenerator( 42 );
        std::uniform_real_distribution< double > tDistribution( -1.2, 1.2 );
        double                                   tPerturbation = 1e-6;

        for ( std::size_t iDimension = 2; iDimension <= 3; iDimension++ )
        {
            for ( const Surface_Mesh_Deformation& iDeformation : create_test_deformations( iDimension ) )
            {
                for ( std::size_t iPoint = 0; iPoint < 25; iPoint++ )
                {
                    // Random reference point (some of them outside of the lattice box) and random variables
                    Deformation_Point     tReference = { tDistribution( tGenerator ), tDistribution( tGenerator ), iDimension == 3 ? tDistribution( tGenerator ) : 0.0 };
                    std::vector< double > tVariables = create_random_variables( iDeformation, tGenerator, 0.3 );

                    // Analytic derivatives
                    std::vector< Deformation_Point > tDerivatives;
                    Deformation_Point                tCurrent = iDeformation.deform( tReference, tVariables, tDerivatives );
                    REQUIRE( tDerivatives.size() == iDeformation.get_num_variables() );
                    check_close( tCurrent, iDeformation.deform( tReference, tVariables ), 0.0 );

                    // Central finite differences
                    for ( std::size_t iVariable = 0; iVariable < tVariables.size(); iVariable++ )
                    {
                        std::vector< double > tPlus  = tVariables;
                        std::vector< double > tMinus = tVariables;
                        tPlus[ iVariable ] += tPerturbation;
                        tMinus[ iVariable ] -= tPerturbation;
                        Deformation_Point tPlusPoint  = iDeformation.deform( tReference, tPlus );
                        Deformation_Point tMinusPoint = iDeformation.deform( tReference, tMinus );
                        Deformation_Point tFiniteDifference;
                        for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
                        {
                            tFiniteDifference[ iAxis ] = ( tPlusPoint[ iAxis ] - tMinusPoint[ iAxis ] ) / ( 2.0 * tPerturbation );
                        }
                        check_close( tDerivatives[ iVariable ], tFiniteDifference, 1e-8 );
                    }
                }
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Edge Facet Intersection", "[gen], [surface mesh deformation], [intersection]" )
    {
        // 2D: same case as "Surface Mesh Intersections" in ut_GEN_Intersection_Surface_Mesh.cpp, on the first rhombus facet
        Edge_Facet_Intersection tIntersection2D( 2, { 0.2, 0.35, 0.0 }, { 0.3, 0.15, 0.0 }, { { { 0.5, 0.0, 0.0 }, { 0.0, 0.5, 0.0 }, {} } } );
        REQUIRE( tIntersection2D.mExists );
        CHECK( tIntersection2D.mLocalCoordinate == Approx( 0.0 ).margin( 1e-14 ) );
        CHECK( tIntersection2D.mBarycentric[ 0 ] == Approx( 0.5 ) );
        CHECK( tIntersection2D.mBarycentric[ 1 ] == Approx( 0.5 ) );
        CHECK( tIntersection2D.get_derivative_status( 2 ) == Intersection_Derivative_Status::VALID );

        // 3D: triangle in the plane z = 1, edge along z from 0 to 4 through (0.2, 0.3)
        std::array< Deformation_Point, 3 > tTriangle = { { { 0.0, 0.0, 1.0 }, { 1.0, 0.0, 1.0 }, { 0.0, 1.0, 1.0 } } };
        Edge_Facet_Intersection            tIntersection3D( 3, { 0.2, 0.3, 0.0 }, { 0.2, 0.3, 4.0 }, tTriangle );
        REQUIRE( tIntersection3D.mExists );
        CHECK( tIntersection3D.mLocalCoordinate == Approx( -0.5 ) );
        CHECK( tIntersection3D.mBarycentric[ 0 ] == Approx( 0.5 ) );
        CHECK( tIntersection3D.mBarycentric[ 1 ] == Approx( 0.2 ) );
        CHECK( tIntersection3D.mBarycentric[ 2 ] == Approx( 0.3 ) );
        CHECK( tIntersection3D.get_derivative_status( 3 ) == Intersection_Derivative_Status::VALID );

        // Moving the whole triangle up by dz moves xi by 2 dz / 4, split over the vertices by their weights
        check_close( tIntersection3D.get_dxi_dvertex( 0 ), { 0.0, 0.0, 0.25 }, 1e-14 );
        check_close( tIntersection3D.get_dxi_dvertex( 1 ), { 0.0, 0.0, 0.1 }, 1e-14 );
        check_close( tIntersection3D.get_dxi_dvertex( 2 ), { 0.0, 0.0, 0.15 }, 1e-14 );

        // Status: edge that misses the triangle, edge parallel to it, edge through a triangle side, edge ending on it
        CHECK( Edge_Facet_Intersection( 3, { 0.8, 0.8, 0.0 }, { 0.8, 0.8, 4.0 }, tTriangle ).get_derivative_status( 3 ) == Intersection_Derivative_Status::OUTSIDE_FACET );
        CHECK( Edge_Facet_Intersection( 3, { 0.2, 0.3, 0.0 }, { 0.7, 0.3, 0.0 }, tTriangle ).get_derivative_status( 3 ) == Intersection_Derivative_Status::EDGE_PARALLEL_TO_FACET );
        CHECK( not Edge_Facet_Intersection( 3, { 0.2, 0.3, 0.0 }, { 0.7, 0.3, 0.0 }, tTriangle ).mExists );
        CHECK( Edge_Facet_Intersection( 3, { 0.5, 0.5, 0.0 }, { 0.5, 0.5, 4.0 }, tTriangle ).get_derivative_status( 3 ) == Intersection_Derivative_Status::ON_FACET_BOUNDARY );
        CHECK( Edge_Facet_Intersection( 3, { 0.2, 0.3, 0.0 }, { 0.2, 0.3, 1.0 }, tTriangle ).get_derivative_status( 3 ) == Intersection_Derivative_Status::ON_PARENT_NODE );

        // Degenerate triangle
        CHECK( not Edge_Facet_Intersection( 3, { 0.2, 0.3, 0.0 }, { 0.2, 0.3, 4.0 }, { { { 0.0, 0.0, 1.0 }, { 1.0, 0.0, 1.0 }, { 2.0, 0.0, 1.0 } } } ).mExists );
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Edge Facet Intersection Derivatives", "[gen], [surface mesh deformation], [intersection], [sensitivity]" )
    {
        std::mt19937                             tGenerator( 2024 );
        std::uniform_real_distribution< double > tDistribution( -1.0, 1.0 );
        double                                   tPerturbation = 1e-6;
        unsigned int                             tNumChecked   = 0;

        for ( std::size_t iDimension = 2; iDimension <= 3; iDimension++ )
        {
            for ( std::size_t iCase = 0; iCase < 200; iCase++ )
            {
                // Random facet and edge. All of these are inputs of the intersection: [ P0, P1, V0, V1, V2 ]
                std::array< Deformation_Point, 5 > tPoints{};
                for ( Deformation_Point& iPoint : tPoints )
                {
                    iPoint = { tDistribution( tGenerator ), tDistribution( tGenerator ), iDimension == 3 ? tDistribution( tGenerator ) : 0.0 };
                }
                auto tIntersect = [ & ]( const std::array< Deformation_Point, 5 >& aPoints ) {
                    return Edge_Facet_Intersection( iDimension, aPoints[ 0 ], aPoints[ 1 ], { { aPoints[ 2 ], aPoints[ 3 ], aPoints[ 4 ] } } );
                };
                Edge_Facet_Intersection tIntersection = tIntersect( tPoints );

                // Keep well-conditioned cases. The derivative formulas hold for the facet's plane, whether or not the
                // intersection is inside of the facet, so that is not a requirement here.
                if ( not tIntersection.mExists or std::abs( tIntersection.mLocalCoordinate ) > 3.0
                        or std::abs( tIntersection.mNormalDotEdge ) < 0.05 )
                {
                    continue;
                }
                tNumChecked++;

                // Barycentric weights reproduce the intersection point
                for ( std::size_t iAxis = 0; iAxis < iDimension; iAxis++ )
                {
                    double tOnEdge  = tPoints[ 0 ][ iAxis ] + 0.5 * ( 1.0 + tIntersection.mLocalCoordinate ) * ( tPoints[ 1 ][ iAxis ] - tPoints[ 0 ][ iAxis ] );
                    double tOnFacet = 0.0;
                    for ( std::size_t iVertex = 0; iVertex < iDimension; iVertex++ )
                    {
                        tOnFacet += tIntersection.mBarycentric[ iVertex ] * tPoints[ 2 + iVertex ][ iAxis ];
                    }
                    CHECK( tOnEdge == Approx( tOnFacet ).margin( 1e-10 ) );
                }

                // Analytic derivatives with respect to every input point
                std::array< Deformation_Point, 5 > tAnalytic = {
                    tIntersection.get_dxi_dfirst_parent(),
                    tIntersection.get_dxi_dsecond_parent(),
                    tIntersection.get_dxi_dvertex( 0 ),
                    tIntersection.get_dxi_dvertex( 1 ),
                    iDimension == 3 ? tIntersection.get_dxi_dvertex( 2 ) : Deformation_Point{ 0.0, 0.0, 0.0 }
                };

                // Central finite differences
                for ( std::size_t iPoint = 0; iPoint < 2 + iDimension; iPoint++ )
                {
                    for ( std::size_t iAxis = 0; iAxis < iDimension; iAxis++ )
                    {
                        std::array< Deformation_Point, 5 > tPlus  = tPoints;
                        std::array< Deformation_Point, 5 > tMinus = tPoints;
                        tPlus[ iPoint ][ iAxis ] += tPerturbation;
                        tMinus[ iPoint ][ iAxis ] -= tPerturbation;
                        double tFiniteDifference = ( tIntersect( tPlus ).mLocalCoordinate - tIntersect( tMinus ).mLocalCoordinate ) / ( 2.0 * tPerturbation );
                        CHECK( tAnalytic[ iPoint ][ iAxis ] == Approx( tFiniteDifference ).epsilon( 1e-6 ).margin( 1e-6 ) );
                    }
                }
            }
        }

        // Make sure the filter above did not throw away the test
        CHECK( tNumChecked > 200 );
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Deformation Intersection Sensitivities", "[gen], [surface mesh deformation], [intersection], [sensitivity]" )
    {
        // Full chain: design variables -> deformed surface mesh -> intersection of a background edge with the mesh.
        // The finite difference deforms the whole mesh and searches all facets again, so it does not share any of the
        // derivative code.
        std::mt19937                             tGenerator( 17 );
        std::uniform_real_distribution< double > tDistribution( -1.0, 1.0 );
        double                                   tPerturbation = 1e-6;

        for ( std::size_t iDimension = 2; iDimension <= 3; iDimension++ )
        {
            Test_Surface_Mesh tMesh = iDimension == 2 ? create_rhombus() : create_octahedron();

            for ( const Surface_Mesh_Deformation& iDeformation : create_test_deformations( iDimension ) )
            {
                unsigned int tNumChecked            = 0;
                unsigned int tNumRigidNonzero       = 0;
                unsigned int tNumLatticeNonzero     = 0;
                unsigned int tNumFacetChangeSkipped = 0;

                for ( std::size_t iCase = 0; iCase < 300; iCase++ )
                {
                    // Random variables and a random edge from near the middle of the mesh to the outside
                    std::vector< double > tVariables    = create_random_variables( iDeformation, tGenerator, 0.1 );
                    Deformation_Point     tFirstParent  = { 0.1 * tDistribution( tGenerator ), 0.1 * tDistribution( tGenerator ), iDimension == 3 ? 0.1 * tDistribution( tGenerator ) : 0.0 };
                    Deformation_Point     tDirection    = { tDistribution( tGenerator ), tDistribution( tGenerator ), iDimension == 3 ? tDistribution( tGenerator ) : 0.0 };
                    double                tLength       = std::sqrt( deformation_dot( tDirection, tDirection ) );
                    Deformation_Point     tSecondParent = tFirstParent;
                    for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
                    {
                        tSecondParent[ iAxis ] += 2.0 * tDirection[ iAxis ] / tLength;
                    }

                    // Intersection; only check where the derivative is declared valid, with a margin so that the
                    // finite difference does not step onto the neighboring facet
                    // (the deformed mesh can, rarely, move off of the first parent so that the edge misses it)
                    Test_Intersection tIntersection = intersect( tMesh, iDeformation, tVariables, tFirstParent, tSecondParent );
                    if ( not tIntersection.mFound
                            or tIntersection.mIntersection.get_derivative_status( iDimension, 1e-3 ) != Intersection_Derivative_Status::VALID )
                    {
                        tNumFacetChangeSkipped++;
                        continue;
                    }
                    tNumChecked++;

                    // Analytic sensitivities
                    std::vector< Deformation_Point > tSensitivities =
                            get_dcoordinates_dvariables( tMesh, iDeformation, tVariables, tFirstParent, tSecondParent, tIntersection );

                    // Central finite differences on the intersection coordinates
                    for ( std::size_t iVariable = 0; iVariable < tVariables.size(); iVariable++ )
                    {
                        std::vector< double > tPlus  = tVariables;
                        std::vector< double > tMinus = tVariables;
                        tPlus[ iVariable ] += tPerturbation;
                        tMinus[ iVariable ] -= tPerturbation;
                        Test_Intersection tPlusIntersection  = intersect( tMesh, iDeformation, tPlus, tFirstParent, tSecondParent );
                        Test_Intersection tMinusIntersection = intersect( tMesh, iDeformation, tMinus, tFirstParent, tSecondParent );
                        REQUIRE( tPlusIntersection.mFacet == tIntersection.mFacet );
                        REQUIRE( tMinusIntersection.mFacet == tIntersection.mFacet );

                        Deformation_Point tFiniteDifference;
                        for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
                        {
                            tFiniteDifference[ iAxis ] = ( tPlusIntersection.mCoordinates[ iAxis ] - tMinusIntersection.mCoordinates[ iAxis ] ) / ( 2.0 * tPerturbation );
                        }
                        check_close( tSensitivities[ iVariable ], tFiniteDifference, 1e-7 );

                        // Count nonzero sensitivities, so that the test cannot pass by comparing zeros
                        if ( std::sqrt( deformation_dot( tFiniteDifference, tFiniteDifference ) ) > 1e-3 )
                        {
                            ( iVariable < iDeformation.get_num_affine_variables() ? tNumRigidNonzero : tNumLatticeNonzero )++;
                        }
                    }

                    // The intersection only moves along the edge
                    Deformation_Point tEdge = deformation_subtract( tSecondParent, tFirstParent );
                    for ( const Deformation_Point& iSensitivity : tSensitivities )
                    {
                        Deformation_Point tOffEdge = deformation_cross( iSensitivity, tEdge );
                        CHECK( std::sqrt( deformation_dot( tOffEdge, tOffEdge ) ) < 1e-12 );
                    }
                }

                // Most cases are checked, and both kinds of variables have been exercised
                CHECK( tNumChecked > 200 );
                CHECK( tNumChecked + tNumFacetChangeSkipped == 300 );
                CHECK( tNumRigidNonzero > 5 * tNumChecked );
                if ( iDeformation.has_lattice() )
                {
                    CHECK( tNumLatticeNonzero > 2 * tNumChecked );
                }
            }
        }
    }

    //------------------------------------------------------------------------------------------------------------------

    TEST_CASE( "Surface Mesh Intersection Invalid Derivative", "[gen], [surface mesh deformation], [intersection], [sensitivity]" )
    {
        // The horizontal edge y = 0 hits the rhombus exactly at its vertex (0.5, 0), which the first and last facets
        // share. Moving the rhombus up or down by h moves the intersection to x = 0.5 - |h|: the position is continuous,
        // but its derivative with respect to the translation jumps from +1 to -1. This is what happens whenever an
        // intersection crosses from one facet to the next.
        Test_Surface_Mesh        tMesh = create_rhombus();
        Surface_Mesh_Deformation tDeformation( 2 );
        std::vector< double >    tVariables    = tDeformation.get_default_variables();
        std::size_t              tVariable     = tDeformation.get_translation_index( 1 );
        Deformation_Point        tFirstParent  = { 0.2, 0.0, 0.0 };
        Deformation_Point        tSecondParent = { 0.8, 0.0, 0.0 };
        double                   tPerturbation = 1e-6;

        // The status reports it
        Test_Intersection tIntersection = intersect( tMesh, tDeformation, tVariables, tFirstParent, tSecondParent );
        REQUIRE( tIntersection.mFound );
        CHECK( tIntersection.mCoordinates[ 0 ] == Approx( 0.5 ) );
        CHECK( tIntersection.mIntersection.get_derivative_status( 2 ) == Intersection_Derivative_Status::ON_FACET_BOUNDARY );

        // One-sided finite differences disagree
        std::vector< double > tUp   = tVariables;
        std::vector< double > tDown = tVariables;
        tUp[ tVariable ] += tPerturbation;
        tDown[ tVariable ] -= tPerturbation;
        Test_Intersection tUpIntersection   = intersect( tMesh, tDeformation, tUp, tFirstParent, tSecondParent );
        Test_Intersection tDownIntersection = intersect( tMesh, tDeformation, tDown, tFirstParent, tSecondParent );
        CHECK( tUpIntersection.mFacet != tDownIntersection.mFacet );
        double tForward  = ( tUpIntersection.mCoordinates[ 0 ] - tIntersection.mCoordinates[ 0 ] ) / tPerturbation;
        double tBackward = ( tIntersection.mCoordinates[ 0 ] - tDownIntersection.mCoordinates[ 0 ] ) / tPerturbation;
        CHECK( tForward == Approx( -1.0 ).epsilon( 1e-6 ) );
        CHECK( tBackward == Approx( 1.0 ).epsilon( 1e-6 ) );

        // The analytic value is the one-sided derivative of whichever facet was found
        std::vector< Deformation_Point > tSensitivities =
                get_dcoordinates_dvariables( tMesh, tDeformation, tVariables, tFirstParent, tSecondParent, tIntersection );
        CHECK( std::abs( tSensitivities[ tVariable ][ 0 ] ) == Approx( 1.0 ) );

        // An edge parallel to a facet has no usable derivative, and the functions return zero instead of dividing by zero
        Edge_Facet_Intersection tParallel( 2, { 0.6, 0.0, 0.0 }, { 0.1, 0.5, 0.0 }, { { tMesh.mVertices[ 0 ], tMesh.mVertices[ 1 ], {} } } );
        CHECK( tParallel.get_derivative_status( 2 ) == Intersection_Derivative_Status::EDGE_PARALLEL_TO_FACET );
        check_close( tParallel.get_dxi_dvertex( 0 ), { 0.0, 0.0, 0.0 }, 0.0 );
    }

    //------------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
