/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Surface_Mesh_Deformation.hpp
 *
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

/*
 * This header is deliberately free of any MORIS or third-party include, so that the math that makes an imported
 * surface mesh movable can be compiled and tested on its own (see ut_GEN_Surface_Mesh_Deformation.cpp).
 *
 * It contains two things:
 *
 * 1. Surface_Mesh_Deformation: the map from a vertex of the imported mesh (its "reference" position, as read from the
 *    file) to its current position, as a function of a vector of design variables, together with the derivative of
 *    the current position with respect to every variable.
 *
 * 2. Edge_Facet_Intersection: the intersection of a background edge with one facet of the surface mesh (a triangle
 *    in 3D, a line in 2D), and the derivative of the edge local coordinate with respect to the facet vertices and the
 *    edge end points.
 */

namespace moris::gen
{
    /// A point or vector. The third entry is unused (zero) in 2D.
    using Deformation_Point = std::array< double, 3 >;

    //------------------------------------------------------------------------------------------------------------------
    // Small vector helpers
    //------------------------------------------------------------------------------------------------------------------

    inline double
    deformation_dot( const Deformation_Point& aA, const Deformation_Point& aB )
    {
        return aA[ 0 ] * aB[ 0 ] + aA[ 1 ] * aB[ 1 ] + aA[ 2 ] * aB[ 2 ];
    }

    inline Deformation_Point
    deformation_cross( const Deformation_Point& aA, const Deformation_Point& aB )
    {
        return { aA[ 1 ] * aB[ 2 ] - aA[ 2 ] * aB[ 1 ],
            aA[ 2 ] * aB[ 0 ] - aA[ 0 ] * aB[ 2 ],
            aA[ 0 ] * aB[ 1 ] - aA[ 1 ] * aB[ 0 ] };
    }

    inline Deformation_Point
    deformation_subtract( const Deformation_Point& aA, const Deformation_Point& aB )
    {
        return { aA[ 0 ] - aB[ 0 ], aA[ 1 ] - aB[ 1 ], aA[ 2 ] - aB[ 2 ] };
    }

    //------------------------------------------------------------------------------------------------------------------
    // Deformation
    //------------------------------------------------------------------------------------------------------------------

    /**
     * Basis used by the free-form control lattice.
     *
     * LINEAR:    Piecewise multilinear (hat functions). A control point only moves the cells that touch it, so the
     *            derivative is sparse, but the deformed surface has a kink across every lattice plane.
     * BERNSTEIN: Classic free-form deformation (Sederberg and Parry). One polynomial over the whole box, so the
     *            deformation is smooth, but every control point moves every vertex.
     */
    enum class Lattice_Basis
    {
        LINEAR,
        BERNSTEIN
    };

    /**
     * Maps reference vertex positions of an imported surface mesh to their current positions.
     *
     * With y = x0 + sum_k w_k( x0 ) d_k   (free-form lattice, applied in the reference frame)
     *      x = c + R( theta ) diag( s * a ) ( y - c ) + t
     *
     * where the design variables are, in this order,
     *
     *      t      translation, one per dimension                              (default 0)
     *      theta  rotation in radians: one angle about z in 2D; in 3D three   (default 0)
     *             angles with R = Rz( theta_z ) Ry( theta_y ) Rx( theta_x )
     *      s      uniform scale about the center c                            (default 1)
     *      a      stretch along each reference axis about the center c        (default 1)
     *      d_k    displacement of lattice control point k, one per dimension  (default 0)
     *
     * and c is a fixed center (not a variable). The lattice weights w_k only depend on the reference position, so they
     * do not change during an optimization.
     *
     * Note that s and a are redundant (s * a is what matters); fix one of them, or the optimizer sees a null direction.
     */
    class Surface_Mesh_Deformation
    {
      private:
        std::size_t                  mDimension;
        Deformation_Point            mCenter;
        std::array< std::size_t, 3 > mLatticeCells;    // number of lattice cells per axis, all zero if there is no lattice
        Deformation_Point            mLatticeMin;
        Deformation_Point            mLatticeMax;
        Lattice_Basis                mLatticeBasis;

      public:
        /**
         * Constructor without a control lattice (translation, rotation, scale and stretch only).
         *
         * @param aDimension Spatial dimension, 2 or 3
         * @param aCenter Center of rotation, scale and stretch
         */
        explicit Surface_Mesh_Deformation(
                std::size_t              aDimension = 3,
                const Deformation_Point& aCenter    = { 0.0, 0.0, 0.0 } )
                : mDimension( aDimension )
                , mCenter( aCenter )
                , mLatticeCells( { 0, 0, 0 } )
                , mLatticeMin( { 0.0, 0.0, 0.0 } )
                , mLatticeMax( { 1.0, 1.0, 1.0 } )
                , mLatticeBasis( Lattice_Basis::LINEAR )
        {
        }

        /**
         * Constructor with a control lattice.
         *
         * @param aDimension Spatial dimension, 2 or 3
         * @param aCenter Center of rotation, scale and stretch
         * @param aLatticeCells Number of lattice cells per axis (the lattice has one more control point than cells
         * along each axis). In 2D the third entry is ignored.
         * @param aLatticeMin Lower corner of the lattice box, in the reference frame
         * @param aLatticeMax Upper corner of the lattice box, in the reference frame
         * @param aLatticeBasis Lattice basis
         */
        Surface_Mesh_Deformation(
                std::size_t                         aDimension,
                const Deformation_Point&            aCenter,
                const std::array< std::size_t, 3 >& aLatticeCells,
                const Deformation_Point&            aLatticeMin,
                const Deformation_Point&            aLatticeMax,
                Lattice_Basis                       aLatticeBasis = Lattice_Basis::LINEAR )
                : mDimension( aDimension )
                , mCenter( aCenter )
                , mLatticeCells( aLatticeCells )
                , mLatticeMin( aLatticeMin )
                , mLatticeMax( aLatticeMax )
                , mLatticeBasis( aLatticeBasis )
        {
            if ( mDimension == 2 )
            {
                mLatticeCells[ 2 ] = 0;
            }

            // A lattice needs at least one cell along every axis
            for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                if ( mLatticeCells[ iAxis ] == 0 )
                {
                    mLatticeCells = { 0, 0, 0 };
                }
            }
        }

        //--------------------------------------------------------------------------------------------------------------
        // Variable layout
        //--------------------------------------------------------------------------------------------------------------

        std::size_t
        get_dimension() const
        {
            return mDimension;
        }

        bool
        has_lattice() const
        {
            return mLatticeCells[ 0 ] > 0;
        }

        std::size_t
        get_num_rotations() const
        {
            return mDimension == 2 ? 1 : 3;
        }

        /// Number of translation, rotation, scale and stretch variables (6 in 2D, 10 in 3D)
        std::size_t
        get_num_affine_variables() const
        {
            return 2 * mDimension + this->get_num_rotations() + 1;
        }

        std::size_t
        get_num_lattice_control_points() const
        {
            if ( not this->has_lattice() )
            {
                return 0;
            }
            return ( mLatticeCells[ 0 ] + 1 ) * ( mLatticeCells[ 1 ] + 1 ) * ( mLatticeCells[ 2 ] + 1 );
        }

        std::size_t
        get_num_variables() const
        {
            return this->get_num_affine_variables() + mDimension * this->get_num_lattice_control_points();
        }

        std::size_t
        get_translation_index( std::size_t aAxis ) const
        {
            return aAxis;
        }

        /// In 2D, aRotation must be 0 (angle about z). In 3D, 0, 1, 2 are the angles about x, y, z.
        std::size_t
        get_rotation_index( std::size_t aRotation ) const
        {
            return mDimension + aRotation;
        }

        std::size_t
        get_scale_index() const
        {
            return mDimension + this->get_num_rotations();
        }

        std::size_t
        get_stretch_index( std::size_t aAxis ) const
        {
            return mDimension + this->get_num_rotations() + 1 + aAxis;
        }

        /// Index of the control point at lattice position (i, j, k)
        std::size_t
        get_lattice_control_point( std::size_t aI, std::size_t aJ, std::size_t aK = 0 ) const
        {
            return aI + ( mLatticeCells[ 0 ] + 1 ) * ( aJ + ( mLatticeCells[ 1 ] + 1 ) * aK );
        }

        std::size_t
        get_lattice_index( std::size_t aControlPoint, std::size_t aAxis ) const
        {
            return this->get_num_affine_variables() + mDimension * aControlPoint + aAxis;
        }

        /// Reference position of a lattice control point
        Deformation_Point
        get_lattice_control_point_position( std::size_t aI, std::size_t aJ, std::size_t aK = 0 ) const
        {
            std::array< std::size_t, 3 > tIJK      = { aI, aJ, aK };
            Deformation_Point            tPosition = { 0.0, 0.0, 0.0 };
            for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                tPosition[ iAxis ] = mLatticeMin[ iAxis ]
                                   + ( mLatticeMax[ iAxis ] - mLatticeMin[ iAxis ] ) * (double)tIJK[ iAxis ] / (double)mLatticeCells[ iAxis ];
            }
            return tPosition;
        }

        /// Variable values for which the deformation is the identity
        std::vector< double >
        get_default_variables() const
        {
            std::vector< double > tVariables( this->get_num_variables(), 0.0 );
            tVariables[ this->get_scale_index() ] = 1.0;
            for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                tVariables[ this->get_stretch_index( iAxis ) ] = 1.0;
            }
            return tVariables;
        }

        //--------------------------------------------------------------------------------------------------------------
        // Evaluation
        //--------------------------------------------------------------------------------------------------------------

        /**
         * Gets the weight of every lattice control point at a reference position. Positions outside of the lattice box
         * are clamped to the box, so that the deformation stays continuous there.
         *
         * @param aReference Reference position
         * @return Weights, one per control point (empty if there is no lattice). They sum to one.
         */
        std::vector< double >
        get_lattice_weights( const Deformation_Point& aReference ) const
        {
            if ( not this->has_lattice() )
            {
                return {};
            }

            // Weights along each axis
            std::array< std::vector< double >, 3 > tAxisWeights;
            for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
            {
                if ( iAxis >= mDimension )
                {
                    tAxisWeights[ iAxis ] = { 1.0 };
                    continue;
                }

                double tLocal         = ( aReference[ iAxis ] - mLatticeMin[ iAxis ] ) / ( mLatticeMax[ iAxis ] - mLatticeMin[ iAxis ] );
                tLocal                = std::fmin( std::fmax( tLocal, 0.0 ), 1.0 );
                tAxisWeights[ iAxis ] = this->get_axis_weights( tLocal, mLatticeCells[ iAxis ] );
            }

            // Tensor product
            std::vector< double > tWeights( this->get_num_lattice_control_points() );
            for ( std::size_t iK = 0; iK < tAxisWeights[ 2 ].size(); iK++ )
            {
                for ( std::size_t iJ = 0; iJ < tAxisWeights[ 1 ].size(); iJ++ )
                {
                    for ( std::size_t iI = 0; iI < tAxisWeights[ 0 ].size(); iI++ )
                    {
                        tWeights[ this->get_lattice_control_point( iI, iJ, iK ) ] =
                                tAxisWeights[ 0 ][ iI ] * tAxisWeights[ 1 ][ iJ ] * tAxisWeights[ 2 ][ iK ];
                    }
                }
            }
            return tWeights;
        }

        /**
         * Gets the current position of a vertex.
         *
         * @param aReference Reference position of the vertex (as imported)
         * @param aVariables Design variable values, see class description for the layout
         * @return Current position
         */
        Deformation_Point
        deform(
                const Deformation_Point&     aReference,
                const std::vector< double >& aVariables ) const
        {
            return this->evaluate( aReference, aVariables, nullptr );
        }

        /**
         * Gets the current position of a vertex and its derivative with respect to all variables.
         *
         * @param aReference Reference position of the vertex (as imported)
         * @param aVariables Design variable values, see class description for the layout
         * @param aDerivatives Filled with one vector per variable: d( current position ) / d( variable )
         * @return Current position
         */
        Deformation_Point
        deform(
                const Deformation_Point&          aReference,
                const std::vector< double >&      aVariables,
                std::vector< Deformation_Point >& aDerivatives ) const
        {
            return this->evaluate( aReference, aVariables, &aDerivatives );
        }

      private:
        using Matrix_3x3 = std::array< std::array< double, 3 >, 3 >;

        static Matrix_3x3
        multiply( const Matrix_3x3& aA, const Matrix_3x3& aB )
        {
            Matrix_3x3 tC{};
            for ( std::size_t iRow = 0; iRow < 3; iRow++ )
            {
                for ( std::size_t iCol = 0; iCol < 3; iCol++ )
                {
                    for ( std::size_t iSum = 0; iSum < 3; iSum++ )
                    {
                        tC[ iRow ][ iCol ] += aA[ iRow ][ iSum ] * aB[ iSum ][ iCol ];
                    }
                }
            }
            return tC;
        }

        static Deformation_Point
        multiply( const Matrix_3x3& aA, const Deformation_Point& aX )
        {
            Deformation_Point tY{};
            for ( std::size_t iRow = 0; iRow < 3; iRow++ )
            {
                for ( std::size_t iCol = 0; iCol < 3; iCol++ )
                {
                    tY[ iRow ] += aA[ iRow ][ iCol ] * aX[ iCol ];
                }
            }
            return tY;
        }

        /**
         * Rotation about one coordinate axis, or its derivative with respect to the angle.
         */
        static Matrix_3x3
        axis_rotation( std::size_t aAxis, double aAngle, bool aDerivative )
        {
            double tCos = aDerivative ? -std::sin( aAngle ) : std::cos( aAngle );
            double tSin = aDerivative ? std::cos( aAngle ) : std::sin( aAngle );

            // The two axes that get mixed, in cyclic order
            std::size_t tFirst  = ( aAxis + 1 ) % 3;
            std::size_t tSecond = ( aAxis + 2 ) % 3;

            Matrix_3x3 tRotation{};
            tRotation[ aAxis ][ aAxis ]     = aDerivative ? 0.0 : 1.0;
            tRotation[ tFirst ][ tFirst ]   = tCos;
            tRotation[ tFirst ][ tSecond ]  = -tSin;
            tRotation[ tSecond ][ tFirst ]  = tSin;
            tRotation[ tSecond ][ tSecond ] = tCos;
            return tRotation;
        }

        /**
         * Rotation matrix R = Rz Ry Rx, or its derivative with respect to one of the angles.
         *
         * @param aAngles Angles about x, y and z
         * @param aDerivativeAxis Axis of the angle to differentiate with respect to, or 3 for the rotation itself
         */
        static Matrix_3x3
        rotation( const Deformation_Point& aAngles, std::size_t aDerivativeAxis )
        {
            return multiply(
                    axis_rotation( 2, aAngles[ 2 ], aDerivativeAxis == 2 ),
                    multiply(
                            axis_rotation( 1, aAngles[ 1 ], aDerivativeAxis == 1 ),
                            axis_rotation( 0, aAngles[ 0 ], aDerivativeAxis == 0 ) ) );
        }

        /**
         * Lattice weights along one axis.
         *
         * @param aLocal Local coordinate in the lattice box, between 0 and 1
         * @param aCells Number of cells along this axis
         */
        std::vector< double >
        get_axis_weights( double aLocal, std::size_t aCells ) const
        {
            std::vector< double > tWeights( aCells + 1, 0.0 );

            if ( mLatticeBasis == Lattice_Basis::LINEAR )
            {
                // Cell that the point is in, and the position within that cell
                double      tScaled   = aLocal * (double)aCells;
                std::size_t tCell     = (std::size_t)std::fmin( std::floor( tScaled ), (double)( aCells - 1 ) );
                double      tInCell   = tScaled - (double)tCell;
                tWeights[ tCell ]     = 1.0 - tInCell;
                tWeights[ tCell + 1 ] = tInCell;
            }
            else
            {
                // Bernstein polynomials of degree aCells, by de Casteljau recursion (stable for 0 <= aLocal <= 1)
                tWeights[ 0 ] = 1.0;
                for ( std::size_t iDegree = 1; iDegree <= aCells; iDegree++ )
                {
                    for ( std::size_t iBasis = iDegree; iBasis > 0; iBasis-- )
                    {
                        tWeights[ iBasis ] = ( 1.0 - aLocal ) * tWeights[ iBasis ] + aLocal * tWeights[ iBasis - 1 ];
                    }
                    tWeights[ 0 ] *= ( 1.0 - aLocal );
                }
            }
            return tWeights;
        }

        Deformation_Point
        evaluate(
                const Deformation_Point&          aReference,
                const std::vector< double >&      aVariables,
                std::vector< Deformation_Point >* aDerivatives ) const
        {
            // Step 1: free-form lattice in the reference frame
            Deformation_Point     tLatticePoint = aReference;
            std::vector< double > tWeights      = this->get_lattice_weights( aReference );
            for ( std::size_t iControlPoint = 0; iControlPoint < tWeights.size(); iControlPoint++ )
            {
                for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
                {
                    tLatticePoint[ iAxis ] += tWeights[ iControlPoint ] * aVariables[ this->get_lattice_index( iControlPoint, iAxis ) ];
                }
            }

            // Step 2: stretch and scale about the center
            Deformation_Point tFromCenter = deformation_subtract( tLatticePoint, mCenter );
            double            tScale      = aVariables[ this->get_scale_index() ];
            Deformation_Point tStretch    = { 1.0, 1.0, 1.0 };
            Deformation_Point tScaled     = { 0.0, 0.0, 0.0 };
            for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                tStretch[ iAxis ] = aVariables[ this->get_stretch_index( iAxis ) ];
                tScaled[ iAxis ]  = tScale * tStretch[ iAxis ] * tFromCenter[ iAxis ];
            }

            // Step 3: rotate about the center, then translate
            Deformation_Point tAngles = { 0.0, 0.0, 0.0 };
            if ( mDimension == 2 )
            {
                tAngles[ 2 ] = aVariables[ this->get_rotation_index( 0 ) ];
            }
            else
            {
                for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
                {
                    tAngles[ iAxis ] = aVariables[ this->get_rotation_index( iAxis ) ];
                }
            }
            Matrix_3x3        tRotation = rotation( tAngles, 3 );
            Deformation_Point tCurrent  = multiply( tRotation, tScaled );
            for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
            {
                tCurrent[ iAxis ] += mCenter[ iAxis ] + aVariables[ this->get_translation_index( iAxis ) ];
            }

            // Derivatives
            if ( aDerivatives )
            {
                aDerivatives->assign( this->get_num_variables(), Deformation_Point{ 0.0, 0.0, 0.0 } );

                // Translation
                for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
                {
                    ( *aDerivatives )[ this->get_translation_index( iAxis ) ][ iAxis ] = 1.0;
                }

                // Rotation
                if ( mDimension == 2 )
                {
                    ( *aDerivatives )[ this->get_rotation_index( 0 ) ] = multiply( rotation( tAngles, 2 ), tScaled );
                }
                else
                {
                    for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
                    {
                        ( *aDerivatives )[ this->get_rotation_index( iAxis ) ] = multiply( rotation( tAngles, iAxis ), tScaled );
                    }
                }

                // Scale and stretch
                for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
                {
                    for ( std::size_t iRow = 0; iRow < mDimension; iRow++ )
                    {
                        double tColumn = tRotation[ iRow ][ iAxis ] * tFromCenter[ iAxis ];
                        ( *aDerivatives )[ this->get_scale_index() ][ iRow ] += tStretch[ iAxis ] * tColumn;
                        ( *aDerivatives )[ this->get_stretch_index( iAxis ) ][ iRow ] = tScale * tColumn;
                    }
                }

                // Lattice control point displacements
                for ( std::size_t iControlPoint = 0; iControlPoint < tWeights.size(); iControlPoint++ )
                {
                    if ( tWeights[ iControlPoint ] == 0.0 )
                    {
                        continue;
                    }
                    for ( std::size_t iAxis = 0; iAxis < mDimension; iAxis++ )
                    {
                        for ( std::size_t iRow = 0; iRow < mDimension; iRow++ )
                        {
                            ( *aDerivatives )[ this->get_lattice_index( iControlPoint, iAxis ) ][ iRow ] =
                                    tWeights[ iControlPoint ] * tScale * tStretch[ iAxis ] * tRotation[ iRow ][ iAxis ];
                        }
                    }
                }
            }

            return tCurrent;
        }
    };

    //------------------------------------------------------------------------------------------------------------------
    // Edge-facet intersection
    //------------------------------------------------------------------------------------------------------------------

    /**
     * Whether the derivative of an intersection can be trusted.
     */
    enum class Intersection_Derivative_Status
    {
        VALID,                     // Intersection is strictly inside the facet and inside the edge
        EDGE_PARALLEL_TO_FACET,    // No unique intersection: the derivative is unbounded
        OUTSIDE_FACET,             // The edge misses this facet: the derivative is that of the facet's plane, not of the surface
        ON_FACET_BOUNDARY,         // Intersection is on an edge or vertex shared with another facet: only one-sided derivatives exist
        ON_PARENT_NODE             // Intersection sits on an end of the edge: the intersection is about to move to another edge
    };

    /**
     * Intersection of a background edge with the plane (3D) or line (2D) of one facet.
     *
     * The edge is p( xi ) = P0 + ( 1 + xi ) / 2 * ( P1 - P0 ), so xi = -1 at the first parent and +1 at the second.
     * The intersection satisfies n . ( p( xi ) - V0 ) = 0 with facet normal n.
     *
     * Derivatives. Let X = sum_i b_i V_i be the intersection written with its barycentric weights b_i on the facet.
     * A change of the vertices moves the facet's plane by sum_i b_i dV_i at X (plus a rotation about X, which is
     * tangential and does not move the plane at X to first order), therefore
     *
     *      d xi / d V_i = 2 b_i n^T / ( n . ( P1 - P0 ) )
     *      d xi / d P0  = -( 1 - xi ) n^T / ( n . ( P1 - P0 ) )
     *      d xi / d P1  = -( 1 + xi ) n^T / ( n . ( P1 - P0 ) )
     *
     * These hold as long as the intersection stays on the same facet. See Intersection_Derivative_Status.
     */
    struct Edge_Facet_Intersection
    {
        bool                    mExists          = false;                                   // False if the edge is parallel to the facet or the facet is degenerate
        double                  mLocalCoordinate = std::numeric_limits< double >::max();    // xi
        std::array< double, 3 > mBarycentric     = { 0.0, 0.0, 0.0 };                       // b_i, two entries used in 2D
        Deformation_Point       mNormal          = { 0.0, 0.0, 0.0 };                       // n, not normalized
        double                  mNormalDotEdge   = 0.0;                                     // n . ( P1 - P0 )

        /**
         * Computes the intersection.
         *
         * @param aDimension Spatial dimension, 2 (line facet with 2 vertices) or 3 (triangle facet with 3 vertices)
         * @param aFirstParent P0
         * @param aSecondParent P1
         * @param aVertices Facet vertices
         */
        Edge_Facet_Intersection(
                std::size_t                               aDimension,
                const Deformation_Point&                  aFirstParent,
                const Deformation_Point&                  aSecondParent,
                const std::array< Deformation_Point, 3 >& aVertices )
        {
            Deformation_Point tEdge = deformation_subtract( aSecondParent, aFirstParent );
            Deformation_Point tSide = deformation_subtract( aVertices[ 1 ], aVertices[ 0 ] );

            // Facet normal
            Deformation_Point tSecondSide = { 0.0, 0.0, 0.0 };
            if ( aDimension == 2 )
            {
                mNormal = { tSide[ 1 ], -tSide[ 0 ], 0.0 };
            }
            else
            {
                tSecondSide = deformation_subtract( aVertices[ 2 ], aVertices[ 0 ] );
                mNormal     = deformation_cross( tSide, tSecondSide );
            }
            mNormalDotEdge = deformation_dot( mNormal, tEdge );

            // Check that there is a unique intersection, relative to the sizes of the facet and the edge
            double tNormalSquared = deformation_dot( mNormal, mNormal );
            double tEdgeSquared   = deformation_dot( tEdge, tEdge );
            if ( tNormalSquared == 0.0 or tEdgeSquared == 0.0
                    or mNormalDotEdge * mNormalDotEdge <= 1e-24 * tNormalSquared * tEdgeSquared )
            {
                return;
            }
            mExists = true;

            // Local coordinate on the edge
            mLocalCoordinate = 2.0 * deformation_dot( mNormal, deformation_subtract( aVertices[ 0 ], aFirstParent ) ) / mNormalDotEdge - 1.0;

            // Intersection relative to the first vertex
            Deformation_Point tFromVertex;
            for ( std::size_t iAxis = 0; iAxis < 3; iAxis++ )
            {
                tFromVertex[ iAxis ] = aFirstParent[ iAxis ] + 0.5 * ( 1.0 + mLocalCoordinate ) * tEdge[ iAxis ] - aVertices[ 0 ][ iAxis ];
            }

            // Barycentric weights
            if ( aDimension == 2 )
            {
                mBarycentric[ 1 ] = deformation_dot( tFromVertex, tSide ) / deformation_dot( tSide, tSide );
                mBarycentric[ 0 ] = 1.0 - mBarycentric[ 1 ];
            }
            else
            {
                mBarycentric[ 1 ] = deformation_dot( deformation_cross( tFromVertex, tSecondSide ), mNormal ) / tNormalSquared;
                mBarycentric[ 2 ] = deformation_dot( deformation_cross( tSide, tFromVertex ), mNormal ) / tNormalSquared;
                mBarycentric[ 0 ] = 1.0 - mBarycentric[ 1 ] - mBarycentric[ 2 ];
            }
        }

        /// Smallest barycentric weight: negative if the intersection is outside of the facet
        double
        get_min_barycentric( std::size_t aDimension ) const
        {
            double tMin = std::fmin( mBarycentric[ 0 ], mBarycentric[ 1 ] );
            return aDimension == 2 ? tMin : std::fmin( tMin, mBarycentric[ 2 ] );
        }

        /**
         * d xi / d V_i, the derivative of the edge local coordinate with respect to the position of a facet vertex.
         */
        Deformation_Point
        get_dxi_dvertex( std::size_t aVertex ) const
        {
            return this->scaled_normal( 2.0 * mBarycentric[ aVertex ] );
        }

        /// d xi / d P0
        Deformation_Point
        get_dxi_dfirst_parent() const
        {
            return this->scaled_normal( -( 1.0 - mLocalCoordinate ) );
        }

        /// d xi / d P1
        Deformation_Point
        get_dxi_dsecond_parent() const
        {
            return this->scaled_normal( -( 1.0 + mLocalCoordinate ) );
        }

        /**
         * Says whether the derivatives above describe how the intersection with the surface moves.
         *
         * @param aDimension Spatial dimension
         * @param aTolerance Tolerance on the barycentric weights and on the edge local coordinate
         */
        Intersection_Derivative_Status
        get_derivative_status( std::size_t aDimension, double aTolerance = 1e-8 ) const
        {
            if ( not mExists )
            {
                return Intersection_Derivative_Status::EDGE_PARALLEL_TO_FACET;
            }
            double tMinBarycentric = this->get_min_barycentric( aDimension );
            if ( tMinBarycentric < -aTolerance )
            {
                return Intersection_Derivative_Status::OUTSIDE_FACET;
            }
            if ( tMinBarycentric <= aTolerance )
            {
                return Intersection_Derivative_Status::ON_FACET_BOUNDARY;
            }
            if ( std::abs( std::abs( mLocalCoordinate ) - 1.0 ) <= aTolerance )
            {
                return Intersection_Derivative_Status::ON_PARENT_NODE;
            }
            return Intersection_Derivative_Status::VALID;
        }

      private:
        Deformation_Point
        scaled_normal( double aFactor ) const
        {
            if ( not mExists )
            {
                return { 0.0, 0.0, 0.0 };
            }
            double tFactor = aFactor / mNormalDotEdge;
            return { tFactor * mNormal[ 0 ], tFactor * mNormal[ 1 ], tFactor * mNormal[ 2 ] };
        }
    };

    //------------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
