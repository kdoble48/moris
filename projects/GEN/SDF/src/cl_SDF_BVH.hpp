/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_BVH.hpp
 *
 */

#pragma once

#include <vector>

#include "moris_typedefs.hpp"

namespace moris::sdf
{
    //-------------------------------------------------------------------------------

    /**
     * Result of an inside/outside query on a BVH
     */
    enum class BVH_Region
    {
        OUTSIDE,
        INSIDE,
        ON_SURFACE
    };

    //-------------------------------------------------------------------------------

    /**
     * How an inside/outside query was resolved. Used for diagnostics and tests.
     */
    enum class BVH_Resolution
    {
        AXIS_CAST,         // a cast along a coordinate axis crossed the surface an even number of times
        OBLIQUE_CAST,      // the coordinate axes were inconsistent, a cast along a fixed oblique direction was consistent
        WINDING_NUMBER,    // no cast was consistent (open or leaky surface), the winding number decided
        ON_SURFACE         // the point lies on a facet
    };

    //-------------------------------------------------------------------------------

    /**
     * A single crossing of a line with a facet
     */
    struct BVH_Hit
    {
        real mParameter;    // line parameter t of the crossing, the crossing is at origin + t * direction
        uint mFacet;        // index of the facet that is crossed, as given at construction
    };

    //-------------------------------------------------------------------------------

    /**
     * Bounding volume hierarchy over the facets of a surface mesh: triangles in 3D, line segments in 2D.
     *
     * The hierarchy owns a copy of the facet coordinates. It is therefore independent of the object it was built from,
     * all queries are const, and they can be called from several threads at once.
     *
     * Deliberately free of MORIS containers and linear algebra so that it can be compiled and tested on its own.
     *
     * Crossings are counted in a watertight way: a line that passes exactly through an edge or a vertex that is shared
     * by several facets is treated as if it was moved by an infinitesimal amount off that edge or vertex.
     * Shared edges and vertices are evaluated identically for all facets that share them, so for a closed surface
     * no crossing is lost or counted twice, and no retry with another direction is needed.
     */
    class BVH
    {
      public:
        //-------------------------------------------------------------------------------

        /**
         * Builds the hierarchy.
         *
         * @param aDimension spatial dimension, 2 (line facets) or 3 (triangle facets)
         * @param aFacetCoordinates coordinates of all facets. Coordinate d of vertex v of facet f is stored at
         *        ( f * aDimension + v ) * aDimension + d. Vertices shared by facets must have identical coordinates.
         * @param aMaxLeafSize maximum number of facets in a leaf
         */
        BVH(
                uint                       aDimension,
                const std::vector< real >& aFacetCoordinates,
                uint                       aMaxLeafSize = 4 );

        //-------------------------------------------------------------------------------

        uint
        get_dimension() const
        {
            return mDimension;
        }

        //-------------------------------------------------------------------------------

        uint
        get_num_facets() const
        {
            return mNumFacets;
        }

        //-------------------------------------------------------------------------------

        uint
        get_num_nodes() const
        {
            return mNodes.size();
        }

        //-------------------------------------------------------------------------------

        /**
         * Length of the diagonal of the bounding box of all facets
         */
        real
        get_diagonal() const
        {
            return mDiagonal;
        }

        //-------------------------------------------------------------------------------

        /**
         * Distance below which a point counts as lying on a facet
         */
        real
        get_surface_tolerance() const
        {
            return mSurfaceTolerance;
        }

        //-------------------------------------------------------------------------------

        void
        set_surface_tolerance( real aSurfaceTolerance )
        {
            mSurfaceTolerance = aSurfaceTolerance;
        }

        //-------------------------------------------------------------------------------

        /**
         * Finds all crossings of the line aOrigin + t * aDirection, aMinParameter <= t <= aMaxParameter, with the facets.
         * The facets and the line are used in global coordinates. Nothing is modified.
         *
         * @param aOrigin origin of the line, aDimension entries
         * @param aDirection direction of the line, aDimension entries. Does not need to be normalized
         * @param aMinParameter lower bound of the line parameter, may be -infinity
         * @param aMaxParameter upper bound of the line parameter, may be +infinity
         * @param aHits return variable, crossings sorted by line parameter. A line that touches the surface
         *        without passing through it yields either no hit or two hits with the same parameter
         */
        void
        intersect_line(
                const real*             aOrigin,
                const real*             aDirection,
                real                    aMinParameter,
                real                    aMaxParameter,
                std::vector< BVH_Hit >& aHits ) const;

        //-------------------------------------------------------------------------------

        /**
         * Same result as intersect_line(), but tests every facet without using the hierarchy.
         * Reference for tests and benchmarks.
         */
        void
        intersect_line_all_facets(
                const real*             aOrigin,
                const real*             aDirection,
                real                    aMinParameter,
                real                    aMaxParameter,
                std::vector< BVH_Hit >& aHits ) const;

        //-------------------------------------------------------------------------------

        /**
         * Determines if a point is inside or outside the surface.
         *
         * First checks if the point lies on a facet.
         * Then casts a line along each coordinate axis in turn and counts the crossings on both sides of the point.
         * For a closed surface the total is even and the first cast decides.
         * If the total is odd the surface is not closed along that line and the next direction is tried:
         * first the remaining coordinate axes, then a fixed list of oblique directions.
         * If no direction is consistent the winding number decides. The procedure is deterministic and always terminates.
         *
         * @param aPoint point to check, aDimension entries
         * @param aResolution optional return variable, how the query was resolved
         * @return region the point lies in
         */
        BVH_Region
        get_region(
                const real*     aPoint,
                BVH_Resolution* aResolution = nullptr ) const;

        //-------------------------------------------------------------------------------

        /**
         * Checks if a point lies on a facet, within the surface tolerance.
         *
         * @param aPoint point to check, aDimension entries
         */
        bool
        is_on_surface( const real* aPoint ) const;

        //-------------------------------------------------------------------------------

        /**
         * Finds all facets that a point lies on, within the surface tolerance.
         *
         * @param aPoint point to check, aDimension entries
         * @return facet indices in ascending order
         */
        std::vector< uint >
        find_facets_at_point( const real* aPoint ) const;

        //-------------------------------------------------------------------------------

        /**
         * Finds the facet that is closest to a point. Of facets at the same distance, the one with the lowest index.
         *
         * @param aPoint point to check, aDimension entries
         * @param aDistance optional return variable, distance to this facet
         * @return facet index, MORIS_UINT_MAX if there are no facets
         */
        uint
        find_closest_facet(
                const real* aPoint,
                real*       aDistance = nullptr ) const;

        //-------------------------------------------------------------------------------

        /**
         * Computes the generalized winding number of the surface around a point: the signed number of times
         * the surface wraps around the point. For a closed surface with outward normals this is 1 inside and 0 outside.
         * For a surface with gaps it varies smoothly, and | w | > 0.5 is a robust inside test.
         *
         * This is a direct sum over all facets and does not use the hierarchy.
         *
         * @param aPoint point to check, aDimension entries
         * @return winding number
         */
        real
        compute_winding_number( const real* aPoint ) const;

        //-------------------------------------------------------------------------------

      private:
        //-------------------------------------------------------------------------------

        /**
         * Passes each facet that a point lies on to a function, until the function returns true.
         *
         * @return if the function returned true
         */
        template< typename Function >
        bool
        visit_facets_at_point(
                const real* aPoint,
                Function    aFunction ) const;

        //-------------------------------------------------------------------------------

        struct Node
        {
            real mMin[ 3 ];
            real mMax[ 3 ];
            uint mFirst;    // leaf: position of first facet in mFacetOrder. Interior: index of second child, first child is next node
            uint mCount;    // leaf: number of facets. Interior: 0
        };

        // Line data that is the same for every facet
        struct Line
        {
            const real* mOrigin;
            const real* mDirection;
            real        mMin;
            real        mMax;

            // 3D: axis permutation and shear that maps the direction on to the third axis
            uint mKx;
            uint mKy;
            uint mKz;
            real mSx;
            real mSy;
            real mSz;

            // 2D: inverse of the squared length of the direction
            real mInverseLengthSquared;
        };

        uint mDimension;
        uint mNumFacets;

        // facet soup, see constructor
        std::vector< real > mCoordinates;

        // facet indices, ordered such that each leaf owns a contiguous range
        std::vector< uint > mFacetOrder;

        std::vector< Node > mNodes;

        real mDiagonal         = 0.0;
        real mSurfaceTolerance = 0.0;

        //-------------------------------------------------------------------------------

        const real*
        get_vertex( uint aFacet, uint aVertex ) const
        {
            return &mCoordinates[ ( aFacet * mDimension + aVertex ) * mDimension ];
        }

        //-------------------------------------------------------------------------------

        void
        build( uint aMaxLeafSize );

        //-------------------------------------------------------------------------------

        /**
         * Creates the node for a range of mFacetOrder and, recursively, its children.
         * The first child of a node directly follows it.
         *
         * @param aFacetBounds per facet: minimum ( 3 entries ), maximum ( 3 entries ) and center ( 3 entries )
         * @return index of the created node
         */
        uint
        build_node(
                const std::vector< real >& aFacetBounds,
                uint                       aFirst,
                uint                       aCount,
                uint                       aMaxLeafSize,
                real                       aPadding );

        //-------------------------------------------------------------------------------

        Line
        setup_line(
                const real* aOrigin,
                const real* aDirection,
                real        aMinParameter,
                real        aMaxParameter ) const;

        //-------------------------------------------------------------------------------

        bool
        line_hits_node(
                const Line& aLine,
                const Node& aNode ) const;

        //-------------------------------------------------------------------------------

        /**
         * @return true if the line crosses the facet, aParameter is the line parameter of the crossing
         */
        bool
        intersect_facet(
                const Line& aLine,
                uint        aFacet,
                real&       aParameter ) const;

        //-------------------------------------------------------------------------------

        /**
         * Squared distance between a point and a facet
         */
        real
        compute_squared_distance_to_facet(
                const real* aPoint,
                uint        aFacet ) const;

        //-------------------------------------------------------------------------------

        /**
         * Casts a full line through a point and counts the crossings on each side.
         *
         * @return false if a crossing is at the point itself
         */
        bool
        count_crossings(
                const real*             aPoint,
                const real*             aDirection,
                std::vector< BVH_Hit >& aHits,
                uint&                   aNumAhead,
                uint&                   aNumBehind ) const;

        //-------------------------------------------------------------------------------
    };

    //-------------------------------------------------------------------------------
}    // namespace moris::sdf
