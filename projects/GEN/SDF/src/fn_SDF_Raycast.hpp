/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_Raycaster.cpp
 *
 */

#pragma once

#include <fstream>

#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"
#include "SDF_Tools.hpp"

#include "cl_SDF_BVH.hpp"
#include "cl_SDF_Object.hpp"

namespace moris::sdf
{
    /**
     * Enum for raycast result
     */
    enum Object_Region
    {
        OUTSIDE,
        INSIDE,
        UNSURE
    };

    /**
     * Returns the search tree over the facets of the object, and builds it if the object has none or has moved.
     * Building is not thread safe: call this once before querying the same object from several threads.
     * The queries themselves do not modify the object or the tree.
     *
     * @param aObject collection of facets
     */
    const BVH&
    get_bvh( Object& aObject );

    //-------------------------------------------------------------------------------

    /**
     * Determines if aPoint is inside or outside of the object. Uses the search tree of the object.
     * The object is not modified, the result is deterministic and the function always returns: see BVH::get_region().
     *
     * @param aObject closed collection of facets. Surfaces with gaps are handled through the winding number
     * @param aPoint coordinate point to check
     * @return INSIDE or OUTSIDE, or UNSURE if and only if the point lies on a facet (within BVH::get_surface_tolerance())
     */
    Object_Region
    raycast_point(
            Object&                 aObject,
            const Matrix< DDRMat >& aPoint );

    //-------------------------------------------------------------------------------

    /**
     * Finds the thinnest wall or gap that a line passes through completely: two crossings, one after the other, with facets
     * that face away from each other or towards each other.
     *
     * @param aObject closed collection of facets
     * @param aStart start of the line
     * @param aEnd end of the line
     * @return Distance between the two crossings along the line, or MORIS_REAL_MAX if there is no such wall or gap
     */
    real
    find_thinnest_feature(
            Object&                 aObject,
            const Matrix< DDRMat >& aStart,
            const Matrix< DDRMat >& aEnd );

    //-------------------------------------------------------------------------------

    /**
     * Legacy version of raycast_point(): tests every facet, casts along the coordinate axes and rotates the whole
     * object by random angles until a cast succeeds, which may take arbitrarily long. Kept as reference for tests.
     */
    Object_Region
    raycast_point_legacy(
            Object&                 aObject,
            const Matrix< DDRMat >& aPoint );

    //-------------------------------------------------------------------------------

    /**
     * Intersects the ray aOrigin + t * aDirection, t >= 0, with the facets of the object in global coordinates.
     * The direction does not need to be a coordinate axis and the object is not modified.
     *
     * @param aObject collection of facets
     * @param aOrigin origin of the ray
     * @param aDirection direction of the ray, does not need to be normalized
     * @param aKeepDuplicates A ray that touches the surface at an edge or vertex without passing through it gives no hit
     *        or two hits at the same location. If true, both are returned, so that the number of hits up to any point
     *        is odd exactly if that point is on the other side of the surface than the origin. Use this to decide
     *        whether a segment is cut. If false, hits at the same location are merged into one.
     * @return ray parameters t of all intersections, sorted in ascending order.
     *         With aDirection = second point - first point, t = 0 is the first and t = 1 the second point
     */
    Vector< real >
    compute_ray_facet_intersections(
            Object&                 aObject,
            const Matrix< DDRMat >& aOrigin,
            const Matrix< DDRMat >& aDirection,
            bool                    aKeepDuplicates = false );

    //-------------------------------------------------------------------------------

    /**
     * Casts in the positive aAxis direction and returns the aAxis coordinate of every location where the ray hits a facet.
     * Uses the search tree of the object.
     *
     * @param aObject collection of facets to cast on to
     * @param aPoint origin of the ray
     * @param aAxis direction in which the ray is cast
     * @return intersection coordinate locations, sorted in ascending order
     */
    Vector< real >
    compute_distance_to_facets(
            Object&           aObject,
            Matrix< DDRMat >& aPoint,
            uint              aAxis );

    //-------------------------------------------------------------------------------

    /**
     * Legacy version of compute_distance_to_facets(): tests every facet. Kept as reference for tests.
     * Note that in 2D it may also return locations slightly behind aPoint.
     */
    Vector< real >
    compute_distance_to_facets_legacy(
            Object&           aObject,
            Matrix< DDRMat >& aPoint,
            uint              aAxis );

    //-------------------------------------------------------------------------------

    /**
     * Performs a raycast in the aAxis direction and determines whether the point is inside or outside.
     * Can be used for 2D or 3D geometries
     *
     * @param aObject water tight collection of facets to cast on to
     * @param aFacetMinCoords minimum bounding coordinates of aObject
     * @param aFacetMaxCoords maximum bounding coordinates of aObject
     * @param aPoint Point in space that lies within the bounding plane of the candidate triangles
     * @param aAxis direction in which the ray is cast
     * @return whether the point is inside aObject or not. 0 = outside, 1 = inside, 2 = unsure
     */
    Object_Region
    voxelize(
            Object&           aObject,
            Matrix< DDRMat >& aPoint,
            uint              aAxis );

    //-------------------------------------------------------------------------------

    /**
     * @brief Takes a point in 3D space and determines which triangles
     * in the positive and negative x direction the point could possibly intersect.
     * These triangles are returned. Helps speed up the raycast by avoiding checking intersections with unrelated facets.
     *
     * @param aObject water tight collection of facets to cast on to
     * @param aFacetMinCoords minimum bounding coordinates of aObject
     * @param aFacetMaxCoords maximum bounding coordinates of aObject
     * @param aPoint Point in space that lies within the bounding plane of the candidate triangles
     * @param aAxis direction in which the ray is cast
     * @return facet indices which could be intersected by the ray
     */
    Vector< uint >
    preselect_triangles(
            Object&           aObject,
            Matrix< DDRMat >& aPoint,
            uint              aAxis );

    //-------------------------------------------------------------------------------

    /**
     *
     *
     * @param aObject water tight collection of facets to cast on to
     * @param aFacetMinCoords minimum bounding coordinates of aObject
     * @param aFacetMaxCoords maximum bounding coordinates of aObject
     * @param aPoint Point in space that lies within the bounding plane of the candidate triangles
     * @param aAxis direction in which the ray is cast
     * @param aIntersectedFacets return variable, facets which are for sure intersected by the ray
     * @param aCandidateFacets return variable, facets which aPoint lies in the bounding box of, and intersection coordinates need to be computed to determine intersection
     * @return true if the preselection did not find any facets whose vertex would be hit by cast, false otherwise
     */
    bool
    preselect_lines(
            Object&                 aObject,
            const Matrix< DDRMat >& aPoint,
            uint                    aAxis,
            Vector< uint >&    aIntersectedFacets,
            Vector< Facet* >&  aCandidateFacets );

    //-------------------------------------------------------------------------------

    /**
     * checks if the cast point will cast a ray that will actually intersect aCandidateFacets. If so, the facet is added to the return
     *
     * @param aCandidateFacets indices of facets which to determine intersection
     * @param aObject water tight collection of facets to cast on to
     * @param aPoint spatial location of the origin of the ray
     * @param aAxis coordinate axis in which to cast from
     * @return pointers to which facets are intersected
     */
    Vector< Facet* >
    intersect_triangles(
            Vector< uint >& aCandidateFacets,
            Object&              aObject,
            Matrix< DDRMat >&    aPoint,
            uint                 aAxis );

    //-------------------------------------------------------------------------------

    /**
     * Takes all of potential facets (in aIntersectedFacets) and computes the coordinate axis intersection location
     * with the ray originating from aPoint
     *
     * @param aIntersectedFacets facets which are for sure intersected by the ray, but the intersection coordinate is not known
     * @param aPoint spatial location of the origin of the ray
     * @param aAxis coordinate axis to shoot ray in. 0 = x, 1 = y, 2 = z
     * @return matrix of intersection coordinate locations
     */
    Vector< real >
    intersect_ray_with_facets(
            Vector< Facet* >&  aIntersectedFacets,
            const Matrix< DDRMat >& aPoint,
            uint                    aAxis );

    //-------------------------------------------------------------------------------

    /**
     * determines if aPoint is within the closed collection of triangles
     * NOTE: Only to be used with 3D raycasts
     *
     * @param aIntersectionCoords locations where the ray intersects the facets
     * @param aPoint spatial location of the origin of the ray
     * @param aAxis coordinate axis in which the ray was cast from
     * @return whether the point is inside the object or not. 0 = outside, 1 = inside, 2 = unsure
     */
    Object_Region
    check_if_node_is_inside_triangles(
            Vector< real >& aIntersectionCoords,
            Matrix< DDRMat >&    aPoint,
            uint                 aAxis );

    //-------------------------------------------------------------------------------

    /**
     * determines if aPoint is within the closed collection of lines.
     * NOTE: Only to be used with 2D raycasts
     * NOTE: aIntersectionCoords and aCandidateFacets contain mutually exclusive lists of facets.
     *
     * @param aIntersectionCoords locations where the ray intersects the facets
     * @param aCandidateFacets facets which are for sure intersected by the ray
     * @param aPoint spatial location of the origin of the ray
     * @param aAxis coordinate axis in which the ray was cast from
     * @return whether the point is inside the object or not. 0 = outside, 1 = inside, 2 = unsure
     */
    Object_Region
    check_if_node_is_inside_lines(
            const Vector< real >& aIntersectionCoords,
            const Vector< uint >& aCandidateFacets,
            const Matrix< DDRMat >&    aPoint,
            uint                       aAxis );

    //-------------------------------------------------------------------------------

    /**
     * Generates a random rotation angle (and axis in 3D) and builds a rotation matrix.
     * Rotates both aObject and aPoint to raycast in another random direction in the event the node is unsure.
     *
     * @param aObject the object to rotate
     * @param aPoint the cast point to rotate
     */
    void
    random_rotation(
            Object&           aObject,
            Matrix< DDRMat >& aPoint );

    //-------------------------------------------------------------------------------

}    // namespace moris::sdf
