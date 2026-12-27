/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_SDF_Object.hpp
 *
 */

#pragma once

#include <cl_SDF_Facet_Vertex.hpp>
#include <memory>
#include <string>

#include "moris_typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_SDF_Triangle.hpp"
#include "cl_SDF_Line.hpp"
#include "cl_SDF_BVH.hpp"

namespace moris::sdf
{
    //-------------------------------------------------------------------------------

    /**
     * Summary of what was found, and what was cleaned up, while importing an object file.
     * The counts describe the file; none of them prevents the object from being used.
     */
    struct Object_Import_Report
    {
        uint mNumMergedVertices    = 0;        // vertices removed because they coincide with an earlier one
        uint mNumDegenerateFacets  = 0;        // facets dropped because they have no area (3D) or length (2D)
        uint mNumOpenEdges         = 0;        // edges (3D) or vertices (2D) that belong to only one facet
        uint mNumNonManifoldEdges  = 0;        // edges (3D) or vertices (2D) that belong to more than two facets
        uint mNumInconsistentEdges = 0;        // edges (3D) or vertices (2D) whose two facets have opposite orientations
        bool mIsInverted           = false;    // closed and consistent surface, but the normals point inwards

        /**
         * @return Whether the facets enclose a volume without gaps or branches, all oriented the same way
         */
        bool
        is_watertight() const
        {
            return mNumOpenEdges == 0 and mNumNonManifoldEdges == 0 and mNumInconsistentEdges == 0;
        }
    };

    //-------------------------------------------------------------------------------
    class Object
    {
        const real                         mMeshHighPass = 1e-9;
        Vector< std::shared_ptr< Facet > > mFacets;

        uint mDimension;
        uint mNumberOfFacets;

        Object_Import_Report mImportReport;

        // names of the groups in the file, and the group of every facet (MORIS_UINT_MAX without a group)
        Vector< std::string > mGroupNames;
        Vector< uint >        mFacetGroups;

        /**
         * Raw content of an object file: points, and polygons (3D) or line segments (2D) that connect them
         */
        struct File_Data
        {
            uint                     mDimension = 0;
            Vector< real >           mCoordinates;            // all coordinates of point 0, then point 1, ...
            Vector< Vector< uint > > mPolygons;               // zero-based point indices
            Vector< std::string >    mGroupNames;             // in the order of their first use
            Vector< uint >           mPolygonGroups;          // group of every polygon, empty if there are no groups
            real                     mWeldTolerance = 0.0;    // distance below which points are merged

            uint
            get_num_points() const
            {
                return mDimension == 0 ? 0 : mCoordinates.size() / mDimension;
            }
        };

        //-------------------------------------------------------------------------------

      public:
        //-------------------------------------------------------------------------------

        /**
         * Reads a surface from a file. Supported formats are
         *  - .obj, 3D: faces with any number of corners, written as v, v/vt, v//vn or v/vt/vn, with positive or
         *    negative (relative) indices. Polygons are triangulated.
         *  - .obj, 2D: two coordinates per vertex and two vertices per face, i.e. line segments
         *    Named groups (lines that start with g) are kept, see get_group_names().
         *  - .stl, ASCII or binary (detected from the content)
         * Coincident vertices are merged and facets without area are dropped. A warning is logged if the
         * surface has gaps, branches, or inconsistent orientations, see get_import_report().
         *
         * @param aFilePath Path to the file
         * @param aOffsets Added to the coordinates, after scaling
         * @param aScale Factor for each coordinate direction
         */
        Object( const std::string&    aFilePath,
                const Vector< real >& aOffsets = { 0, 0, 0 },
                const Vector< real >& aScale   = { 1.0, 1.0, 1.0 } );

        //-------------------------------------------------------------------------------

        /**
         * Performs a coordinate rotation of the object's facets and vertices
         * NOTE: This action itself cannot be undone without using reset_object_coordinates, which will also remove any applied scaling or translation.
         *
         * @param aRotationMatrix the direction cosine matrix defining the rotation
         */
        void
        rotate( const Matrix< DDRMat >& aRotationMatrix );

        //-------------------------------------------------------------------------------

        /**
         * Scales all the coordinates of the object.
         * NOTE: This action can be undone by calling scale_object( aScaling^-1 )
         *
         * @param aScaling factor to scale in each coordinate direction
         */
        void
        scale( const Vector< real >& aScaling );

        //-------------------------------------------------------------------------------

        /**
         * Moves the object's spatial position.
         * NOTE: This action can be undone by calling translate_object( -aShift )
         *
         * @param aShift shift in each coordinate direction that is added to the objects coordinates.
         */
        void
        shift( const Vector< real >& aShift );

        //-------------------------------------------------------------------------------

        /**
         * Resets the object back to its attitude when it was constructed,
         * removing any rotation, scaling, or translation that was applied
         *
         */
        void
        reset_coordinates();

        //-------------------------------------------------------------------------------

        Facet&
        get_facet( uint aFacetIndex )
        {
            MORIS_ASSERT( aFacetIndex >= 0, "SDF_Object: get_facet - aFacetIndex needs to be >= 0. Provided index: %u", aFacetIndex );
            return *mFacets( aFacetIndex );
        }

        //-------------------------------------------------------------------------------

        uint
        get_num_facets()
        {
            return mNumberOfFacets;
        }

        //-------------------------------------------------------------------------------

        uint
        get_dimension() const
        {
            return mDimension;
        }

        //-------------------------------------------------------------------------------

        /**
         * @return What was found and cleaned up while reading the file
         */
        const Object_Import_Report&
        get_import_report() const
        {
            return mImportReport;
        }

        //-------------------------------------------------------------------------------

        /**
         * @return Names of the groups of facets in the file, for example the faces of a CAD part. Empty if there are none.
         * Words of a name are joined with underscores.
         */
        const Vector< std::string >&
        get_group_names() const
        {
            return mGroupNames;
        }

        //-------------------------------------------------------------------------------

        /**
         * @param aFacetIndex Facet index
         * @return Position in get_group_names(), or MORIS_UINT_MAX if the facet is not in a named group
         */
        uint
        get_facet_group( uint aFacetIndex ) const
        {
            return mFacetGroups.size() == 0 ? MORIS_UINT_MAX : mFacetGroups( aFacetIndex );
        }

        //-------------------------------------------------------------------------------

        /**
         * Computes the signed distance from a point to this object, by checking every facet. Only for 3D objects.
         *
         * @param aPoint Global coordinates
         * @return Distance, negative inside of the object
         */
        real
        compute_signed_distance( const Matrix< DDRMat >& aPoint );

        /**
         * Computes the distance between a point and the closest facet of some groups, without a sign. Only for 3D objects.
         *
         * @param aPoint Point with 3 coordinates
         * @param aGroups Positions of the groups in get_group_names()
         * @return Distance
         */
        real
        compute_distance_to_groups(
                const Matrix< DDRMat >& aPoint,
                const Vector< uint >&   aGroups ) const;

        //-------------------------------------------------------------------------------

        real
        get_facet_min_coord(
                uint aFacetIndex,
                uint aAxis );

        //-------------------------------------------------------------------------------

        real
        get_facet_max_coord(
                uint aFacetIndex,
                uint aAxis );

        //-------------------------------------------------------------------------------
        // Search tree
        //-------------------------------------------------------------------------------

      private:
        // search tree over the facets, built on first use by get_bvh() in fn_SDF_Raycast and dropped when the facets move
        std::shared_ptr< BVH > mBVH;

      public:
        //-------------------------------------------------------------------------------

        /**
         * Search tree over the facets, or nullptr if it has not been built or the facets have moved since.
         * Use sdf::get_bvh( aObject ) to get a tree that is up to date.
         */
        const std::shared_ptr< BVH >&
        get_bvh_pointer() const
        {
            return mBVH;
        }

        //-------------------------------------------------------------------------------

        void
        set_bvh_pointer( const std::shared_ptr< BVH >& aBVH )
        {
            mBVH = aBVH;
        }

        //-------------------------------------------------------------------------------

        /**
         * Must be called by anything that moves facet vertices without going through rotate(), scale(), shift() or reset_coordinates()
         */
        void
        invalidate_bvh()
        {
            mBVH.reset();
        }

        //-------------------------------------------------------------------------------
        // MTK
        //-------------------------------------------------------------------------------

        Matrix< IndexMat >
        get_nodes_connected_to_element_loc_inds( moris_index aElementIndex ) const;

        //-------------------------------------------------------------------------------

      private:
        //-------------------------------------------------------------------------------

        /**
         * Reads the points and polygons of an .obj file
         */
        File_Data
        read_obj_file(
                const std::string& aFilePath,
                const std::string& aContent ) const;

        //-------------------------------------------------------------------------------

        /**
         * Reads the points and triangles of an ASCII .stl file
         */
        File_Data
        read_ascii_stl_file(
                const std::string& aFilePath,
                const std::string& aContent ) const;

        //-------------------------------------------------------------------------------

        /**
         * Reads the points and triangles of a binary .stl file
         */
        File_Data
        read_binary_stl_file(
                const std::string& aFilePath,
                const std::string& aContent ) const;

        //-------------------------------------------------------------------------------

        /**
         * Merges coincident points, triangulates polygons, and creates the vertices and facets
         */
        void
        create_facets(
                const std::string&    aFilePath,
                const File_Data&      aData,
                const Vector< real >& aOffsets,
                const Vector< real >& aScale );

        //-------------------------------------------------------------------------------

        /**
         * Counts open, non-manifold and inconsistently oriented edges, and logs a warning if there are any
         *
         * @param aConnectivity Vertex indices of the facets, including those which were dropped for having no area
         */
        void
        check_surface(
                const std::string&              aFilePath,
                const Vector< Vector< uint > >& aConnectivity );

        //-------------------------------------------------------------------------------

        /**
         * Computes the distance between a point and a facet if it can be below a given distance.
         *
         * @return Distance, or MORIS_REAL_MAX if the bounding box of the facet is already further away
         */
        real
        compute_closer_distance(
                Facet&                  aFacet,
                const Matrix< DDRMat >& aPoint,
                real                    aDistance ) const;

        //-------------------------------------------------------------------------------
    };
    //-------------------------------------------------------------------------------
}    // namespace moris::sdf
