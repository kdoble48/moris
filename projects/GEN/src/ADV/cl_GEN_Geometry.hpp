/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Geometry.hpp
 *
 */

#pragma once

#include <memory>
#include "cl_Matrix.hpp"
#include "cl_GEN_Node_Manager.hpp"
#include "cl_GEN_Design.hpp"
#include "cl_MTK_Mesh_Pair.hpp"

#include "cl_Vector.hpp"    // TODO remove

// Forward declarations
namespace moris
{
    template< typename T >
    class Vector;
    namespace mtk
    {
        class Field;
        enum class Geometry_Type;
    }    // namespace mtk
}    // namespace moris

namespace moris::gen
{
    // Forward declare intersection node classes
    class Basis_Node;
    class Intersection_Node;
    class Parent_Node;

    // Geometric location, for determining where a node is relative to a specific geometry
    enum class Geometric_Region : signed char
    {
        NEGATIVE  = -1,
        INTERFACE = 0,
        POSITIVE  = 1
    };

    class Geometry : public Design
    {
      public:
        /**
         * Constructor
         */
        explicit Geometry( Design_Parameters aParameters );

        /**
         * Default destructor
         */
        ~Geometry() override = default;

        /**
         * Sets a new node manager (from the geometry engine, if it was created after this geometry).
         * Default implementation does nothing.
         *
         * @param aNodeManager Geometry engine node manager
         */
        virtual void set_node_manager( Node_Manager& aNodeManager );

        /**
         * Gets if this geometry depends on ADVs.
         *
         * @return ADV dependence
         */
        virtual bool depends_on_advs() const = 0;

        /**
         * Gets the geometric region of a node, based on this geometry.
         *
         * @param aNodeIndex Node index
         * @param aNodeCoordinates Node coordinates
         * @return Geometric region enum
         */
        virtual Geometric_Region get_geometric_region(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aNodeCoordinates ) = 0;

        /**
         * Whether this geometry can change geometric region strictly inside a background cell while every corner node
         * lies in one region, i.e. whether its derived nodes are evaluated exactly rather than interpolated from the
         * cell's nodes (MB-031). Cut-cell detection then has to sample the points where the decomposition creates
         * vertices. Default: false.
         *
         * @return If the region can change inside a cell with uniform corner regions
         */
        virtual bool can_change_region_inside_cell() const;

        /**
         * Whether the vertices that the decomposition creates in a background cell can be in another region than all corners of
         * the cell. This is also true for a minimum of interpolated fields, which cannot be evaluated at arbitrary points.
         * Default: the same as can_change_region_inside_cell().
         *
         * @return If the region can be different at derived nodes of a cell with uniform corner regions
         */
        virtual bool can_change_region_at_derived_nodes() const;

        /**
         * Gets the geometric region at an arbitrary point, as a derived node at this point would be classified.
         * Only valid if can_change_region_inside_cell() is true.
         *
         * @param aCoordinates Point coordinates
         * @return Geometric region enum
         */
        virtual Geometric_Region get_geometric_region_at_point( const Matrix< DDRMat >& aCoordinates );

        /**
         * Gets the names of the faces of this geometry that get their own side sets. Default: none.
         *
         * @return Face names
         */
        virtual Vector< std::string > get_face_names() const;

        /**
         * Gets the named face that a point on the surface of this geometry belongs to.
         *
         * @param aCoordinates Point coordinates
         * @return Position in get_face_names(), or MORIS_UINT_MAX if the point is not on a named face
         */
        virtual uint get_face_at_point( const Matrix< DDRMat >& aCoordinates );

        /**
         * Creates an intersection node based on the given information. The intersection node may or may not represent an intersection;
         * that is, its position may lie outside of the edge definition based on the given nodal coordinates. This information can be
         * requested from the created intersection node.
         *
         * @param aNodeIndex Node index of the new intersection node
         * @param aBackgroundNodes Background nodes of the element where the intersection lies
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @param aBackgroundGeometryType Geometry type of the background element
         * @param aBackgroundInterpolationOrder Interpolation order of the background element
         * @return New intersection node
         */
        virtual Intersection_Node* create_intersection_node(
                uint                     aNodeIndex,
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&       aFirstParentNode,
                const Parent_Node&       aSecondParentNode,
                mtk::Geometry_Type       aBackgroundGeometryType,
                mtk::Interpolation_Order aBackgroundInterpolationOrder ) = 0;

        /**
         * Computes the local coordinate along a parent edge of an intersection node created using this geometry.
         *
         * @param aBackgroundNodes Background nodes of the element where the intersection lies
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @return Parent edge local coordinate, between -1 and 1
         */
        virtual real compute_intersection_local_coordinate(
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&   aFirstParentNode,
                const Parent_Node&   aSecondParentNode ) = 0;

        /**
         * Gets whether the faces of this shape are known, so that the functions below can be used. Default: false.
         *
         * @return If the faces are known
         */
        virtual bool has_faces() const;

        /**
         * Gets the faces of the shape that the surface follows next to a point on it. A face that only passes through the point does
         * not count.
         *
         * @param aCoordinates Point on the surface
         * @param aLength Size of the cells
         * @return Face indices. More than one on a sharp edge.
         */
        virtual Vector< uint > get_surface_faces_at_point( const Matrix< DDRMat >& aCoordinates, real aLength );

        /**
         * Gets the gradient of a face.
         *
         * @param aFace Face index
         * @param aCoordinates Point
         * @param aStep Step of the central difference
         * @return Gradient
         */
        virtual Matrix< DDRMat > get_face_gradient( uint aFace, const Matrix< DDRMat >& aCoordinates, real aStep ) const;

        /**
         * Gets the gradients of the faces that the surface follows next to a point on it.
         *
         * @param aCoordinates Point on the surface
         * @param aLength Size of the cells
         * @return Gradient of each face
         */
        Vector< Matrix< DDRMat > > get_surface_gradients_at_point( const Matrix< DDRMat >& aCoordinates, real aLength );

        /**
         * Appends the derivatives of a face with respect to its ADVs, and the IDs of these ADVs.
         *
         * @param aFace Face index
         * @param aCoordinates Point
         * @param aSensitivities Row to append to
         * @param aIDs IDs to append to
         */
        virtual void append_face_dfield_dadvs( uint aFace, const Matrix< DDRMat >& aCoordinates, Matrix< DDRMat >& aSensitivities ) const;
        virtual void append_face_adv_ids( uint aFace, const Matrix< DDRMat >& aCoordinates, Vector< sint >& aIDs ) const;

        /**
         * Checks if the way from a point on a sharp edge to another point leaves one of the faces that meet there.
         *
         * @param aPoint Point on the surface
         * @param aOtherPoint Other point
         * @param aLength Size of the cells
         * @return If the other point is not on all faces of the sharp edge. False if the first point is not on a sharp edge.
         */
        virtual bool leaves_face_of_sharp_edge( const Basis_Node& aPoint, const Basis_Node& aOtherPoint, real aLength );

        /**
         * Gets how fast an edge that has its first end on the surface leaves it. Default: zero.
         *
         * @param aNode End on the surface
         * @param aOtherEnd Other end of the edge
         * @return Absolute slope. Zero if the surface only touches the edge, or if the edge leads to another face of the shape than the one at aNode.
         */
        virtual real get_slope_along_edge(
                const Basis_Node& aNode,
                const Basis_Node& aOtherEnd );

        /**
         * Gets an MTK field, if this geometry uses one that needs to be remapped to a new mesh
         *
         * @return Cell of MTK fields for remeshing
         */
        virtual Vector< std::shared_ptr< mtk::Field > > get_mtk_fields() = 0;

        /**
         * Imports the local ADVs required from the full owned ADV distributed vector.
         *
         * @param aOwnedADVs Full owned distributed ADV vector
         */
        virtual void import_advs( sol::Dist_Vector* aOwnedADVs ) = 0;

        /**
         * Resets all nodal information, including child nodes. This should be called when a new XTK mesh is being
         * created.
         *
         * @param aInterpolationMesh Interpolation mesh containing new nodal data
         */
        virtual void reset_nodal_data( mtk::Interpolation_Mesh* aInterpolationMesh ) = 0;

        /**
         * If intended for this field, maps the field to B-spline coefficients or stores the nodal field values in a stored field object.
         *
         * @param aMeshPair The mesh pair where the discretization information can be obtained
         * @param aOwnedADVs Pointer to the owned distributed ADVs
         * @param aSharedADVIds All owned and shared ADV IDs for this B-spline field
         * @param aADVOffsetID Offset in the owned ADV IDs for pulling ADV IDs
         */
        virtual void discretize(
                mtk::Mesh_Pair          aMeshPair,
                sol::Dist_Vector*       aOwnedADVs,
                const Vector< sint >& aSharedADVIds,
                uint                    aADVOffsetID ) = 0;

        /**
         * If intended for this field, maps the field to B-spline coefficients or stores the nodal field values in a stored field object.
         *
         * @param aMTKField Input MTK field to map based on
         * @param aOwnedADVs Pointer to the owned distributed ADVs
         * @param aSharedADVIds All owned and shared ADV IDs for this B-spline field
         * @param aADVOffsetID Offset in the owned ADV IDs for pulling ADV IDs
         */
        virtual void discretize(
                std::shared_ptr< mtk::Field > aMTKField,
                mtk::Mesh_Pair                aMeshPair,
                sol::Dist_Vector*             aOwnedADVs,
                const Vector< sint >&       aSharedADVIds,
                uint                          aADVOffsetID ) = 0;

        /**
         * Gets whether the sharp edges of this geometry have to be resolved. Its creases, smooth surfaces that contain the
         * sharp edges, are then cut into the mesh before the geometry itself.
         *
         * @return If sharp edges are resolved
         */
        virtual bool has_crisp_edges() const;

        /**
         * Gets the number of creases this geometry could have. This is the same on all processors.
         *
         * @return Number of creases
         */
        virtual uint get_num_creases();

        /**
         * Finds the creases that carry a sharp edge inside a background cell.
         *
         * @param aCorners Corner coordinates of a QUAD4 or HEX8 cell, one row per corner in exodus order
         * @param aIsIntersected If this geometry is already known to intersect the cell
         * @param aSlopeRatios For each crease found in this cell, the slope of its second face divided by the one of its first face.
         * Other entries are not changed.
         * @return If the surface of this geometry passes through the cell. This finds edges and corners that only reach into
         * a cell between its vertices.
         */
        virtual bool find_creases(
                const Matrix< DDRMat >& aCorners,
                bool                    aIsIntersected,
                Vector< real >&         aSlopeRatios );

        /**
         * Creates a geometry whose interface is one of the creases.
         *
         * @param aCreaseIndex Crease index
         * @param aSlopeRatio Slope of the second face divided by the one of the first face
         * @param aTolerance Distance from the crease below which a node is on it
         * @param aNodeManager Node manager
         * @return Crease geometry
         */
        virtual std::shared_ptr< Geometry > create_crease_geometry(
                uint          aCreaseIndex,
                real          aSlopeRatio,
                real          aTolerance,
                Node_Manager& aNodeManager );

        /**
         * Sets the position of this geometry in the geometry engine. The node hierarchy decomposes the geometries in
         * this order, so a geometry with a lower index is decomposed before the intersection nodes of a higher one.
         *
         * @param aIndex Index of this geometry in the geometry engine
         */
        void
        set_decomposition_index( uint aIndex )
        {
            mDecompositionIndex = aIndex;
        }

        /**
         * Gets the position of this geometry in the geometry engine (MORIS_UINT_MAX if it was not set).
         *
         * @return Index of this geometry in the geometry engine
         */
        uint
        get_decomposition_index() const
        {
            return mDecompositionIndex;
        }

        /**
         * Starts the diagnostic log of this geometry's field evaluations if it was requested (level sets:
         * log_field_evaluations). Called by the geometry engine once the geometry index is known.
         *
         * @param aGeometryIndex Index of this geometry in the geometry engine
         */
        virtual void
        start_field_evaluation_log( uint aGeometryIndex )
        {
        }

      private:
        uint mDecompositionIndex = MORIS_UINT_MAX;
    };
}    // namespace moris::gen
