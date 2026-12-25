/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Surface_Mesh_Geometry.hpp
 *
 */

#pragma once

#include "fn_SDF_Raycast.hpp"

#include "cl_GEN_Design_Field.hpp"
#include "cl_GEN_Geometry.hpp"
#include "cl_GEN_Surface_Mesh_Crease_Field.hpp"
#include "GEN_Data_Types.hpp"

namespace moris::gen
{
    /**
     * This is a struct used to simplify \ref moris::gen::Surface_Mesh_Geometry constructors. It contains all field and level-set parameters.
     */
    struct Surface_Mesh_Parameters : public Field_Parameters
            , public Design_Parameters
    {
        Vector< real > mOffsets;
        Vector< real > mScale;
        std::string    mFilePath;
        bool           mCrispEdges;        // Resolve sharp edges of the surface mesh
        real           mCrispEdgeAngle;    // Smallest angle between the normals of two facets at a sharp edge, in degrees

        /**
         * Constructor with a given parameter list
         *
         * @param aParameterList Parameter list with level set geometry parameters
         */
        explicit Surface_Mesh_Parameters( const Parameter_List& aParameterList = prm::create_surface_mesh_geometry_parameter_list() );
    };

    class Surface_Mesh_Geometry : public Geometry
            , public sdf::Object
    {
      private:
        Surface_Mesh_Parameters mParameters;
        std::string             mName;
        Node_Manager*           mNodeManager = nullptr;

        // Chains of connected sharp edges, each between the same two smooth faces
        Vector< Vector< Sharp_Edge > > mCreases;

      public:
        /**
         * Constructor taking in a field pointer and a set of parameters.
         *
         * @param aField Field for computing nodal values
         * @param aParameters Field parameters
         */
        Surface_Mesh_Geometry( const Surface_Mesh_Parameters& aParameters = Surface_Mesh_Parameters() );

        /**
         * Sets a new node manager, which is needed to recognize nodes on this surface.
         *
         * @param aNodeManager Geometry engine node manager
         */
        void set_node_manager( Node_Manager& aNodeManager ) override;

        /**
         * Gets the geometric region of a node, based on this geometry.
         *
         * @param aNodeIndex Node index
         * @param aNodeCoordinates Node coordinates
         * @return Geometric region enum
         */
        Geometric_Region get_geometric_region(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aNodeCoordinates ) override;

        /**
         * With crisp edges, the cells that only a sharp edge reaches into have to be found as well.
         *
         * @return If this geometry has crisp edges
         */
        bool can_change_region_inside_cell() const override;

        /**
         * Gets the region of a point that is not a node.
         *
         * @param aCoordinates Point coordinates
         * @return Geometric region
         */
        Geometric_Region get_geometric_region_at_point( const Matrix< DDRMat >& aCoordinates ) override;

        /**
         * Gets whether the sharp edges of this geometry have to be resolved.
         *
         * @return If sharp edges are resolved
         */
        bool has_crisp_edges() const override;

        /**
         * Gets the number of creases this geometry could have.
         *
         * @return Number of creases
         */
        uint get_num_creases() override;

        /**
         * Finds the creases that carry a sharp edge inside a background cell.
         *
         * @param aCorners Corner coordinates of a QUAD4 or HEX8 cell, one row per corner in exodus order
         * @param aIsIntersected If this geometry is already known to intersect the cell
         * @param aIsNeeded For each crease, set to true if it is found in this cell. Other entries are not changed.
         * @return If the surface of this geometry passes through the cell
         */
        bool find_creases(
                const Matrix< DDRMat >& aCorners,
                bool                    aIsIntersected,
                Vector< bool >&         aIsNeeded ) override;

        /**
         * Creates a geometry whose interface is one of the creases.
         *
         * @param aCreaseIndex Crease index
         * @param aTolerance Distance from the crease below which a node is on it
         * @param aNodeManager Node manager
         * @return Crease geometry
         */
        std::shared_ptr< Geometry > create_crease_geometry(
                uint          aCreaseIndex,
                real          aTolerance,
                Node_Manager& aNodeManager ) override;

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
        Intersection_Node* create_intersection_node(
                uint                              aNodeIndex,
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&                aFirstParentNode,
                const Parent_Node&                aSecondParentNode,
                mtk::Geometry_Type                aBackgroundGeometryType,
                mtk::Interpolation_Order          aBackgroundInterpolationOrder ) override;

        /**
         * Computes the local coordinate along a parent edge of an intersection node created using this geometry.
         *
         * @param aBackgroundNodes Background nodes of the element where the intersection lies
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @return Parent edge local coordinate, between -1 and 1
         */
        real compute_intersection_local_coordinate(
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&                aFirstParentNode,
                const Parent_Node&                aSecondParentNode ) override;

        /**
         *
         * Whether or not the surface mesh has ADVs
         *
         */
        bool
        depends_on_advs() const override
        {
            // BRENDAN TODO
            return false;
        }

        /**
         * Gets an MTK field, if this geometry uses one that needs to be remapped to a new mesh
         *
         * @return MTK field
         */
        Vector< std::shared_ptr< mtk::Field > > get_mtk_fields() override;

        /**
         * Imports the local ADVs required from the full owned ADV distributed vector.
         *
         * @param aOwnedADVs Full owned distributed ADV vector
         */
        void import_advs( sol::Dist_Vector* aOwnedADVs ) override;

        std::string
        get_name() override
        {
            return mName;
        }

        /**
         * Resets all nodal information, including child nodes. This should be called when a new XTK mesh is being
         * created.
         *
         * @param aInterpolationMesh Interpolation mesh containing new nodal data
         */
        void reset_nodal_data( mtk::Interpolation_Mesh* aInterpolationMesh ) override;

        /**
         * If intended for this field, maps the field to B-spline coefficients or stores the nodal field values in a stored field object.
         *
         * @param aMeshPair The mesh pair where the discretization information can be obtained
         * @param aOwnedADVs Pointer to the owned distributed ADVs
         * @param aSharedADVIds All owned and shared ADV IDs for this B-spline field
         * @param aADVOffsetID Offset in the owned ADV IDs for pulling ADV IDs
         */
        void discretize(
                mtk::Mesh_Pair        aMeshPair,
                sol::Dist_Vector*     aOwnedADVs,
                const Vector< sint >& aSharedADVIds,
                uint                  aADVOffsetID ) override;

        /**
         * If intended for this field, maps the field to B-spline coefficients or stores the nodal field values in a stored field object.
         *
         * @param aMTKField Input MTK field to map based on
         * @param aOwnedADVs Pointer to the owned distributed ADVs
         * @param aSharedADVIds All owned and shared ADV IDs for this B-spline field
         * @param aADVOffsetID Offset in the owned ADV IDs for pulling ADV IDs
         */
        void discretize(
                std::shared_ptr< mtk::Field > aMTKField,
                mtk::Mesh_Pair                aMeshPair,
                sol::Dist_Vector*             aOwnedADVs,
                const Vector< sint >&         aSharedADVIds,
                uint                          aADVOffsetID ) override;

        /**
         * Used to print geometry information to exodus files and print debug information.
         *
         *  @param aNodeIndex decides the point at which the surface mesh displacement is printed. If the node is a derived node, the value is interpolated from the parents.
         * @param aCoordinates The field location to get the value from.
         * @return the value of the surface mesh displacement at the requested location
         */
        void get_design_info(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates,
                Vector< real >&         aOutputDesignInfo ) override;

        /**
         * Gets the number of fields the surface mesh has
         */
        uint get_num_fields() override
        {
            return 0;    // BRENDAN todo: can be any number 0-3, probably based on some member data
        }

        /**
         * Allows for access to the GEN field
         *
         * @return Underlying field
         */
        std::shared_ptr< Field > get_field() override
        {
            // TODO BRENDAN
            return nullptr;
        }

        /**
         * Sets the ADVs and grabs the field variables needed from the ADV vector
         *
         * @param aADVs ADVs
         */
        void set_advs( sol::Dist_Vector* aAVS ) override
        {
            // TODO BRENDAN
        }

        /**
         * Gets if this field is to be used for seeding a B-spline field.
         *
         * @return Logic for B-spline creation
         */
        bool intended_discretization() override;

        /**
         * Gets a discretization mesh index for a discretized field.
         *
         * @return Mesh index
         */
        moris_index get_discretization_mesh_index() override;

        /**
         * Gets the lower bound for a discretized field.
         *
         * @return Lower bound
         */
        real get_discretization_lower_bound() override;

        /**
         * Get the upper bound for a discretized field.
         *
         * @return Upper bound
         */
        real get_discretization_upper_bound() override;

        /**
         * Updates the dependencies of this design based on the given designs
         * (fields may have been mapped/updated).
         *
         * @param aAllUpdatedDesigns All designs (this design will take fields from the ones it needs)
         */
        void update_dependencies( const Vector< std::shared_ptr< Design > >& aAllUpdatedDesigns ) override;

      private:
        /**
         * Finds the sharp edges of the surface mesh, and sorts them into chains between the same two smooth faces.
         */
        void find_sharp_edges();

        /**
         * Transforms a surface mesh to the local coordinate frame of an intersection node
         *
         * @param aFirstParentNode First parent node information
         * @param aSecondParentNode Second parent node information
         * @return Rotation axis
         */
        uint transform_surface_mesh_to_local_coordinate(
                const Parent_Node& aFirstParentNode,
                const Parent_Node& aSecondParentNode );
    };
}    // namespace moris::gen
