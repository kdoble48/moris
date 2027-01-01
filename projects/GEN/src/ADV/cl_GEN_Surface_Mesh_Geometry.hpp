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
#include "cl_GEN_ADV_Handler.hpp"
#include "cl_GEN_ADV_Manager.hpp"
#include "cl_GEN_Surface_Mesh_Deformation.hpp"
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
        bool           mNamedFaces;        // Make a side set for every named group of facets
        real           mCrispEdgeAngle;    // Smallest angle between the normals of two facets at a sharp edge, in degrees

        // Shape variables, always stored for 3D: translation (x, y, z), rotation (x, y, z), uniform scale, stretch (x, y, z)
        Vector< Design_Variable > mShapeVariables;
        Vector< real >            mDeformationCenter;

        // Free-form control lattice
        Vector< uint > mLatticeCells;
        Vector< real > mLatticeMin;
        Vector< real > mLatticeMax;
        Lattice_Basis  mLatticeBasis;
        Vector< real > mLatticeDisplacements;
        real           mLatticeLowerBound;
        real           mLatticeUpperBound;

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

        // Chains of connected sharp edges, each between the same two smooth faces, and of borders between two named faces
        Vector< Vector< Sharp_Edge > > mCreases;

        // Vertices of the facets of each smooth or named face, and the two faces next to each crease. Only for faces with a crease.
        using Facet_Vertices = std::array< std::array< real, 3 >, 3 >;
        Vector< Vector< Facet_Vertices > >  mFacesAtCreases;
        Vector< std::pair< uint, uint > >   mFacesOfCrease;

        // Map from the imported vertex positions to the current ones, and the variables that drive it
        Surface_Mesh_Deformation mDeformation;
        ADV_Handler              mADVHandler;
        bool                     mDependsOnADVs;

        // Whether the vertices have ever been moved away from the imported positions
        bool mIsDeformed = false;

        // Imported position of every vertex (after the offset and scale of the import), by vertex index
        std::vector< Deformation_Point > mReferenceCoordinates;

      public:
        /**
         * Constructor taking in a field pointer and a set of parameters.
         *
         * @param aField Field for computing nodal values
         * @param aParameters Field parameters
         */
        Surface_Mesh_Geometry( const Surface_Mesh_Parameters& aParameters = Surface_Mesh_Parameters() );

        /**
         * Constructor that lets the shape variables of the surface mesh be design variables.
         *
         * @param aParameters Surface mesh parameters
         * @param aADVManager ADV manager, which creates an ADV for each shape variable that is not constant
         */
        Surface_Mesh_Geometry(
                const Surface_Mesh_Parameters& aParameters,
                ADV_Manager&                   aADVManager );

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
         * Gets the names of the groups in the object file, if named_faces is on.
         *
         * @return Face names
         */
        Vector< std::string > get_face_names() const override;

        /**
         * Gets the group of the facet that is closest to a point.
         *
         * @param aCoordinates Point coordinates
         * @return Position in get_face_names(), or MORIS_UINT_MAX if the facet is in no named group
         */
        uint get_face_at_point( const Matrix< DDRMat >& aCoordinates ) override;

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
         * @param aSlopeRatios For each crease found in this cell, the slope of its second face divided by the one of its first face.
         * Other entries are not changed.
         * @return If the surface of this geometry passes through the cell
         */
        bool find_creases(
                const Matrix< DDRMat >& aCorners,
                bool                    aIsIntersected,
                Vector< real >&         aSlopeRatios ) override;

        /**
         * Creates a geometry whose interface is one of the creases.
         *
         * @param aCreaseIndex Crease index
         * @param aSlopeRatio Slope of the second face divided by the one of the first face
         * @param aTolerance Distance from the crease below which a node is on it
         * @param aNodeManager Node manager
         * @return Crease geometry
         */
        std::shared_ptr< Geometry > create_crease_geometry(
                uint          aCreaseIndex,
                real          aSlopeRatio,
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
         * Whether or not the surface mesh has ADVs: true if at least one shape variable is a design variable
         */
        bool
        depends_on_advs() const override
        {
            return mDependsOnADVs;
        }

        /**
         * Gets the number of ADVs that the control lattice of a surface mesh will create. The design factory needs
         * this before any geometry is built, so that the ADV manager can allocate all ADVs at once.
         *
         * @param aParameterList Surface mesh geometry parameter list
         * @return Number of lattice control point displacements that are design variables
         */
        static uint get_num_lattice_advs( const Parameter_List& aParameterList );

        /**
         * Gets the map from imported to current vertex positions.
         *
         * @return Deformation
         */
        const Surface_Mesh_Deformation&
        get_deformation() const
        {
            return mDeformation;
        }

        /**
         * Gets the current values of all shape variables, in the layout of the deformation.
         *
         * @return Shape variable values
         */
        std::vector< real > get_shape_variables() const;

        /**
         * Gets the IDs of the ADVs that the shape of this surface mesh depends on. Constant shape variables are left out.
         *
         * @return ADV IDs, in the same order as the columns of get_dlocal_coordinate_dadvs()
         */
        Vector< sint > get_determining_adv_ids() const;

        /**
         * Finds the facet that a parent edge intersects at a given local coordinate, and computes the intersection of
         * the parent edge with that facet in global coordinates. All facets are checked. Of facets that meet there, the one
         * that is steepest to the edge is used.
         *
         * @param aFirstParentCoordinates Global coordinates of the first parent node
         * @param aSecondParentCoordinates Global coordinates of the second parent node
         * @param aLocalCoordinate Parent edge local coordinate of the intersection, from compute_intersection_local_coordinate()
         * @param aFacetIndex Filled with the index of the intersected facet
         * @return Intersection of the parent edge with the facet; mExists is false if no facet was found
         */
        Edge_Facet_Intersection find_intersected_facet(
                const Matrix< DDRMat >& aFirstParentCoordinates,
                const Matrix< DDRMat >& aSecondParentCoordinates,
                real                    aLocalCoordinate,
                uint&                   aFacetIndex );

        /**
         * Gets the sensitivity of a parent edge local coordinate with respect to the ADVs of this surface mesh.
         *
         * @param aFacetIndex Index of the intersected facet, from find_intersected_facet()
         * @param aIntersection Intersection with that facet, from find_intersected_facet()
         * @return Row vector with one entry per ADV ID from get_determining_adv_ids()
         */
        Matrix< DDRMat > get_dlocal_coordinate_dadvs(
                uint                           aFacetIndex,
                const Edge_Facet_Intersection& aIntersection ) const;

        // The faces are facets. Neighbors with a smaller angle than crisp_edge_angle count as one face.
        bool             has_faces() const override;
        Vector< uint >   get_surface_faces_at_point( const Matrix< DDRMat >& aCoordinates, real aLength ) override;
        Matrix< DDRMat > get_face_gradient( uint aFace, const Matrix< DDRMat >& aCoordinates, real aStep ) const override;
        void             append_face_dfield_dadvs( uint aFace, const Matrix< DDRMat >& aCoordinates, Matrix< DDRMat >& aSensitivities ) const override;
        void             append_face_adv_ids( uint aFace, const Matrix< DDRMat >& aCoordinates, Vector< sint >& aIDs ) const override;
        bool             leaves_face_of_sharp_edge( const Basis_Node& aPoint, const Basis_Node& aOtherPoint, real aLength ) override;
        real             get_slope_along_edge( const Basis_Node& aNode, const Basis_Node& aOtherEnd ) override;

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
            // The shape variables are not a field over the background mesh, so there is nothing to output here
            return 0;
        }

        /**
         * Allows for access to the GEN field
         *
         * @return Underlying field
         */
        std::shared_ptr< Field > get_field() override
        {
            // A surface mesh has no field: its design variables act on the vertices directly
            return nullptr;
        }

        /**
         * Sets the ADVs and grabs the field variables needed from the ADV vector
         *
         * @param aADVs ADVs
         */
        void set_advs( sol::Dist_Vector* aADVs ) override;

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
         * Finds the sharp edges of the surface mesh at its current position, and sorts them into chains between the same two smooth faces.
         */
        void find_sharp_edges();

        /**
         * Builds the deformation from the parameters, once the dimension of the imported mesh is known.
         */
        static Surface_Mesh_Deformation create_deformation(
                const Surface_Mesh_Parameters& aParameters,
                uint                           aDimension );

        /**
         * Creates one ADV per variable of the deformation, in its layout.
         *
         * @param aParameters Surface mesh parameters
         * @param aDimension Dimension of the imported mesh
         * @param aADVManager ADV manager for creating non-constant ADVs. If null, all variables are constant.
         */
        static Vector< ADV > create_advs(
                const Surface_Mesh_Parameters& aParameters,
                uint                           aDimension,
                ADV_Manager*                   aADVManager );

        /**
         * Stores the imported vertex positions, and deforms the surface if any variable is not at its default. Then finds the sharp
         * edges, if they have to be resolved.
         */
        void initialize_deformation();

        /**
         * Gets the current positions of the vertices of a facet.
         *
         * @param aFacetIndex Facet index
         * @return Three points in 3D, two points and a zero in 2D
         */
        std::array< Deformation_Point, 3 > get_facet_points( uint aFacetIndex ) const;

        /**
         * Moves every vertex to its current position, based on the current values of the shape variables.
         */
        void update_vertex_coordinates();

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
