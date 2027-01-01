/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Level_Set_Geometry.hpp
 *
 */

#pragma once

#include "cl_GEN_Design_Field.hpp"
#include "cl_GEN_Geometry.hpp"
#include "cl_GEN_Cell_Feature_Detector.hpp"
#include "GEN_Data_Types.hpp"

namespace moris::gen
{
    /**
     * This is a struct used to simplify \ref moris::gen::Level_Set_Geometry constructors. It contains all field and level-set parameters.
     */
    struct Level_Set_Parameters : public Field_Parameters
            , public Design_Parameters
    {
        real mIsocontourThreshold;      // Level set isocontour level
        real mIsocontourTolerance;      // Interface tolerance based on geometry value
        real mIntersectionTolerance;    // Interface tolerance based on intersecction distance
        bool mUseAnalyticIntersection;  // Analytic fields: intersections on the field itself (bracketed root along the parent edge)
        uint mAnalyticIntersectionMaxIterations;    // Iteration limit of that root; beyond it the edge takes the linear crossing
        bool mCrispEdges;                           // Resolve the sharp edges where smooth faces of an analytic field meet
        uint mFeatureRefinementSamples;             // > 0: sub-cell feature refinement, lattice sub-intervals per direction (MB-084)
        real mFeatureRefinementLipschitz;           // bound on |grad phi| for certified gaps; 0 = off
        real mFeatureRefinementDepthTolerance;      // significance of a hidden feature, relative to the cell size
        Vector< Feature_Query_Point > mFeatureQueryPoints;                   // geometry-aware query points (feature_query_points / _function)
        std::string                   mFeatureQueryFunctionName;             // deck function adding query points (loaded by the design factory)
        uint                          mFeatureQueryCheck;                    // 0 off, 1 log mismatches, 2 error on a mismatch (after the cut)
        bool                          mFeatureQueryRefine;                   // refine near points the cut would represent on the wrong side
        std::string                   mLogFieldEvaluations;                  // diagnostic CSV of every field evaluation (log_field_evaluations); "" = off
        std::string                   mLogFieldEvaluationsBox;               // only evaluations inside "xmin,xmax,ymin,ymax[,zmin,zmax]" are written
        sint mFeatureRefinementRedetectEdges;       // >= 0: redo the refinement during an optimization above this hidden-edge count (MB-089); -1 = off

        /**
         * Constructor with a given parameter list
         *
         * @param aParameterList Parameter list with level set geometry parameters
         */
        explicit Level_Set_Parameters( const Parameter_List& aParameterList = prm::create_level_set_geometry_parameter_list( gen::Field_Type::NONE ) );
    };

    class Level_Set_Geometry : public Geometry
            , public Design_Field
    {
      private:
        Level_Set_Parameters mParameters;
        uint                 mNumAnalyticIntersections         = 0;    // edges cut by the analytic root (use_analytic_intersection)
        uint                 mNumAnalyticIntersectionFallbacks = 0;    // of those, edges that fell back to the linear crossing
        bool                 mLastAnalyticIntersectionFellBack = false;    // whether the last analytic intersection fell back

      public:
        /**
         * Constructor taking in a field pointer and a set of parameters.
         *
         * @param aField Field for computing nodal values
         * @param aParameters Field parameters
         * @param aNodeManager Node manager from the geometry engine, if available
         */
        explicit Level_Set_Geometry(
                std::shared_ptr< Field >    aField,
                const Level_Set_Parameters& aParameters  = Level_Set_Parameters(),
                Node_Manager&               aNodeManager = Node_Manager::get_trivial_instance() );

        /**
         * Sets a new node manager (from the geometry engine, if it was created after this geometry)
         *
         * @param aNodeManager Geometry engine node manager
         */
        void set_node_manager( Node_Manager& aNodeManager ) override;

        /**
         * Attaches a Field_Evaluation_Log to the field if log_field_evaluations is set (analytic fields only; other
         * fields are left alone with a warning). Called by the geometry engine with this geometry's index.
         *
         * @param aGeometryIndex Index of this geometry in the geometry engine
         */
        void start_field_evaluation_log( uint aGeometryIndex ) override;

        /**
         * Accesses the isocontour level that determines the interface for this geometry
         *
         * @return the isocontour level that determines the geometry interface
         */
        real get_isocontour_threshold() const;

        /**
         * Whether edge intersections are found on the analytic field itself (use_analytic_intersection): a bracketed
         * root of phi( x( xi ) ) - threshold along the parent edge, instead of the linear interpolant of the end values.
         * Only for fields with exact derived-node values (analytic / user-defined fields).
         *
         * @return Analytic intersection flag
         */
        bool use_analytic_intersection() const;

        /**
         * Sub-cell feature refinement (MB-084): lattice sub-intervals per cell direction, 0 = off.
         */
        uint get_feature_refinement_samples() const;

        /**
         * Re-detection of sub-cell features during an optimization (MB-089): the hidden-edge count of the XTK geometry
         * resolution check above which the workflow redoes the GEN refinement on the current design; -1 = off.
         */
        sint get_feature_refinement_redetect_edges() const;

        /**
         * Detect sub-cell features of this geometry in one QUAD4 / HEX8 cell (see cl_GEN_Cell_Feature_Detector.hpp),
         * with this geometry's Lipschitz bound, depth tolerance and isocontour tolerance. Only for geometries that can
         * change region inside a cell (exact field values at any point).
         *
         * @param aCorners Corner coordinates, exodus order (2^d x d)
         * @param aLagrangeOrder Order of the Lagrange cell (which nodes XTK samples)
         * @param aSamples Lattice sub-intervals per direction
         */
        Cell_Feature_Report detect_cell_features(
                const Matrix< DDRMat >& aCorners,
                uint                    aLagrangeOrder,
                uint                    aSamples ) const;

        /**
         * Geometry-aware query points (feature_query_points, feature_query_function): the points, the check level
         * (0 off, 1 log, 2 error) and whether GEN feature refinement also refines near points the cut gets wrong.
         */
        const Vector< Feature_Query_Point >& get_feature_query_points() const;
        void                                 add_feature_query_points( const Vector< Feature_Query_Point >& aPoints );
        const std::string&                   get_feature_query_function_name() const;
        uint                                 get_feature_query_check() const;
        bool                                 get_feature_query_refine() const;

        /**
         * Side of this level set expected at query point aPointIndex: its phase, or for phase 0 the sign of the exact
         * field at the point (+1 / -1; 0 on the interface). Phase 0 needs an analytic field.
         */
        sint get_feature_query_expected_region( uint aPointIndex ) const;

        /**
         * Side of this level set that XTK's cut of the QUAD4 / HEX8 cell aCorners represents at query point
         * aPointIndex (represented_region_at_point(), with exact edge roots when use_analytic_intersection is on).
         * Analytic fields only.
         */
        sint get_feature_query_represented_region( uint aPointIndex, const Matrix< DDRMat >& aCorners ) const;

        /**
         * Field value, ADV sensitivities, determining ADV IDs and spatial gradient (central difference) of the
         * analytic field at an arbitrary point (used by Intersection_Node_Analytic).
         */
        real             get_field_value_at_point_exact( const Matrix< DDRMat >& aCoordinates ) const;
        Matrix< DDRMat > get_dfield_dadvs_at_point( const Matrix< DDRMat >& aCoordinates ) const;
        Vector< sint >   get_determining_adv_ids_at_point( const Matrix< DDRMat >& aCoordinates ) const;
        Matrix< DDRMat > get_dfield_dcoordinates_at_point( const Matrix< DDRMat >& aCoordinates, real aStep ) const;

        /**
         * Gets the faces of the shape that the surface follows next to a point on it. A face that only passes through the point does
         * not count.
         *
         * @param aCoordinates Point on the surface
         * @param aLength Size of the cells
         * @return Face indices. More than one on a sharp edge.
         */
        Vector< uint > get_surface_faces_at_point( const Matrix< DDRMat >& aCoordinates, real aLength ) const;

        /**
         * Checks if the way from a point on a sharp edge to another point leaves one of the faces that meet there.
         *
         * @param aPoint Point on the surface
         * @param aOtherPoint Other point
         * @param aLength Size of the cells
         * @return If the other point is not on all faces of the sharp edge. False if the first point is not on a sharp edge.
         */
        bool leaves_face_of_sharp_edge( const Basis_Node& aPoint, const Basis_Node& aOtherPoint, real aLength );

        /**
         * Gets the gradients of the faces that the surface follows next to a point on it.
         *
         * @param aCoordinates Point on the surface
         * @param aLength Size of the cells
         * @return Gradient of each face
         */
        Vector< Matrix< DDRMat > > get_surface_gradients_at_point( const Matrix< DDRMat >& aCoordinates, real aLength ) const;

        /**
         * Gets the gradient of a face.
         *
         * @param aFace Face index
         * @param aCoordinates Point
         * @param aStep Step of the central difference
         * @return Gradient
         */
        Matrix< DDRMat > get_face_gradient( uint aFace, const Matrix< DDRMat >& aCoordinates, real aStep ) const;

        /**
         * Appends the derivatives of a face with respect to its ADVs, and the IDs of these ADVs.
         *
         * @param aFace Face index
         * @param aCoordinates Point
         * @param aSensitivities Row to append to
         * @param aIDs IDs to append to
         */
        void append_face_dfield_dadvs( uint aFace, const Matrix< DDRMat >& aCoordinates, Matrix< DDRMat >& aSensitivities ) const;
        void append_face_adv_ids( uint aFace, const Matrix< DDRMat >& aCoordinates, Vector< sint >& aIDs ) const;

        /**
         * Gets the slope of the field along an edge that has its first end on the interface.
         *
         * @param aNode End on the interface
         * @param aOtherEnd Other end of the edge
         * @return Absolute slope. Zero if the interface only touches the edge, or if the edge leads to another face of the shape than the one at aNode.
         */
        real get_slope_along_edge(
                const Basis_Node& aNode,
                const Basis_Node& aOtherEnd );

        /**
         * Number of edges this geometry cut with the analytic root (use_analytic_intersection), and how many of them
         * fell back to the linear crossing (field not finite inside the edge, or no convergence). Cumulative.
         */
        uint get_number_of_analytic_intersections() const;

        /**
         * Whether the last call of the analytic root (compute_intersection_local_coordinate with
         * use_analytic_intersection) fell back to the linear crossing. Intersection_Node_Analytic reads it in its
         * constructor, right after its local coordinate was computed, and then uses the linear-crossing sensitivities.
         */
        bool last_analytic_intersection_fell_back() const;
        uint get_number_of_analytic_intersection_fallbacks() const;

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
         * Gets if this geometry depends on ADVs.
         *
         * @return ADV dependence
         */
        bool depends_on_advs() const override;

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
         * A level set can change region inside a background cell if its field is evaluated exactly at derived nodes
         * (an analytic field without multilinear interpolation). B-spline, stored and multilinear fields are
         * interpolated from the cell's nodes and are bounded by the corner values.
         *
         * @return If the region can change inside a cell with uniform corner regions
         */
        bool can_change_region_inside_cell() const override;

        /**
         * The region at derived nodes can only change if the field is not interpolated from the corners of the cell.
         *
         * @return If the region can be different at derived nodes of a cell with uniform corner regions
         */
        bool can_change_region_at_derived_nodes() const override;

        /**
         * Gets the geometric region at an arbitrary point from the exact field value.
         *
         * @param aCoordinates Point coordinates
         * @return Geometric region enum
         */
        Geometric_Region get_geometric_region_at_point( const Matrix< DDRMat >& aCoordinates ) override;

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
         * Gets the derivatives of the field value at a derived node with respect to the coordinates of the node, while its
         * locators stay in place.
         *
         * @param aParentNode Parent node
         * @param aSensitivities Sensitivities to be filled with d(field value)/d(coordinate_j)
         */
        void get_dfield_dcoordinates(
                const Basis_Node& aParentNode,
                Matrix< DDRMat >& aSensitivities ) const;

        /**
         * Appends the derivatives of a node position with respect to the ADVs, where the position depends on the field value at
         * a derived node, and that value changes because the locators of the derived node move. Values are interpolated between
         * the locators, so moving a locator changes the value even if the derived node stays in place.
         *
         * @param aParentNode Derived node
         * @param aCoordinateSensitivities Sensitivities to append to
         * @param aSensitivityFactor Derivatives of the position with respect to the field value (column)
         */
        void append_locator_dcoordinate_dadv(
                const Basis_Node&       aParentNode,
                Matrix< DDRMat >&       aCoordinateSensitivities,
                const Matrix< DDRMat >& aSensitivityFactor ) const;

        /**
         * Appends the ADV IDs which belong to the columns that append_locator_dcoordinate_dadv() adds.
         *
         * @param aParentNode Derived node
         * @param aDeterminingADVIDs ADV IDs to append to
         */
        void append_locator_adv_ids(
                const Basis_Node& aParentNode,
                Vector< sint >&   aDeterminingADVIDs ) const;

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

        /**
         * Gets the name of this design's field
         *
         * @return Name
         */
        std::string get_name() override;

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
         *  @param aNodeIndex decides the point at which the field value is printed. If the node is a derived node, the value is interpolated from the parents.
         * @param aCoordinates The field location to get the value from.
         * @return the value of the level set field at the requested location
         */
        void get_design_info(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates,
                Vector< real >&         aOutputDesignInfo ) override;

        /**
         * Gets the number of fields the level set geometry has
         */
        uint get_num_fields() override
        {
            return 1;
        }

        /**
         * Allows for access to the GEN field
         *
         * @return Underlying field
         */
        std::shared_ptr< Field > get_field() override
        {
            return Design_Field::mField;
        }

        /**
         * Sets the ADVs and grabs the field variables needed from the ADV vector
         *
         * @param aADVs ADVs
         */
        void set_advs( sol::Dist_Vector* aADVs ) override
        {
            Design_Field::mField->set_advs( aADVs );
        }

        /**
         * Gets if this field is to be used for seeding a B-spline field.
         *
         * @return Logic for B-spline creation
         */
        bool intended_discretization() override;

        /**
         * Gets if this design is discretized additively (analytic field + B-spline correction).
         *
         * @return Additive discretization flag
         */
        bool uses_additive_discretization() const override;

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
         * Radius of the Kreissl-Maute linear filter of this level set's B-spline coefficients (adv_filter_radius)
         *
         * @return Filter radius in physical units (0 = off)
         */
        real get_adv_filter_radius() override;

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
         * Gets the fields which determine the value at a derived node, see Field::append_contributing_fields().
         *
         * @param aNode Derived node
         * @return Fields with their weights
         */
        Vector< std::pair< Field*, real > > get_contributing_fields( const Basis_Node& aNode ) const;

        /**
         * Gets the derivatives of a value which is interpolated between the two locators of a node, with respect to the
         * coordinates of the node.
         *
         * @param aField Interpolated field
         * @param aNode Derived node with two locators
         * @return Derivatives along the line between the locators
         */
        Matrix< DDRMat > get_interpolated_dfield_dcoordinates(
                Field&            aField,
                const Basis_Node& aNode ) const;

        /**
         * Appends the derivatives due to moving locators for one interpolated field, see append_locator_dcoordinate_dadv().
         */
        void append_locator_dcoordinate_dadv(
                Field&                  aField,
                const Basis_Node&       aNode,
                Matrix< DDRMat >&       aCoordinateSensitivities,
                const Matrix< DDRMat >& aSensitivityFactor ) const;

        /**
         * Appends the ADV IDs of all locators, in the order of append_locator_dcoordinate_dadv().
         */
        static void append_locator_adv_ids_of_node(
                const Basis_Node& aNode,
                Vector< sint >&   aDeterminingADVIDs );

        /**
         * Cell-order intersection (use_cell_order_intersection): root of the background cell's own-order Lagrange
         * interpolant of this level set along the parent edge, by a Newton iteration safeguarded with bisection on the
         * sign-change bracket [-1, 1]. For a B-spline field whose Lagrange cell order equals the B-spline order, this
         * interpolant reproduces the B-spline field exactly, so the intersection lies on the true zero set.
         *
         * @param aBackgroundNodes All nodes of the background cell (4/9/16 in 2D, 8/27/64 in 3D)
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @return Parent edge local coordinate, between -1 and 1 (MORIS_REAL_MAX if the edge is not intersected)
         */
        real compute_intersection_local_coordinate_cell_order(
                const Vector< Background_Node* >& aBackgroundNodes,
                const Parent_Node&                aFirstParentNode,
                const Parent_Node&                aSecondParentNode );

        /**
         * Linear intersection: the zero of the linear interpolant of the two parent values (the default path).
         *
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @return Parent edge local coordinate (outside [-1, 1] if the parent values have the same sign)
         */
        real compute_intersection_local_coordinate_linear(
                const Parent_Node& aFirstParentNode,
                const Parent_Node& aSecondParentNode );

        /**
         * Analytic intersection (use_analytic_intersection): root of r( xi ) = phi( x( xi ) ) - c on the analytic field
         * itself along the parent edge, x( xi ) = 0.5 ( 1 - xi ) x_1 + 0.5 ( 1 + xi ) x_2, by Illinois (modified regula
         * falsi) on the sign-change bracket [-1, 1] (|r| < 1e-14 or bracket width < 1e-13 in xi). Edges without a strict
         * sign change take the linear path unchanged. A non-finite field value inside the edge, or no convergence within
         * the iteration limit, falls back to the linear crossing and is counted (and warned about, the first 10 times).
         *
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @return Parent edge local coordinate
         */
        real compute_intersection_local_coordinate_analytic(
                const Parent_Node& aFirstParentNode,
                const Parent_Node& aSecondParentNode );

        /**
         * Counts and warns about an analytic intersection that could not be bracketed, and returns the linear crossing.
         *
         * @param aFirstParentNode Node marking the starting point of the intersection edge
         * @param aSecondParentNode Node marking the ending point of the intersection edge
         * @param aReason Why the root was not found
         * @return Linear-crossing local coordinate
         */
        real fall_back_to_linear_intersection(
                const Parent_Node& aFirstParentNode,
                const Parent_Node& aSecondParentNode,
                const char*        aReason );

        /**
         * Compares how fast the values of two faces change next to a cell.
         *
         * @param aField Field with both faces, which is the one of this geometry or an input of it
         * @param aFirstFace Index of the first face
         * @param aSecondFace Index of the second face
         * @param aCorners Coordinates of the corners of the cell, one per row
         * @return Slope of the second face divided by the one of the first face, rounded to a power of two. 1 for an input field.
         */
        real get_slope_ratio(
                Field&                  aField,
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCorners );

        /**
         * Appends the faces of the surface inside a box, also those that only reach in between its corners.
         *
         * @param aField Field with faces, which is the one of this geometry or an input of it
         * @param aFactor Factor from a change of the field value to one of the value of this geometry
         * @param aFaces Faces that the field can follow in the box
         * @param aBoxCorners Coordinates of the corners of the box, one per row. The first direction changes fastest.
         * @param aIsocontour Field value of this geometry on the surface
         * @param aTolerance Largest field value difference of a point on the surface
         * @param aSurfaceFaces Face indices to append to, if they are not included yet
         */
        void append_surface_faces(
                Field&                  aField,
                real                    aFactor,
                const Vector< uint >&   aFaces,
                const Matrix< DDRMat >& aBoxCorners,
                real                    aIsocontour,
                real                    aTolerance,
                Vector< uint >&         aSurfaceFaces );

        /**
         * Appends the faces of the surface inside a cell, after moving the surface a little.
         *
         * @param aCreasedFields Fields with faces, and factors from a change of their value to one of the value of this geometry
         * @param aCorners Coordinates of the corners of the cell, one per row, numbered counterclockwise
         * @param aShift Change of the field value of this geometry on the surface
         * @param aTolerance Largest field value difference of a point on the surface
         * @param aLargestChange Largest change of this geometry's value in the cell
         * @param aSurfaceFaces Face indices of each creased field to append to, if they are not included yet
         */
        void append_surface_faces_in_cell(
                const Vector< std::pair< Field*, real > >& aCreasedFields,
                const Matrix< DDRMat >&                    aCorners,
                real                                       aShift,
                real                                       aTolerance,
                real                                       aLargestChange,
                Vector< Vector< uint > >&                  aSurfaceFaces );

        /**
         * Determines the geometric region of a point based on a level set value
         *
         * @param aLevelSetValue Value of the level set function
         * @return Geometric region enum
         */
        Geometric_Region determine_geometric_region( real aLevelSetValue ) const;
    };
}    // namespace moris::gen
