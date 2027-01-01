/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Geometry_Engine.hpp
 *
 */

#pragma once

// GEN
#include "st_GEN_Geometry_Engine_Parameters.hpp"
#include "cl_GEN_Phase_Table.hpp"
#include "cl_GEN_ADV_Manager.hpp"
#include "cl_GEN_Node_Manager.hpp"
#include "cl_GEN_Cell_Feature_Detector.hpp"
#include "cl_GEN_PDV_Host_Manager.hpp"

// MTK
#include "cl_MTK_Enums.hpp"
#include <unordered_map>
#include <memory>
#include <map>
#include <array>

namespace moris::gen
{
    class Geometry;
    class Property;
}

namespace moris::MSI
{
    // Forward declare design variable interface
    class Design_Variable_Interface;
}

namespace moris::sol
{
    class Dist_Vector;
}

namespace moris::gen
{
    class Geometry_Engine
    {

      protected:

        // Protected for access in test version
        Node_Manager                        mNodeManager;
        Vector< std::shared_ptr< Geometry > > mGeometries;

        // Creases of the geometries with crisp edges, and the order in which geometries and creases are cut into the mesh.
        // Crease i is geometry mGeometries.size() + i in this order. Creases do not separate phases.
        Vector< std::shared_ptr< Geometry > > mCreases;
        Vector< uint >                        mDecompositionOrder;
        Vector< std::shared_ptr< Property > > mProperties;

      private:

        // Phase Table
        Phase_Table mPhaseTable;

        // Spatial dimensions
        uint mNumSpatialDimensions;

        // ADVs
        ADV_Manager       mADVManager;
        Vector< real >    mInitialPrimitiveADVs;
        Vector< sint >    mFullADVIds;
        Matrix< IdMat >   mFullijklIDs;
        sol::Dist_Vector* mOwnedADVs     = nullptr;
        sol::Dist_Vector* mPrimitiveADVs = nullptr;

        // Kreissl-Maute ADV filter (adv_filter_radius; Kreissl and Maute 2012, SMO 46:311-326, Eq. 12, with r = r_s h): the
        // filtered rows of F (coefficients = F * ADVs) on the full ADV vector; positions without a row are identity rows.
        // Built on processor 0, which holds the full ADV vector, by build_adv_filter(); empty on the other processors.
        struct ADV_Filter_Row
        {
            uint           mPosition;    // position of the filtered coefficient in the full ADV vector
            Vector< uint > mColumns;     // positions of the ADVs it averages
            Vector< real > mWeights;     // normalized weights max( 0, r - |x_i - x_j| ) / sum
        };

        // Neighbor search of the ADV filter: coefficients are sorted into buckets of edge length r (integer bucket
        // coordinates), and global ADV IDs are mapped to positions in the full ADV vector
        using Filter_Bucket_Key = std::array< sint, 3 >;
        using Filter_Buckets    = std::map< Filter_Bucket_Key, Vector< uint > >;
        using ADV_Position_Map  = std::unordered_map< sint, uint >;
        bool                     mHasADVFilter = false;    // same value on every processor
        Vector< ADV_Filter_Row > mADVFilterRows;
        Vector< real >           mUnfilteredADVs;    // the optimizer's ADVs last passed to set_advs() (processor 0)

        // IQIs
        Vector< std::string > mRequestedIQIs;

        size_t      mActiveDecompositionStep = 0;
        std::string mGeometryFieldFile;
        std::string mOutputMeshFile;
        bool        mShapeSensitivities = false;
        real        mTimeOffset;

        // PDVs
        PDV_Host_Manager                     mPDVHostManager;
        Intersection_Node* mQueuedIntersectionNode = nullptr;

        // For each node of the mesh on the active interface, the best intersection to move with so far and the two values that rank it
        std::unordered_map< uint, std::pair< std::pair< uint, real >, std::unique_ptr< Intersection_Node > > > mQueuedSurfaceNodes;

        // diagnostic information
        bool        mDiagnostics    = false;
        std::string mDiagnosticPath;
        std::string mDiagnosticId;

      public:

        /**
         * Constructor using cell of cell of parameter lists
         *
         * @param aParameterLists GEN parameter lists (see fn_PRM_GEN_Parameters.hpp)
         * @param aLibrary Library used for pulling user-defined functions
         * @param aMesh Mesh for discrete or mesh based geomtries
         */
        explicit Geometry_Engine(
                Module_Parameter_Lists        aParameterLists,
                const std::shared_ptr< Library_IO >& aLibrary = nullptr,
                mtk::Mesh*                           aMesh    = nullptr );

        /**
         * Constructor
         *
         * @param aMesh Mesh for getting B-spline information
         * @param aParameters Optional geometry engine parameters
         */
        explicit Geometry_Engine(
                mtk::Interpolation_Mesh*   aMesh,
                Geometry_Engine_Parameters aParameters = {} );

        /**
         * Destructor
         */
        ~Geometry_Engine();

        /**
         * Sets new ADVs for the geometry engine.
         *
         * @param aNewADVs vector of new advs to use
         */
        void set_advs( const Vector< real >& aNewADVs );

        /**
         * Gets the advs from the geometry engine
         *
         * @return vector of advs
         */
        Vector< real >& get_advs();

        /**
         * Replaces the initial values of the primitive ADVs (the deck's design variables) before the ADVs are
         * distributed, e.g. with the ADVs of an OPT restart file, so that a GEN-driven refinement of the initial mesh
         * sees the restart design (MB-086). Only valid before distribute_advs(); afterwards use set_advs().
         *
         * @param aADVs new values, one per primitive ADV
         * @return largest absolute change of a primitive ADV
         */
        real set_initial_primitive_advs( const Vector< real >& aADVs );

        /**
         * Number of primitive ADVs (the deck's design variables, not tied to a mesh)
         */
        uint get_num_primitive_advs() const;

        /**
         * Whether the ADVs have been distributed (distribute_advs() ran at least once)
         */
        bool advs_distributed() const;

        /**
         * Whether any design filters its B-spline coefficients (adv_filter_radius > 0). With a filter, set_advs() and
         * get_advs() exchange the optimizer's variables psi, the fields use F * psi, and get_dcriteria_dadv() returns
         * F^T times the coefficient sensitivities.
         *
         * @return true if an ADV filter is active (the same on every processor)
         */
        bool has_adv_filter() const;

        /**
         * Applies the ADV filter to a full ADV vector: F * aADVs (identity outside the filtered designs).
         *
         * @param aADVs Full ADV vector (processor 0)
         * @return Filtered vector
         */
        Vector< real > apply_adv_filter( const Vector< real >& aADVs ) const;

        /**
         * Applies the transposed ADV filter to a full vector of sensitivities: F^T * aValues.
         *
         * @param aValues Derivatives with respect to the filtered coefficients (processor 0)
         * @return Derivatives with respect to the ADVs
         */
        Vector< real > apply_adv_filter_transpose( const Vector< real >& aValues ) const;

        /**
         * Gets the global ADV IDs owned by a named design's field, in coefficient order. Lets a
         * caller (e.g. the SDF reinitialization workflow) write new coefficients into exactly that
         * design's slice of the global ADV vector, leaving every other design's ADVs and all PDVs
         * untouched -- avoiding the full distribute_advs() rebuild that desyncs FEM-coupled PDVs.
         *
         * @param aDesignName Name of the geometry/design (matches the "name" parameter)
         * @return Determining ADV IDs of that design's field coefficients; empty if not found
         */
        Vector< sint > get_design_determining_adv_ids( const std::string& aDesignName );

        /**
         * Positions in the optimizer's full ADV vector (the vector passed to set_advs()) of a named
         * design's field coefficients, in coefficient order. The determining ADV IDs above are GLOBAL
         * IDs of the distributed ADV map, not positions: set_advs() places aNewADVs( k ) at global ID
         * mFullADVIds( k ). Writing a coefficient at its ID instead of its position shifts the design
         * whenever IDs and positions differ (MB-017: by one index in a serial MBB run).
         *
         * @param aDesignName Name of the geometry/design (matches the "name" parameter)
         * @return Position of each coefficient in the full ADV vector, -1 if its ID is not in it; empty if not found
         */
        Vector< sint > get_design_adv_positions( const std::string& aDesignName );

        /**
         * Positions in the optimizer's full ADV vector of the given global ADV IDs. The full ADV vector lives on
         * processor 0 only, so on every other processor all positions are -1.
         *
         * @param aADVIds Global ADV IDs (of any processor's coefficients)
         * @return Position of each ID in the full ADV vector, -1 if the ID is not in it
         */
        Vector< sint > get_adv_positions( const Vector< sint >& aADVIds ) const;

        /**
         * Gets the names of all designs (geometries and properties) discretized with discretization_mode = "additive".
         *
         * @return Names of additively discretized designs (empty if none)
         */
        Vector< std::string > get_additive_discretized_design_names() const;

        /**
         * Gets whether any design (geometry or property) is discretized with discretization_mode = "additive".
         * Such designs are incompatible with HMR remeshing and level-set reinitialization.
         *
         * @return true if at least one design is discretized additively
         */
        bool has_additive_discretized_designs() const;

        /**
         * Get vector with ijkl IDs. All Ids are on proc 0, all others return empty vec
         *
         * @return vector of aijkl Ids
         */
        Matrix< IdMat >& get_IjklIDs();

        /**
         * Gets the lower bounds from the geometry engine
         *
         * @return vector of lower bounds
         */
        Vector< real >& get_lower_bounds();

        /**
         * Gets the upper bounds from the geometry engine
         *
         * @return vector of upper bounds
         */
        Vector< real >& get_upper_bounds();

        /**
         * Gets the names of the ADVs that were created from design variables. These ADVs come first in the vector of ADVs.
         *
         * @return vector of names, empty where the design variable has none
         */
        const Vector< std::string >& get_adv_names() const;

        /**
         * Lets MDL know about the stored requested IQIs through the PDV host manager. This has to be done after
         * the model is set, that's why it's a separate call that needs to be performed at the right time.
         */
        void communicate_requested_IQIs();

        /**
         * Import a phase function pointer
         * used in plato workflow where platoanalyze does the forward analysis and no library is present
         */
        void
        set_phase_function(
                PHASE_FUNCTION      aPhaseFunction,
                uint                aNumPhases,
                const Vector< std::string >& aPhaseNames = {} );

        /**
         * Import dcriteria/dx from file
         * used in plato workflow where platoanalyze does the forward analysis
         */
        void
        set_dQIdp(
                const Vector< Matrix< DDRMat >* >& adQIdp,
                Matrix< DDSMat >*                aMap );

        /**
         * Gets the sensitivities of the criteria with respect to the advs
         *
         * @return Vector of sensitivities
         */
        Matrix< DDRMat > get_dcriteria_dadv();

        /**
         * Gets the design variable interface from the geometry engine
         *
         * @return member pdv host manager pointer
         */
        MSI::Design_Variable_Interface* get_design_variable_interface();

        /**
         * Returns if the element consisting of provided node indices and coordinates is intersected by the given geometry.
         *
         * @param aGeometryIndex Geometry index
         * @param aNodeIndices Node indices
         * @param aNodeCoordinates Node coordinates
         * @return If the element is intersected
         */
        bool is_intersected(
                uint                      aGeometryIndex,
                const Matrix< IndexMat >& aNodeIndices,
                const Matrix< DDRMat >&   aNodeCoordinates );

        /**
         * Returns if the given geometry can change geometric region inside a background cell whose corner nodes all lie
         * in one region (an analytic level set evaluated exactly at derived nodes, MB-031). If so, cut-cell detection
         * must also test the points at which the decomposition will create vertices.
         *
         * @param aGeometryIndex Geometry index
         * @return If interior points need to be tested
         */
        bool can_change_region_inside_cell( uint aGeometryIndex );

        /**
         * Returns if vertices that the decomposition creates in a background cell can be in another region of the given
         * geometry than all corners of the cell.
         *
         * @param aGeometryIndex Geometry index
         * @return If the vertices need to be tested
         */
        bool can_change_region_at_derived_nodes( uint aGeometryIndex );

        /**
         * Sub-cell feature refinement of a geometry (MB-084): lattice sub-intervals per cell direction, 0 = off (also
         * for geometries that are not analytic level sets).
         */
        uint get_feature_refinement_samples( uint aGeometryIndex );

        /**
         * Returns if detect_cell_features() works for a geometry: a level set with a field that has an exact value at every
         * point. Fields of B-splines or of values at the nodes have no shape between the nodes that a cut could lose, and
         * imported surfaces are not sampled.
         *
         * @param aGeometryIndex Geometry index
         * @return If the geometry can be sampled inside a cell
         */
        bool can_detect_cell_features( uint aGeometryIndex );

        /**
         * Re-detection of sub-cell features during an optimization (MB-089): the hidden-edge count of the XTK geometry
         * resolution check above which the workflow redoes the GEN refinement on the current design; -1 = off (also for
         * geometries without feature refinement and for geometries that are not level sets).
         */
        sint get_feature_refinement_redetect_edges( uint aGeometryIndex );

        /**
         * Detects sub-cell features of a geometry in one QUAD4 / HEX8 cell (cl_GEN_Cell_Feature_Detector.hpp). Only
         * for geometries that can change region inside a cell; others return an empty report.
         *
         * @param aGeometryIndex Geometry index
         * @param aCorners Corner coordinates, exodus order (2^d x d)
         * @param aLagrangeOrder Order of the Lagrange cell
         * @param aSamples Lattice sub-intervals per direction
         * @return Detection report
         */
        Cell_Feature_Report detect_cell_features(
                uint                    aGeometryIndex,
                const Matrix< DDRMat >& aCorners,
                uint                    aLagrangeOrder,
                uint                    aSamples );

        /**
         * Geometry-aware query points of a geometry (level-set keys feature_query_points / feature_query_function):
         * number of points (0 for geometries that are not level sets), one point, the check level after the cut
         * (0 off, 1 log, 2 error) and whether GEN feature refinement also refines near points the cut gets wrong.
         */
        uint                       get_num_feature_query_points( uint aGeometryIndex );
        const Feature_Query_Point& get_feature_query_point( uint aGeometryIndex, uint aPointIndex );
        uint                       get_feature_query_check( uint aGeometryIndex );
        bool                       get_feature_query_refine( uint aGeometryIndex );

        /**
         * Side of the level set expected at a query point (+1 / -1; 0 if it lies on the interface).
         */
        sint get_feature_query_expected_region( uint aGeometryIndex, uint aPointIndex );

        /**
         * Side of the level set that XTK's cut of the QUAD4 / HEX8 cell aCorners would represent at a query point that
         * lies in the cell (analytic level sets only; see represented_region_at_point()).
         */
        sint get_feature_query_represented_region( uint aGeometryIndex, uint aPointIndex, const Matrix< DDRMat >& aCorners );

        /**
         * Side of a geometry that an integration cell represents: the region of its first vertex that is not on the
         * interface (+1 / -1), 0 if every vertex lies on the interface (as get_element_phase_index() decides).
         */
        sint get_cell_geometric_region( uint aGeometryIndex, const mtk::Cell& aCell );

        /**
         * Returns if the element is intersected by the given geometry, testing its nodes and additionally the given
         * interior points (the vertices the decomposition will create inside the element). The interior points are only
         * evaluated for geometries that can change region inside a cell (see can_change_region_inside_cell()).
         *
         * @param aGeometryIndex Geometry index
         * @param aNodeIndices Node indices
         * @param aNodeCoordinates Node coordinates, indexed by node index
         * @param aInteriorPoints Global coordinates of the interior points (row vectors)
         * @return If the element is intersected
         */
        bool is_intersected(
                uint                                                         aGeometryIndex,
                const Matrix< IndexMat >&                                    aNodeIndices,
                Vector< std::shared_ptr< moris::Matrix< moris::DDRMat > > >* aNodeCoordinates,
                const Vector< Matrix< DDRMat > >&                            aInteriorPoints );

        /**
         * Returns if the element consisting of provided node indices and coordinates is intersected by the given geometry.
         *
         * @param aGeometryIndex Geometry index
         * @param aNodeIndices Node indices
         * @param aNodeCoordinates Node coordinates
         * @return If the element is intersected
         */
        bool is_intersected(
                uint                                         aGeometryIndex,
                const Matrix< IndexMat >&                    aNodeIndices,
                Vector< std::shared_ptr< Matrix< DDRMat > > >* aNodeCoordinates );

        /**
         * Determines if the given edge is intersected, and queues an intersection node if it is. If an intersection
         * node has been queued, questions can be asked about the queued node:
         *
         * @param aEdgeFirstNodeIndex First node index on the intersection edge
         * @param aEdgeSecondNodeIndex Second node index on the intersection edge
         * @param aEdgeFirstNodeParametricCoordinates Local coordinates of the first node inside the background element
         * @param aEdgeSecondNodeParametricCoordinates Local coordinates of the second node inside the background element
         * @param aBackgroundElementNodeIndices Node indices of the background element
         * @param aBackgroundGeometryType Geometry type of the background element
         * @param aBackgroundInterpolationOrder Interpolation order of the background element
         *
         * @return If the edge is intersected and a node has been queued
         */
        bool queue_intersection(
                uint                     aEdgeFirstNodeIndex,
                uint                     aEdgeSecondNodeIndex,
                const Matrix< DDRMat >&  aEdgeFirstNodeParametricCoordinates,
                const Matrix< DDRMat >&  aEdgeSecondNodeParametricCoordinates,
                const Matrix< DDUMat >&  aBackgroundElementNodeIndices,
                mtk::Geometry_Type       aBackgroundGeometryType,
                mtk::Interpolation_Order aBackgroundInterpolationOrder );

        /**
         * Returns if the queued intersection has the first parent node on the active geometry interface.
         *
         * @return If the first parent node is on the interface
         */
        bool queued_intersection_first_parent_on_interface();

        /**
         * Returns if the queued intersection has the second parent node on the active geometry interface.
         *
         * @return If the second parent node is on the interface
         */
        bool queued_intersection_second_parent_on_interface();

        /**
         * Gets the local coordinate of the queued intersection node.
         *
         * @return Intersection node local coordinate (between -1 and 1)
         */
        real get_queued_intersection_local_coordinate();

        /**
         * Gets the global coordinates of the queued intersection node.
         *
         * @return Intersection node global coordinates
         */
        Matrix< DDRMat > get_queued_intersection_global_coordinates();

        /**
         * Admit the queued intersection as a unique, permanent node for sensitivity calculations.
         */
        void admit_queued_intersection();

        /**
         * Lets a node of the mesh that lies on the active interface move like the queued intersection, which is at the same place.
         * Call this for all edges with only one end on the interface. The best one of each node is used after the decomposition by
         * the active geometry is complete.
         *
         * @param aNodeIndex Index of the node, which is an end of the edge of the queued intersection
         * @param aNodeId ID of the node
         * @param aNodeOwner Owner of the node
         */
        void move_node_with_queued_intersection(
                uint        aNodeIndex,
                moris_id    aNodeId,
                moris_index aNodeOwner );

        /**
         * Update the queued intersection node with its node ID and node owner.
         *
         * @param aNodeIndex Node Index
         * @param aNodeId Node ID
         * @param aNodeOwner Node owner
         */
        void update_intersection_node(
                uint        aNodeIndex,
                moris_id    aNodeId,
                moris_index aNodeOwner );

        /**
         * Creates and registers new derived nodes based on the given information.
         *
         * @param aVertexIndices Indices of the parent cell
         * @param aParametricCoordinates Parametric coordinates of each new derived node to create
         * @param aBackgroundGeometryType Geometry type of the background element
         * @param aBackgroundInterpolationOrder Interpolation order of the background element
         */
        void create_new_derived_nodes(
                const Vector< Matrix< IndexMat > >& aVertexIndices,
                const Vector< Matrix< DDRMat > >&   aParametricCoordinates,
                mtk::Geometry_Type                aBackgroundGeometryType,
                mtk::Interpolation_Order          aBackgroundInterpolationOrder );

        /**
         * Overloaded version of creating derived nodes. Calls other version internally.
         *
         * @param aNewNodeParentCell MTK cells
         * @param aParametricCoordinates Parametric coordinates for creating the derived node
         */
        void create_new_derived_nodes(
                Vector< mtk::Cell* >&                                aNewNodeParentCell,
                const Vector< std::shared_ptr< Matrix< DDRMat > > >& aParametricCoordinates );

        /**
         * Get the total number of phases in the phase table
         */
        size_t get_num_phases();

        /**
         * Gets the phase of a given node
         *
         * @param aNodeIndex Node index
         * @param aNodeCoordinates Node coordinates
         * @return Phase index
         */
        size_t get_phase_index(
                moris_index             aNodeIndex,
                const Matrix< DDRMat >& aNodeCoordinates );

        /**
         * Gets the geometric region of a node with respect to a given geometry.
         *
         * @param aGeometryIndex Geometry index
         * @param aNodeIndex Node index
         * @param aCoordinates Node coordinates
         * @return Geometric region
         */
        Geometric_Region get_geometric_region(
                uint                    aGeometryIndex,
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aNodeCoordinates );

        /**
         * Determines the phase of an element based on the geometric regions at each vertex.
         *
         * @param aCell Cell with vertices for geometric region evaluation
         * @return element phase index
         */
        moris_index get_element_phase_index( const mtk::Cell& aCell );

        /**
         * @brief Returns the number of geometries
         */
        size_t get_number_of_geometries();

        /**
         * Gets whether any geometry needs its sharp edges to be resolved.
         *
         * @return If there are geometries with crisp edges
         */
        bool has_crisp_edges() const;

        /**
         * Gets whether the sharp edges of a geometry have to be resolved.
         *
         * @param aGeometryIndex Geometry index
         * @return If this geometry has crisp edges
         */
        bool has_crisp_edges( uint aGeometryIndex ) const;

        /**
         * Gets the names of the faces of a geometry that get their own side sets.
         *
         * @param aGeometryIndex Geometry index
         * @return Face names, empty if there are none
         */
        Vector< std::string > get_face_names( uint aGeometryIndex ) const;

        /**
         * Gets the named face of a geometry that a point on its surface belongs to.
         *
         * @param aGeometryIndex Geometry index
         * @param aCoordinates Point coordinates
         * @return Position in get_face_names(), or MORIS_UINT_MAX if the point is not on a named face
         */
        uint get_face_at_point(
                uint                    aGeometryIndex,
                const Matrix< DDRMat >& aCoordinates );

        /**
         * Gets the number of creases that a geometry could have.
         *
         * @param aGeometryIndex Geometry index
         * @return Number of creases
         */
        uint get_num_creases( uint aGeometryIndex );

        /**
         * Finds the creases of a geometry that carry a sharp edge inside a background cell.
         *
         * @param aGeometryIndex Geometry index
         * @param aCorners Corner coordinates of a QUAD4 or HEX8 cell, one row per corner in exodus order
         * @param aIsIntersected If this geometry is already known to intersect the cell
         * @param aSlopeRatios For each crease found in this cell, the slope of its second face divided by the one of its first face.
         * Other entries are not changed.
         * @return If the surface of this geometry passes through the cell
         */
        bool find_creases(
                uint                    aGeometryIndex,
                const Matrix< DDRMat >& aCorners,
                bool                    aIsIntersected,
                Vector< real >&         aSlopeRatios );

        /**
         * Creates the creases which have to be cut into the mesh, each before the geometry it belongs to. This replaces all
         * creases from before.
         *
         * @param aSlopeRatios For each geometry and crease, the slope of its second face divided by the one of its first face, or 0 if the
         * crease is not needed. This has to be the same on all processors.
         * @param aTolerance Distance from a crease below which a node is on it
         */
        void create_creases(
                const Vector< Vector< real > >& aSlopeRatios,
                real                            aTolerance );

        /**
         * Gets the number of surfaces to cut into the mesh, one after another. These are all geometries and creases.
         *
         * @return Number of decomposition steps
         */
        uint get_num_decomposition_steps() const;

        //-------------------------------------------------------------------------------

        /**
         * @brief Returns the number of phases
         */
        size_t get_num_bulk_phase();

        //-------------------------------------------------------------------------------

        /**
         * @brief Returns the active geometry index
         */
        size_t get_active_geometry_index();

        //-------------------------------------------------------------------------------

        /**
         * @brief Advance the active geometry index
         */
        void advance_geometry_index();

        //-------------------------------------------------------------------------------

        /**
         * Return the number of fields that can be used for refinement
         *
         * @return Number of fields for refinement
         */
        uint get_num_refinement_fields();

        //-------------------------------------------------------------------------------

        const Vector< uint >& get_num_refinements( uint aFieldIndex );

        //-------------------------------------------------------------------------------

        const Vector< uint >& get_refinement_mesh_indices( uint aFieldIndex );

        /**
         * Gets all of the MTK fields that the geometry engine is using.
         *
         * @return MTK fields
         */
        Vector< std::shared_ptr< mtk::Field > > get_mtk_fields();

        /**
         * Gets the index of an HMR user-defined refinement function for the given field index
         *
         * @param aFieldIndex Index of the field
         * @param aRefinementIndex The current refinement step being performed
         * @return User-defined function index, or -1 to use default refinement
         */
        sint get_refinement_function_index(
                uint aFieldIndex,
                uint aRefinementIndex );

        /**
         * Discretize GEN fields on the given mesh and distribute parallel ADVs based on these fields.
         *
         * @param aMeshPair Mesh for discretizing fields
         */
        void distribute_advs(
                mtk::Mesh_Pair                                 aMeshPair,
                const Vector< std::shared_ptr< mtk::Field > >& aFields        = {},
                mtk::EntityRank                                aADVEntityRank = mtk::EntityRank::BSPLINE );

        /**
         * Resets the information that the geometry engine stores about a mesh.
         *
         * @param aMesh Mesh for computing level set data
         */
        void reset_mesh_information( mtk::Interpolation_Mesh* aMesh );

        /**
         * Outputs geometry and property fields on the given mesh, and writes level set fields to a text file.
         * Uses output locations and file names stored from a parameter list or previous call to an output function.
         *
         * @param aMesh Mesh to evaluate fields on
         */
        void output_fields( mtk::Mesh* aMesh );

        /**
         * Creates geometry and property fields on the given mesh, and writes the mesh to an exodus file.
         *
         * @param aMesh Mesh to evaluate fields on
         * @param aExodusFileName Name of an Exodus file to write the mesh to
         */
        void output_fields_on_mesh(
                mtk::Mesh*  aMesh,
                std::string aExodusFileName );

        /**
         * Writes all geometry fields to separate text files with the given base file name (suffix appended on to
         * identify each individual geometry by index.
         *
         * @param aMesh Mesh to evaluate fields on
         * @param aFileName Base name of text files to write the geometry field data to
         */
        void write_geometry_fields(
                mtk::Mesh*         aMesh,
                const std::string& aBaseFileName );

        /**
         * Assign PDV hosts based on properties constructed through parameter lists
         *
         * @param aMeshManager Mesh manager
         */
        void create_pdvs( const mtk::Mesh_Pair& aMeshPair );

        //-------------------------------------------------------------------------------

        void
        print_gen_vertices(
                const std::string& aFile,
                mtk::Mesh*         aMesh );

        //-------------------------------------------------------------------------------

        void
        setup_diagnostics(
                bool                aDiagnostics,
                std::string const & aDiagnosticPath,
                std::string const & aDiagnosticLabel );

        std::string
        get_diagnostic_file_name( std::string const & aLabel ) const;

        //-------------------------------------------------------------------------------

      private:
        /**
         * Removes all creases, so that the geometries are cut in the order they are given in.
         */
        void reset_decomposition_order();

        /**
         * Gets a geometry, or a crease if the index is not less than the number of geometries.
         *
         * @param aGeometryIndex Geometry index
         * @return Geometry or crease
         */
        Geometry& get_geometry_or_crease( uint aGeometryIndex ) const;

        /**
         * Builds the ADV filter rows (mADVFilterRows) for every geometry with adv_filter_radius > 0 from the Greville
         * coordinates of its B-spline coefficients. Called at the end of distribute_advs() on every processor; the rows
         * are built on processor 0 from the coefficients of all processors, so F does not depend on the partition.
         */
        void build_adv_filter();

        /**
         * Gathers the coefficient coordinates and ADV IDs of all processors on processor 0. Each processor passes the
         * coefficients it owns, so none appears twice. Collective.
         *
         * @param aCoordinates In: this processor's coordinates, one row per coefficient. Out: those of all processors on
         * processor 0, empty elsewhere
         * @param aADVIds Global ADV ID of each coefficient, in the same order
         */
        static void gather_coefficient_coordinates(
                Matrix< DDRMat >& aCoordinates,
                Vector< sint >&   aADVIds );

        /**
         * Appends the filter rows of one B-spline field to mADVFilterRows: for each coefficient i with an ADV, the
         * normalized weights max( 0, r - |x_i - x_j| ) of all coefficients j within the radius (Kreissl and Maute 2012,
         * Eq. 12).
         *
         * @param aCoordinates Greville coordinates of the field's coefficients, one row per coefficient
         * @param aADVIds Global ADV ID of each coefficient
         * @param aRadius Filter radius in physical units
         * @param aPositionOfId Position of each global ADV ID in the full ADV vector
         * @return Number of nonzero filter weights added
         */
        uint add_adv_filter_rows(
                const Matrix< DDRMat >& aCoordinates,
                const Vector< sint >&   aADVIds,
                real                    aRadius,
                const ADV_Position_Map& aPositionOfId );

        /**
         * Appends the Helmholtz (PDE) filter rows of one B-spline field to mADVFilterRows: F = ( M + r^2 K )^-1 M with the
         * Galerkin mass and stiffness matrices of the field's B-spline basis over the domain (natural boundary condition;
         * Lazarov and Sigmund 2011). The coefficients must form a uniform tensor lattice (uniform, unrefined B-splines);
         * F is formed densely, so this is meant for moderate numbers of coefficients.
         *
         * @param aCoordinates Greville coordinates of the field's coefficients, one row per coefficient
         * @param aADVIds Global ADV ID of each coefficient
         * @param aOrder B-spline order of the field
         * @param aRadius Helmholtz filter radius r in physical units
         * @param aPositionOfId Position of each global ADV ID in the full ADV vector
         * @return Number of nonzero filter weights added
         */
        uint add_helmholtz_filter_rows(
                const Matrix< DDRMat >& aCoordinates,
                const Vector< sint >&   aADVIds,
                uint                    aOrder,
                real                    aRadius,
                const ADV_Position_Map& aPositionOfId );

        static void communicate_missing_owned_coefficients(
                mtk::Mesh_Pair&  aMeshPair,
                Matrix< IdMat >& aAllCoefIds,
                Matrix< IdMat >& aAllCoefOwners,
                Matrix< IdMat >& aAllCoefijklIds,
                Vector< uint >&    aNumCoeff,
                uint             aFieldIndex,
                uint             aDiscretizationMeshIndex,
                mtk::MeshType    aMeshType );

        /**
         * Create PDV_Type hosts with the specified PDV_Type types on the interpolation mesh
         *
         * @param aPDVTypes PDV_Type types; set->group->individual
         * @param aMeshIndex Interpolation mesh index
         */
        void create_interpolation_pdvs(
                mtk::Interpolation_Mesh*         aInterpolationMesh,
                mtk::Integration_Mesh*           aIntegrationMesh,
                Vector< Vector< Vector< PDV_Type > > > aPDVTypes );

        /**
         * Create PDV_Type hosts with PDVs for each of the spatial dimensions on the integration mesh
         *
         * @param aMeshIndex Integration mesh index
         */
        void set_integration_pdv_types( mtk::Integration_Mesh* aIntegrationMesh );

        /**
         * Initialize the PDV type list.
         */
        void initialize_pdv_type_list();

        /**
         * Decides how to construct the phase table based on the given arguments.
         *
         * @param aParameterLists GEN parameter lists (see fn_PRM_GEN_Parameters.hpp)
         * @return Phase table
         */
        static Phase_Table create_phase_table(
                const Module_Parameter_Lists& aParameterLists,
                const std::shared_ptr< Library_IO >& aLibrary );

        /**
         * Decides how to construct the phase table based on the given parameter lists
         *
         * @param aNumGeometries Number of geometries
         * @param aBulkPhases Phase table vector
         * @param aPhaseFunction Custom phase function
         * @return Phase table
         */
        static Phase_Table create_phase_table(
                uint                    aNumGeometries,
                const Matrix< DDUMat >& aBulkPhases,
                PHASE_FUNCTION          aPhaseFunction = nullptr,
                uint                    aNumPhases     = 1 );

    };
}
