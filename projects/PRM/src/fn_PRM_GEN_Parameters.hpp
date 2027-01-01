/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_PRM_GEN_Parameters.hpp
 *
 */

#pragma once

#include "cl_Parameter_List.hpp"
#include "GEN_Data_Types.hpp"

namespace moris::prm
{

    /**
     * Creates a parameter list used for the construction of the geometry engine. One of these parameter lists is
     * always required as the only parameter list in the first cell (index 0).
     *
     * @return GEN parameter list
     */
    inline Parameter_List
    create_gen_parameter_list()
    {
        Parameter_List tGENParameterList( "General" );

        // Level set parameters
        tGENParameterList.insert( "output_mesh_file", "" );                 // File name for exodus mesh, if default no mesh is written
        tGENParameterList.insert( "geometry_field_file", "" );              // Base file name (without extension) for saving geometry fields
        tGENParameterList.insert( "time_offset", 0.0 );                     // Time offset for writing files in optimization process

        // IQIs/PDVs
        tGENParameterList.insert( "IQI_types", Vector< std::string >(),      // Requested IQI types for sensitivity analysis
                Entry_Type::SELECTION, "IQI_name",
                Module_Type::FEM, 4 );
        tGENParameterList.insert( "PDV_types", Vector< std::string >() );    // Requested PDV types for sensitivity analysis

        // Phase table
        tGENParameterList.insert( "phase_table", "" );             // Construct phase table directly
        tGENParameterList.insert( "phase_function_name", "" );     // User-defined function for determining phase indices
        tGENParameterList.insert( "number_of_phases", 0 );         // Number of phases for a user-defined phase function
        tGENParameterList.insert( "print_phase_table", false );    // Whether to print the phase table

        // Number of background cells that a wall needs across its thickness. If it is set, thin walls of every design are reported.
        // By default, only --check-geometry reports them, with 2 cells, or with 4 cells for linear elements.
        tGENParameterList.insert( "minimum_wall_cells", 0.0, 0.0, 100.0 );

        // Share of the surface of a phase that may have thinner walls, before they are reported.
        tGENParameterList.insert( "thin_wall_share", 0.0, 0.0, 1.0 );

        // Number of background cells that the narrowest neck needs that holds a phase together. If it is set, narrower necks and loose
        // pieces of every design are reported.
        tGENParameterList.insert( "minimum_neck_cells", 0.0, 0.0, 100.0 );

        // diagnostics
        tGENParameterList.insert( "diagnostics", false );
        tGENParameterList.insert( "diagnostics_id", "" );
        tGENParameterList.insert( "diagnostics_path", "" );

        return tGENParameterList;
    }

    /**
     * Inserts all general field parameters to the given parameter list.
     *
     * @param aParameterList Parameter list for a field
     * @param aFieldType Type of field to create
     */
    static void insert_field_parameters( Parameter_List& aParameterList, gen::Field_Type aFieldType )
    {
        if ( aFieldType != gen::Field_Type::NONE )
        {
            // Set field type
            aParameterList.insert( "field_type", gen::Field_Type::NONE, gen::Field_Type::CONSTANT, gen::Field_Type::STRUT );
            aParameterList.set( "field_type", aFieldType );

            // Field name
            aParameterList.insert( "name", "" );

            // Insert specific field parameters
            switch ( aFieldType )
            {
                case gen::Field_Type::NONE:
                case gen::Field_Type::SURFACE_MESH:    // not a field
                case gen::Field_Type::VOXEL:           // not a field
                    break;
                case gen::Field_Type::CONSTANT:
                {
                    aParameterList.insert< Design_Variable >( "constant", 0.0 );
                    break;
                }
                case gen::Field_Type::LINE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "normal_x", 1.0 );
                    aParameterList.insert< Design_Variable >( "normal_y", 0.0 );
                    break;
                }
                case gen::Field_Type::CIRCLE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "radius", 1.0, 0.0, MORIS_REAL_MAX );
                    break;
                }
                case gen::Field_Type::SUPERELLIPSE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "semidiameter_x", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "semidiameter_y", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert( "exponent", 2.0 );
                    break;
                }
                case gen::Field_Type::PLANE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "normal_x", 1.0 );
                    aParameterList.insert< Design_Variable >( "normal_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "normal_z", 0.0 );
                    break;
                }
                case gen::Field_Type::SPHERE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "radius", 1.0, 0.0, MORIS_REAL_MAX );
                    break;
                }
                case gen::Field_Type::SUPERELLIPSOID:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "semidiameter_x", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "semidiameter_y", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "semidiameter_z", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert( "exponent", 2.0 );
                    break;
                }
                case gen::Field_Type::BOX:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_x", 0.0 );    // axis does not need to have unit length
                    aParameterList.insert< Design_Variable >( "axis_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_z", 1.0 );
                    aParameterList.insert< Design_Variable >( "rotation", 0.0 );    // rotation about the axis, in radians
                    aParameterList.insert< Design_Variable >( "size_x", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "size_y", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "size_z", 1.0, 0.0, MORIS_REAL_MAX );
                    break;
                }
                case gen::Field_Type::CYLINDER:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_x", 0.0 );    // axis does not need to have unit length
                    aParameterList.insert< Design_Variable >( "axis_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_z", 1.0 );
                    aParameterList.insert< Design_Variable >( "radius", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "height", 1.0, 0.0, MORIS_REAL_MAX );
                    break;
                }
                case gen::Field_Type::CAPSULE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_x", 0.0 );    // axis does not need to have unit length
                    aParameterList.insert< Design_Variable >( "axis_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_z", 1.0 );
                    aParameterList.insert< Design_Variable >( "radius", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "height", 3.0, 0.0, MORIS_REAL_MAX );    // includes both round ends, so at least twice the radius
                    break;
                }
                case gen::Field_Type::CONE:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_x", 0.0 );    // axis does not need to have unit length
                    aParameterList.insert< Design_Variable >( "axis_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_z", 1.0 );
                    aParameterList.insert< Design_Variable >( "radius", 1.0, 0.0, MORIS_REAL_MAX );    // radius at the base; the axis points from the base to the top
                    aParameterList.insert< Design_Variable >( "height", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "top_radius", 0.0 );    // zero for a pointed cone (no range is given here, because ranges exclude their limits)
                    break;
                }
                case gen::Field_Type::TORUS:
                {
                    aParameterList.insert< Design_Variable >( "center_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "center_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_x", 0.0 );    // axis does not need to have unit length
                    aParameterList.insert< Design_Variable >( "axis_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "axis_z", 1.0 );
                    aParameterList.insert< Design_Variable >( "major_radius", 1.0, 0.0, MORIS_REAL_MAX );
                    aParameterList.insert< Design_Variable >( "minor_radius", 0.25, 0.0, MORIS_REAL_MAX );
                    break;
                }
                case gen::Field_Type::STRUT:
                {
                    aParameterList.insert< Design_Variable >( "start_x", 0.0 );    // ends of the center line; the round ends reach past them by the radius
                    aParameterList.insert< Design_Variable >( "start_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "start_z", 0.0 );
                    aParameterList.insert< Design_Variable >( "end_x", 0.0 );
                    aParameterList.insert< Design_Variable >( "end_y", 0.0 );
                    aParameterList.insert< Design_Variable >( "end_z", 1.0 );
                    aParameterList.insert< Design_Variable >( "radius", 1.0, 0.0, MORIS_REAL_MAX );
                    break;
                }
                case gen::Field_Type::SCALED_FIELD:
                {
                    aParameterList.insert( "dependencies", Vector< std::string >() );
                    aParameterList.insert< Design_Variable >( "scaling_factor", 1.0 );
                    break;
                }
                case gen::Field_Type::COMBINED_FIELDS:
                {
                    aParameterList.insert( "dependencies", Vector< std::string >() );
                    aParameterList.insert( "use_minimum", true );
                    aParameterList.insert( "blend_radius", 0.0, 0.0, MORIS_REAL_MAX );    // Size of the fillet-like transition between fields (0 = sharp)
                    break;
                }
                case gen::Field_Type::NODAL_FROM_FILE:
                {
                    aParameterList.insert( "file_name", "" );
                    aParameterList.insert( "field_name", "" );
                    aParameterList.insert( "file_format", "exodus", { "exodus", "hdf5" } );
                    aParameterList.insert( "offset", 0.0 );
                    break;
                }
                case gen::Field_Type::SIGNED_DISTANCE_OBJECT:
                {
                    aParameterList.insert( "sdf_object_path", "" );
                    aParameterList.insert( "sdf_object_offset", Vector< real >() );
                    aParameterList.insert( "sdf_shift", 0.0 );
                    break;
                }
                case gen::Field_Type::SIGNED_DISTANCE_IMAGE:
                {
                    aParameterList.insert( "image_file", "" );
                    aParameterList.insert( "image_dimensions", Vector< real >() );
                    aParameterList.insert( "image_offset", Vector< real >() );
                    aParameterList.insert( "image_sdf_scaling", 0.0 );                // sdf scaling factor (0: automatic scaling)
                    aParameterList.insert( "image_sdf_shift", 0.0 );                  // sdf shift value
                    aParameterList.insert( "image_sdf_default", 1.0 );               // sdf value outside image
                    aParameterList.insert( "image_sdf_interpolate", false );          // whether sdf value is interpolated
                    break;
                }
                case gen::Field_Type::USER_DEFINED:
                {
                    aParameterList.insert( "field_function_name", "" );          // Function name for evaluating the geometry field
                    aParameterList.insert( "sensitivity_function_name", "" );    // Function name for evaluating the sensitivity of the field
                    break;
                }
            }
        }
    }

    /**
     * Creates a field parameter list for creation before being added to a level set geometry or a property
     *
     * @param aFieldType Type of field to create
     * @return Parameter list with only field parameters
     */
    inline Parameter_List create_field_parameter_list( gen::Field_Type aFieldType )
    {
        Parameter_List tParameterList( "Field" );
        insert_field_parameters( tParameterList, aFieldType );
        return tParameterList;
    }

    /**
     * Inserts all parameters related to design fields to the given parameter list.
     *
     * @param aDesignParameterList Parameter list for a design (level set geometry or property)
     * @param aFieldType Type of field to create
     */
    static void insert_design_field_parameters( Parameter_List& aDesignParameterList, gen::Field_Type aFieldType )
    {
        insert_field_parameters( aDesignParameterList, aFieldType );
        aDesignParameterList.insert( "discretization_mesh_index", -2 );           // Index of B-spline mesh to put this field on (-2 = none, -1 = store)
        aDesignParameterList.insert( "discretization_lower_bound", -1.0 );        // Lower bound of level set field (if bspline_mesh_index >= 0)
        aDesignParameterList.insert( "discretization_upper_bound", 1.0 );         // Upper bound of level set field (if bspline_mesh_index >= 0)
        aDesignParameterList.insert( "use_multilinear_interpolation", false );    // Whether to use multilinear interpolation for derived node field values
        aDesignParameterList.insert( "use_cell_order_intersection", false );      // Intersections and derived node values on the background cell's own-order Lagrange interpolant (implies multilinear)
        aDesignParameterList.insert( "discretization_mode", "replace" );          // "replace": B-spline field replaces the field; "additive": field + zero-initialized B-spline correction; additive is incompatible with HMR remeshing and level-set reinitialization (MORIS_ERROR at workflow init)
    }

    /**
     * Creates a parameter list with parameters shared by all designs
     *
     * @return Design parameter list
     */
    static Parameter_List create_design_parameter_list()
    {
        Parameter_List tDesignParameterList( "Design" );

        tDesignParameterList.insert( "design_type", "" );                            // Insert the design type parameter
        tDesignParameterList.insert( "number_of_refinements", Vector< uint >() );    // Number of refinement steps using HMR
        tDesignParameterList.insert( "refinement_mesh_index", Vector< uint >(),      // Refinement pattern
                Entry_Type::LINKED_SIZE_VECTOR,
                "number_of_refinements" );
        tDesignParameterList.insert( "refinement_function_index", -1 );    // Index of user-defined refinement function (-1 = default)

        return tDesignParameterList;
    }

    /**
     * Creates a parameter list for the construction of a geometry.
     *
     * @return Geometry parameter list
     */
    static Parameter_List create_geometry_parameter_list()
    {
        Parameter_List tGeometryParameterList = create_design_parameter_list();
        tGeometryParameterList.set( "design_type", "geometry" ); // Set the design type to a geometry
        tGeometryParameterList.insert( "geometry_type", "" );    // Insert the geometry type parameter

        return tGeometryParameterList;
    }

    //------------------------------------------------------------------------------

    /**
     * Creates a parameter list that can be used to construct a geometry field. Any number of these can be added to
     * the second cell (index 1) of then parameter lists for GEN.
     *
     * @param aFieldType Type of field to create
     * @return Geometry parameter list
     */
    inline Parameter_List
    create_level_set_geometry_parameter_list( gen::Field_Type aFieldType )
    {
        Parameter_List tLevelSetParameterList = create_geometry_parameter_list();  // Inserts all geometry parameters
        insert_design_field_parameters( tLevelSetParameterList, aFieldType );      // Inserts all design parameters
        tLevelSetParameterList.set( "geometry_type", "level_set" );                // Sets the geometry type to level set
        tLevelSetParameterList.insert( "isocontour_threshold", 0.0 );              // Level set isocontour level
        tLevelSetParameterList.insert( "use_analytic_intersection", false );       // Analytic fields only: edge intersections by a bracketed root of the analytic field itself (not the linear interpolant of the end values)
        tLevelSetParameterList.insert( "analytic_intersection_max_iterations", 200u );    // Iteration limit of that root (Illinois); an edge that does not converge takes the linear crossing
        tLevelSetParameterList.insert( "crisp_edges", false );                            // Analytic fields only: put mesh edges on the sharp edges where smooth faces of the field meet (sides and ends of a cylinder, input fields of a combined field); implies use_analytic_intersection
        tLevelSetParameterList.insert( "feature_refinement_samples", 0u );                // Analytic fields only (MB-084): > 0 refines the Lagrange mesh (refinement_mesh_index) until no cell hides a sub-cell feature, at most number_of_refinements times; sub-intervals per cell direction of the detection lattice (even, e.g. 8 in 2D, 4 in 3D); 0 = off
        tLevelSetParameterList.insert( "feature_refinement_lipschitz", 0.0 );             // Bound L >= |grad phi| of the field (1 for signed distances and their min/max compositions): certified gaps between samples, bisected otherwise; 0 = lattice samples only
        tLevelSetParameterList.insert( "feature_refinement_depth_tolerance", 0.02 );      // Hidden features shallower than this times the cell size (|phi| / |grad phi|) are counted but not refined (near-tangent chords, sub-resolution slivers)
        tLevelSetParameterList.insert( "feature_query_points", "" );                    // Geometry-aware query points, "x,y[,z][:phase[:radius]];...", e.g. "0.5503,1.1858:-1;0.548,1.18:1:0.01". phase +1 = positive side of this level set (phi > isocontour_threshold), -1 = negative side, 0 or omitted = the sign of the exact field at the point (analytic fields only); radius = refinement neighbourhood (0 or omitted: one cell of the coarsest Lagrange level). Empty = no points
        tLevelSetParameterList.insert( "feature_query_function", "" );                  // Deck function void f( moris::Matrix< moris::DDRMat >& aPoints ) filling one row per query point: x, y[, z], phase, radius (d + 2 columns, as above); added to feature_query_points
        tLevelSetParameterList.insert( "feature_query_check", 1u );                     // With query points: after the cut, compare the side of this level set the integration mesh represents at each point with the expected one; 0 = off, 1 = log each mismatch and a summary, 2 = error on the first mismatch
        tLevelSetParameterList.insert( "log_field_evaluations", "" );                   // Diagnostic (analytic fields): CSV of every evaluation of this level set's field, one row per evaluation: x, y, z, value, purpose (node kind or point purpose: background_node, centre_node, intersection_node, root_iterate, detector_lattice, query_predictor, ...), stage (XTK / WRK caller), operation (GEN operation), node index (-1 for points), refinement pass, geometry index, instance; plus <file>.summary.csv with the counts of all evaluations. "_rank<r>" is inserted before the extension. Empty = off
        tLevelSetParameterList.insert( "log_field_evaluations_box", "" );               // With log_field_evaluations: write only the evaluations inside "xmin,xmax,ymin,ymax[,zmin,zmax]" (the summary still counts all). Empty = everywhere
        tLevelSetParameterList.insert( "feature_query_refine", false );                 // With query points and feature_refinement_samples > 0: every GEN feature-refinement pass also refines the cells within the radius of each point that the cut would still represent on the wrong side (overrides the depth tolerance), at most number_of_refinements passes; points still wrong at the cap are logged UNRESOLVED
        tLevelSetParameterList.insert( "feature_refinement_redetect_edges", -1 );  // Optimization with feature_refinement_samples > 0 and the XTK geometry_resolution_samples check on (MB-089): >= 0 redoes the GEN refinement on the current design (then cuts again, in the same evaluation) when the check counts more background edges crossing this geometry more often than the cut than this, and than on the first cut after the last refinement; -1 = off (refined for the starting design only, redone only when a decomposition fails)
        tLevelSetParameterList.insert( "isocontour_tolerance", 1e-12 );            // Interface tolerance based on geometry value
        tLevelSetParameterList.insert( "intersection_tolerance", 1e-12 );          // Interface tolerance based on intersection distance
        tLevelSetParameterList.insert( "adv_filter_radius", 0.0 );                 // Kreissl-Maute linear filter (SMO 46:311-326, Eq. 12) of the B-spline coefficients (ADVs), with discretization_mode "additive" those of the correction: radius in physical units, 0 = off

        return tLevelSetParameterList;
    }

    //------------------------------------------------------------------------------

    /**
     * Creates a parameter list that can be used to construct a surface mesh geometry. Any number of these can be added to
     * the second cell (index 1) of then parameter lists for GEN.
     *
     * @return Geometry parameter list
     */
    inline Parameter_List
    create_surface_mesh_geometry_parameter_list()
    {
        Parameter_List tSurfaceMeshParameterList = create_geometry_parameter_list();           // Inserts all geometry parameters
        insert_design_field_parameters( tSurfaceMeshParameterList, gen::Field_Type::NONE );    // Inserts all design parameters
        tSurfaceMeshParameterList.insert( "offset", "0,0,0" );                                 // offset all points in the geometry by this much
        tSurfaceMeshParameterList.insert( "scale", "1.0,1.0,1.0" );                            // scaling factor for all points in the geometry
        tSurfaceMeshParameterList.insert( "file_path", "" );                                   // path to .obj file
        tSurfaceMeshParameterList.insert( "crisp_edges", false );                              // put mesh edges on the sharp edges of the surface
        tSurfaceMeshParameterList.insert( "crisp_edge_angle", 40.0 );                          // an edge is sharp if the normals of its facets differ by more than this angle (degrees)
        tSurfaceMeshParameterList.insert( "named_faces", false );                              // make an extra side set for every named group of facets in the .obj file: iside_b0_1_b1_0_wall for the group wall
        tSurfaceMeshParameterList.set( "geometry_type", "surface_mesh" );                      // set the geometry type to surface mesh

        // Shape variables of the surface mesh. Each of these can be a constant or a design variable. They move every
        // vertex x0 of the (offset and scaled) imported mesh to c + R * diag( uniform_scale * stretch ) * ( x0 - c ) + translation,
        // with R = Rz * Ry * Rx and c the deformation center. In 2D, only the x and y entries and rotation_z are used.
        tSurfaceMeshParameterList.insert< Design_Variable >( "translation_x", 0.0 );
        tSurfaceMeshParameterList.insert< Design_Variable >( "translation_y", 0.0 );
        tSurfaceMeshParameterList.insert< Design_Variable >( "translation_z", 0.0 );
        tSurfaceMeshParameterList.insert< Design_Variable >( "rotation_x", 0.0 );       // radians
        tSurfaceMeshParameterList.insert< Design_Variable >( "rotation_y", 0.0 );       // radians
        tSurfaceMeshParameterList.insert< Design_Variable >( "rotation_z", 0.0 );       // radians
        tSurfaceMeshParameterList.insert< Design_Variable >( "uniform_scale", 1.0 );    // do not make this and the stretches variables at the same time
        tSurfaceMeshParameterList.insert< Design_Variable >( "stretch_x", 1.0 );
        tSurfaceMeshParameterList.insert< Design_Variable >( "stretch_y", 1.0 );
        tSurfaceMeshParameterList.insert< Design_Variable >( "stretch_z", 1.0 );
        tSurfaceMeshParameterList.insert( "deformation_center", Vector< real >() );    // center of rotation, scale and stretch (empty = origin)

        // Free-form control lattice around the surface mesh, applied before the variables above (empty lattice_cells = none)
        tSurfaceMeshParameterList.insert( "lattice_cells", Vector< uint >() );                       // number of lattice cells per dimension
        tSurfaceMeshParameterList.insert( "lattice_min", Vector< real >() );                         // lower corner of the lattice box
        tSurfaceMeshParameterList.insert( "lattice_max", Vector< real >() );                         // upper corner of the lattice box
        tSurfaceMeshParameterList.insert( "lattice_basis", "linear", { "linear", "bernstein" } );    // piecewise linear (local) or Bernstein (smooth, global)
        tSurfaceMeshParameterList.insert( "lattice_displacements", Vector< real >() );               // (initial) control point displacements, x-fastest, all components of a control point together (empty = zero)
        tSurfaceMeshParameterList.insert( "lattice_displacement_lower_bound", 0.0 );                 // if the lower bound is less than the upper bound, every control point
        tSurfaceMeshParameterList.insert( "lattice_displacement_upper_bound", 0.0 );                 // displacement is a design variable with these bounds; otherwise they are constant
        tSurfaceMeshParameterList.erase( "field_type" );

        return tSurfaceMeshParameterList;
    }

    //------------------------------------------------------------------------------

    /**
     * Same as a geometry parameter list, but forces the user to specify the path to the voxel file
     *
     * @return Voxel geometry parameterlist
     */
    inline Parameter_List
    create_voxel_geometry_parameter_list()
    {
        Parameter_List tVoxelParameterList = create_geometry_parameter_list();

        tVoxelParameterList.set( "geometry_type", "voxel" );                    // Set the geometry type to a voxel geometry
        tVoxelParameterList.insert( "voxel_field_file", "" );                   // voxel file
        tVoxelParameterList.insert( "domain_dimensions", Vector< real >() );    // domain size
        tVoxelParameterList.insert( "domain_offset", Vector< real >() );        // domain offset

        return tVoxelParameterList;
    }

    //------------------------------------------------------------------------------

    /**
     * Creates a parameter list that will be used to construct a field array.
     *
     * @return Swiss cheese slice parameter list
     */
    inline Parameter_List
    create_field_array_parameter_list( gen::Field_Type aFieldType )
    {
        Parameter_List tFieldArrayParameterList = create_level_set_geometry_parameter_list( aFieldType );    // TODO not tied to geometry

        // Lower and upper bounds on the array with respect to the reference coordinates of the field
        tFieldArrayParameterList.insert( "lower_bound_x", 0.0 );
        tFieldArrayParameterList.insert( "upper_bound_x", 0.0 );
        tFieldArrayParameterList.insert( "lower_bound_y", 0.0 );
        tFieldArrayParameterList.insert( "upper_bound_y", 0.0 );
        tFieldArrayParameterList.insert( "lower_bound_z", 0.0 );
        tFieldArrayParameterList.insert( "upper_bound_z", 0.0 );

        // Number of fields to create in each dimension.
        // If any are equal to zero, GEN will create the maximum number of fields the minimum spacing will allow.
        tFieldArrayParameterList.insert( "number_of_fields_x", 0 );
        tFieldArrayParameterList.insert( "number_of_fields_y", 0 );
        tFieldArrayParameterList.insert( "number_of_fields_z", 0 );

        // Minimum spacing between reference coordinates of the field
        tFieldArrayParameterList.insert( "minimum_spacing_x", 0.0 );
        tFieldArrayParameterList.insert( "minimum_spacing_y", 0.0 );
        tFieldArrayParameterList.insert( "minimum_spacing_z", 0.0 );

        // Amount that the reference points will be shifted over for each subsequent row in the specified direction.
        tFieldArrayParameterList.insert( "offset_per_row_x", 0.0 );
        tFieldArrayParameterList.insert( "offset_per_row_y", 0.0 );
        tFieldArrayParameterList.insert( "offset_per_row_z", 0.0 );

        // Whether to use the minimum value of all fields in the array or maximum
        tFieldArrayParameterList.insert( "minimum", true );

        return tFieldArrayParameterList;
    }

    //------------------------------------------------------------------------------

    /**
     * Creates a parameter list that can be used to construct a property field. Any number of these can be added to
     * the third cell (index 2) of the parameter lists for GEN.
     *
     * @param aIncludeField Whether or not to include field parameters. If not, an existing field name must be assigned.
     * @return GEN property parameter list
     */
    inline Parameter_List
    create_gen_property_parameter_list( gen::Field_Type aFieldType )
    {
        Parameter_List tPropertyParameterList = create_design_parameter_list();         // Create a design parameter list
        tPropertyParameterList.set( "design_type", "property" );                        // Set the design type to a property
        insert_design_field_parameters( tPropertyParameterList, aFieldType );           // Inserts all design field parameters
        tPropertyParameterList.insert( "pdv_type", "" );                                // The type of PDV that this property will be assigned to
        tPropertyParameterList.insert( "pdv_mesh_type", "interpolation" );              // Mesh type for assigning PDVs
        tPropertyParameterList.insert( "pdv_mesh_set_names", Vector< std::string >() ); // Mesh set names for assigning PDVs
        tPropertyParameterList.insert( "pdv_mesh_set_indices", Vector< uint >() );                    // Mesh set indices for assigning PDVs

        return tPropertyParameterList;
    }

    //------------------------------------------------------------------------------

}    // namespace moris::prm
