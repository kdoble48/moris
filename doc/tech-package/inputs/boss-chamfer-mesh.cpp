/*
 * Mesh of a round boss on a plate, or of a CAD file. Macros, given with -D when compiling:
 *   BLEND  blend radius in mm (0.0: sharp joint)       CRISP  1 keeps sharp edges, 0 does not
 *   OBJ    CAD file to mesh instead of the boss, e.g. -DOBJ='"chamfer45.obj"'
 *   ANGLE  crisp_edge_angle in degrees for OBJ         CSIZE  cell size in mm (default 1.0)
 *   DIMS, OFFS  size and lower corner of the grid in mm
 */
#include <string>
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"
#ifndef CSIZE
#define CSIZE 1.0
#endif
#ifndef DIMS
#define DIMS 48., 48., 24.
#define OFFS -24.37, -24.37, -2.41
#endif
extern "C" {
namespace moris
{
    void OPTParameterList( Module_Parameter_Lists& a ) { a.set( "is_optimization_problem", false ); }
    void HMRParameterList( Module_Parameter_Lists& a )
    {
        const Vector< real > d{ DIMS };
        a.set( "number_of_elements_per_dimension", Vector< uint >{ uint( d( 0 ) / CSIZE + .5 ), uint( d( 1 ) / CSIZE + .5 ), uint( d( 2 ) / CSIZE + .5 ) } );
        a.set( "domain_dimensions", d );
        a.set( "domain_offset", Vector< real >{ OFFS } );
        a.set( "refinement_buffer", 0 );
        a.set( "staircase_buffer", 0 );
        a( HMR::LAGRANGE_MESHES ).add_parameter_list();
        a.set( "order", 1 );
        a( HMR::BSPLINE_MESHES ).add_parameter_list();
        a.set( "orders", Vector< uint >{ 1 } );
    }
    void XTKParameterList( Module_Parameter_Lists& a )
    {
        a.set( "decompose", true );
        a.set( "decomposition_type", "conformal" );
        a.set( "enrich_mesh_indices", "0" );
        a.set( "exodus_output_XTK_ig_mesh", true );
        a.set( "output_file", "out.exo" );
        a.set( "only_generate_xtk_temp", true );
    }
    void GENParameterList( Module_Parameter_Lists& a )
    {
#ifdef OBJ
        a( GEN::GEOMETRIES ).add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
        a.set( "file_path", OBJ );
        a.set( "crisp_edges", bool( CRISP ) );
#ifdef ANGLE
        a.set( "crisp_edge_angle", ANGLE );
#endif
#else
        a( GEN::GEOMETRIES ).add_parameter_list( prm::create_level_set_geometry_parameter_list( gen::Field_Type::COMBINED_FIELDS ) );
        a.set( "dependencies", "plate", "boss" );
        a.set( "use_minimum", true );
        a.set( "blend_radius", BLEND );
        a.set( "crisp_edges", bool( CRISP ) );
        a.set( "use_analytic_intersection", true );
        a( GEN::PROPERTIES ).add_parameter_list( prm::create_field_parameter_list( gen::Field_Type::BOX ) );
        a.set( "name", "plate" );
        a.set( "center_z", 3.0 );
        a.set( "size_x", 44.0 );
        a.set( "size_y", 44.0 );
        a.set( "size_z", 6.0 );
        a( GEN::PROPERTIES ).add_parameter_list( prm::create_field_parameter_list( gen::Field_Type::CYLINDER ) );
        a.set( "name", "boss" );
        a.set( "center_z", 11.5 );
        a.set( "radius", 10.0 );
        a.set( "height", 13.0 );
#endif
    }
    void FEMParameterList( Module_Parameter_Lists& a ) {}
    void SOLParameterList( Module_Parameter_Lists& a ) {}
    void MSIParameterList( Module_Parameter_Lists& a ) {}
    void VISParameterList( Module_Parameter_Lists& a ) {}
    void MORISGENERALParameterList( Module_Parameter_Lists& a ) {}
}
}
