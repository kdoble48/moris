// Cuts a 2D grid with a sketch outline and writes the foreground mesh.
#include "moris_typedefs.hpp"
#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "parameters.hpp"

extern "C" {
namespace moris
{
    void OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", false );
    }

    void HMRParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "number_of_elements_per_dimension", 45, 35 );
        aParameterLists.set( "domain_dimensions", 0.09135, 0.07105 );
        aParameterLists.set( "domain_offset", -0.00533, -0.00471 );
        aParameterLists.set( "lagrange_output_meshes", "0" );
        aParameterLists.set( "lagrange_orders", "1" );
        aParameterLists.set( "lagrange_pattern", "0" );
        aParameterLists.set( "bspline_orders", "1" );
        aParameterLists.set( "bspline_pattern", "0" );
        aParameterLists.set( "lagrange_to_bspline", "0" );
    }

    void XTKParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "decompose", true );
        aParameterLists.set( "decomposition_type", "conformal" );
        aParameterLists.set( "enrich_mesh_indices", "0" );
        aParameterLists.set( "exodus_output_XTK_ig_mesh", true );
        aParameterLists.set( "high_to_low_dbl_side_sets", true );
        aParameterLists.set( "output_file", "foreground_mesh.exo" );
        aParameterLists.set( "only_generate_xtk_temp", true );
    }

    void GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists( GEN::GEOMETRIES ).add_parameter_list( prm::create_surface_mesh_geometry_parameter_list() );
        aParameterLists.set( "file_path", "body.obj" );
        aParameterLists.set( "offset", "0,0" );
        aParameterLists.set( "scale", "1,1" );
    }

    void FEMParameterList( Module_Parameter_Lists& ) {}
    void SOLParameterList( Module_Parameter_Lists& ) {}
    void MSIParameterList( Module_Parameter_Lists& ) {}
    void VISParameterList( Module_Parameter_Lists& ) {}
    void MORISGENERALParameterList( Module_Parameter_Lists& ) {}
}
}
