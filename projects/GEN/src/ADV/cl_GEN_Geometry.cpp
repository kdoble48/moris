/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Geometry.cpp
 *
 */

#include "cl_GEN_Geometry.hpp"

#include <utility>
#include "cl_GEN_Derived_Node.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Geometry::Geometry( Design_Parameters aParameters )
            : Design( std::move( aParameters ) )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    void Geometry::set_node_manager( Node_Manager& aNodeManager )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Geometry::can_change_region_inside_cell() const
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Geometry::can_change_region_at_derived_nodes() const
    {
        return this->can_change_region_inside_cell();
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Geometry::get_geometric_region_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        MORIS_ERROR( false, "Geometry::get_geometric_region_at_point() - not supported by this geometry." );
        return Geometric_Region::INTERFACE;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Geometry::get_thinnest_feature(
            const Matrix< DDRMat >& aStart,
            const Matrix< DDRMat >& aEnd )
    {
        return MORIS_REAL_MAX;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::string > Geometry::get_face_names() const
    {
        return {};
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Geometry::get_face_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        return MORIS_UINT_MAX;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Geometry::has_crisp_edges() const
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Geometry::get_num_creases()
    {
        return 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Geometry::find_creases(
            const Matrix< DDRMat >& aCorners,
            bool                    aIsIntersected,
            Vector< real >&         aSlopeRatios )
    {
        return aIsIntersected;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Geometry > Geometry::create_crease_geometry(
            uint          aCreaseIndex,
            real          aSlopeRatio,
            real          aTolerance,
            Node_Manager& aNodeManager )
    {
        MORIS_ERROR( false, "Geometry::create_crease_geometry() - not supported by this geometry." );
        return nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------

}
