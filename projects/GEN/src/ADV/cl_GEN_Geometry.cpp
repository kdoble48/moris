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

    bool Geometry::has_faces() const
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< uint > Geometry::get_surface_faces_at_point( const Matrix< DDRMat >& aCoordinates, real aLength )
    {
        return {};
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Geometry::get_face_gradient( uint aFace, const Matrix< DDRMat >& aCoordinates, real aStep ) const
    {
        MORIS_ERROR( false, "Geometry::get_face_gradient() - not supported by this geometry." );
        return {};
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Matrix< DDRMat > > Geometry::get_surface_gradients_at_point( const Matrix< DDRMat >& aCoordinates, real aLength )
    {
        Vector< Matrix< DDRMat > > tGradients;
        for ( uint iFace : this->get_surface_faces_at_point( aCoordinates, aLength ) )
        {
            tGradients.push_back( this->get_face_gradient( iFace, aCoordinates, 1e-5 * aLength ) );
        }
        return tGradients;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Geometry::append_face_dfield_dadvs( uint aFace, const Matrix< DDRMat >& aCoordinates, Matrix< DDRMat >& aSensitivities ) const
    {
        MORIS_ERROR( false, "Geometry::append_face_dfield_dadvs() - not supported by this geometry." );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Geometry::append_face_adv_ids( uint aFace, const Matrix< DDRMat >& aCoordinates, Vector< sint >& aIDs ) const
    {
        MORIS_ERROR( false, "Geometry::append_face_adv_ids() - not supported by this geometry." );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Geometry::leaves_face_of_sharp_edge( const Basis_Node& aPoint, const Basis_Node& aOtherPoint, real aLength )
    {
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Geometry::get_slope_along_edge( const Basis_Node& aNode, const Basis_Node& aOtherEnd )
    {
        return 0.0;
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
