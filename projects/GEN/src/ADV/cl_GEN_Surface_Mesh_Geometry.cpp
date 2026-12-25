/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Surface_Mesh_Geometry.cpp
 *
 */

#include <string>

#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#include "cl_GEN_Intersection_Node_Surface_Mesh.hpp"
#include "cl_GEN_Parent_Node.hpp"
#include "fn_cross.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Parameters::Surface_Mesh_Parameters( const Parameter_List& aParameterList )
            : Field_Parameters( aParameterList )
            , Design_Parameters( aParameterList )
            , mFilePath( aParameterList.get< std::string >( "file_path" ) )
    {
        string_to_vector( aParameterList.get< std::string >( "offset" ), mOffsets );
        string_to_vector( aParameterList.get< std::string >( "scale" ), mScale );
    }

    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Geometry::Surface_Mesh_Geometry( const Surface_Mesh_Parameters& aParameters )
            : Geometry( aParameters )
            , Object( aParameters.mFilePath, aParameters.mOffsets, aParameters.mScale )
            , mParameters( aParameters )
    {
        mName = aParameters.mFilePath.substr( aParameters.mFilePath.find_last_of( '/' ) + 1, aParameters.mFilePath.find_last_of( '.' ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Surface_Mesh_Geometry::get_geometric_region(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aNodeCoordinates )
    {
        sdf::Object_Region tRegion = raycast_point( *this, aNodeCoordinates );

        switch ( tRegion )
        {
            case sdf::Object_Region::INSIDE:
            {
                return Geometric_Region::NEGATIVE;
            }
            case sdf::Object_Region::OUTSIDE:
            {
                return Geometric_Region::POSITIVE;
            }
            default:
            {
                return Geometric_Region::INTERFACE;
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Intersection_Node* Surface_Mesh_Geometry::create_intersection_node(
            uint                              aNodeIndex,
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&                aFirstParentNode,
            const Parent_Node&                aSecondParentNode,
            mtk::Geometry_Type                aBackgroundGeometryType,
            mtk::Interpolation_Order          aBackgroundInterpolationOrder )
    {
        // Create linear intersection node
        return new Intersection_Node_Surface_Mesh(
                aNodeIndex,
                aBackgroundNodes,
                aFirstParentNode,
                aSecondParentNode,
                aBackgroundGeometryType,
                aBackgroundInterpolationOrder,
                *this );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Surface_Mesh_Geometry::compute_intersection_local_coordinate(
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&                aFirstParentNode,
            const Parent_Node&                aSecondParentNode )
    {
        // The parent edge is intersected with the surface mesh in global coordinates. The surface mesh is not
        // transformed, so its search tree stays valid for all edges, and the function could be called concurrently.
        const Matrix< DDRMat >& tFirstParentCoordinates  = aFirstParentNode.get_global_coordinates();
        const Matrix< DDRMat >& tSecondParentCoordinates = aSecondParentNode.get_global_coordinates();

        Matrix< DDRMat > tParentVector( this->get_dimension(), 1 );
        for ( uint iAxis = 0; iAxis < this->get_dimension(); iAxis++ )
        {
            tParentVector( iAxis ) = tSecondParentCoordinates( iAxis ) - tFirstParentCoordinates( iAxis );
        }

        // Ray parameters of the intersections: 0 at the first parent, 1 at the second parent.
        // Hits at the same location are kept: an edge that only touches a sharp edge or corner of the surface
        // hits two facets there. Merged into one hit it would look like a cut although both parents are on the same side.
        Vector< real > tLocalCoordinate = sdf::compute_ray_facet_intersections( *this, tFirstParentCoordinates, tParentVector, true );

        // shift local coordinate to be between -1 and 1
        for ( uint iIntersection = 0; iIntersection < tLocalCoordinate.size(); iIntersection++ )
        {
            tLocalCoordinate( iIntersection ) = 2.0 * tLocalCoordinate( iIntersection ) - 1.0;
        }

        // count the intersections between the two parents. The intersections are sorted
        uint tNumIntersectionsOnEdge = 0;
        while ( tNumIntersectionsOnEdge < tLocalCoordinate.size() and tLocalCoordinate( tNumIntersectionsOnEdge ) <= 1.0 )
        {
            tNumIntersectionsOnEdge++;
        }

        // An edge that crosses the surface an even number of times has both parents on the same side of it:
        // the surface enters and leaves between two nodes, like a corner or a thin wall that the grid does not resolve.
        // Such an edge is not intersected, the same way a level set with equal signs at both parents is not.
        // Reporting the first crossing instead would make the edge intersected while its parents are in the same region,
        // and the decomposition cannot handle that.
        if ( tNumIntersectionsOnEdge % 2 == 0 )
        {
            return MORIS_REAL_MAX;
        }

        // The parents are on different sides. With three or more crossings the first one is used.
        return tLocalCoordinate( 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Surface_Mesh_Geometry::transform_surface_mesh_to_local_coordinate(
            const Parent_Node& aFirstParentNode,
            const Parent_Node& aSecondParentNode )
    {
        // step 1: shift the object so the first parent is at the origin
        const Matrix< DDRMat >& tFirstParentNodeGlobalCoordinates = aFirstParentNode.get_global_coordinates();

        Vector< real > tShift( this->get_dimension() );

        MORIS_ASSERT( tFirstParentNodeGlobalCoordinates.numel() == tShift.size(),
                "Intersection Node Surface Mesh::transform_mesh_to_local_coordinates() inconsistent parent node and interface geometry dimensions." );

        for ( uint iCoord = 0; iCoord < tShift.size(); iCoord++ )
        {
            tShift( iCoord ) = -1.0 * tFirstParentNodeGlobalCoordinates( iCoord );
        }
        this->shift( tShift );

        // step 2: rotate the object
        // get unit axis to rotate to
        Matrix< DDRMat > tTransformationMatrix( 3, 3 );

        Matrix< DDRMat > tParentVector = aSecondParentNode.get_global_coordinates() - aFirstParentNode.get_global_coordinates();

        // augment with zero if 2D
        if ( tParentVector.numel() == 2 )
        {
            tParentVector.reshape( 3, 1 );
            tParentVector( 2, 0 ) = 0.0;
        }

        // Normalize parent vector
        real tParentVectorNorm = norm( tParentVector );
        tParentVector          = tParentVector / tParentVectorNorm;

        // create vector orthogonal to parent vector and coordinate axis
        // in 2D, this vector is the z axis
        tTransformationMatrix.set_column( 2, cross( tParentVector, { { 1.0, 0.0, 0.0 } } ) );
        uint tRotationAxis = 0;
        if ( norm( tTransformationMatrix.get_column( 2 ) ) < MORIS_REAL_EPS )
        {
            tTransformationMatrix.set_column( 2, cross( tParentVector, { { 0.0, 1.0, 0.0 } } ) );
            tRotationAxis = 1;

            // rotate along z axis only if basis is 3D
            if ( norm( tTransformationMatrix.get_column( 2 ) ) < MORIS_REAL_EPS && aFirstParentNode.get_global_coordinates().numel() > 2 )
            {
                tTransformationMatrix.set_column( 2, cross( tParentVector, { { 0.0, 0.0, 1.0 } } ) );
                tRotationAxis = 2;
            }
        }
        tTransformationMatrix.set_column( 2, tTransformationMatrix.get_column( 2 ) / norm( tTransformationMatrix.get_column( 2 ) ) );

        // create a second vector orthogonal to parent vector and first basis
        tTransformationMatrix.set_column( 1, cross( tParentVector, tTransformationMatrix.get_column( 2 ) ) );

        // the third vector of the transformation matrix is the parent vector
        tTransformationMatrix.set_column( 0, tParentVector );

        // trim the transformation matrix if 2D
        if ( this->get_dimension() == 2 )
        {
            tTransformationMatrix.resize( 2, 2 );
        }

        // rotate the object
        this->rotate( tTransformationMatrix );

        // step 3: scale the object
        Vector< real > tScaling( this->get_dimension(), 2.0 / tParentVectorNorm );
        this->scale( tScaling );

        // Return rotation axis
        return tRotationAxis;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::shared_ptr< mtk::Field > > Surface_Mesh_Geometry::get_mtk_fields()
    {
        // TODO BRENDAN: maybe?
        return {};
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Surface_Mesh_Geometry::import_advs( sol::Dist_Vector* aOwnedADVs )
    {
        // TODO BRENDAN
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Surface_Mesh_Geometry::reset_nodal_data( mtk::Interpolation_Mesh* aInterpolationMesh )
    {
        // TODO BRENDAN
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Surface_Mesh_Geometry::discretize(
            mtk::Mesh_Pair        aMeshPair,
            sol::Dist_Vector*     aOwnedADVs,
            const Vector< sint >& aSharedADVIds,
            uint                  aADVOffsetID )
    {
        // TODO BRENDAN
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Surface_Mesh_Geometry::discretize(
            std::shared_ptr< mtk::Field > aMTKField,
            mtk::Mesh_Pair                aMeshPair,
            sol::Dist_Vector*             aOwnedADVs,
            const Vector< sint >&         aSharedADVIds,
            uint                          aADVOffsetID )
    {
        // TODO BRENDAN
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Surface_Mesh_Geometry::get_design_info(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates,
            Vector< real >&         aOutputDesignInfo )
    {
        // TODO BRENDAN
        aOutputDesignInfo.resize( 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Surface_Mesh_Geometry::intended_discretization()
    {
        return ( mParameters.mDiscretizationIndex >= 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_index
    Surface_Mesh_Geometry::get_discretization_mesh_index()
    {
        MORIS_ASSERT( mParameters.mDiscretizationIndex >= 0,
                "A discretization is not intended for this field. Check this with intended_discretization() first." );

        return mParameters.mDiscretizationIndex;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Surface_Mesh_Geometry::get_discretization_lower_bound()
    {
        return mParameters.mDiscretizationLowerBound;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Surface_Mesh_Geometry::get_discretization_upper_bound()
    {
        return mParameters.mDiscretizationUpperBound;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Geometry::update_dependencies( const Vector< std::shared_ptr< Design > >& aAllUpdatedDesigns )
    {
    }

    //--------------------------------------------------------------------------------------------------------------

}    // namespace moris::gen
