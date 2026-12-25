/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Surface_Mesh_Geometry.cpp
 *
 */

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <string>
#include <tuple>

#include "cl_GEN_Surface_Mesh_Geometry.hpp"
#include "cl_GEN_Intersection_Node_Surface_Mesh.hpp"
#include "cl_GEN_Parent_Node.hpp"
#include "cl_GEN_Basis_Node.hpp"
#include "cl_GEN_Derived_Node.hpp"
#include "cl_GEN_Level_Set_Geometry.hpp"
#include "fn_cross.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Parameters::Surface_Mesh_Parameters( const Parameter_List& aParameterList )
            : Field_Parameters( aParameterList )
            , Design_Parameters( aParameterList )
            , mFilePath( aParameterList.get< std::string >( "file_path" ) )
            , mCrispEdges( aParameterList.get< bool >( "crisp_edges" ) )
            , mCrispEdgeAngle( aParameterList.get< real >( "crisp_edge_angle" ) )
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

        if ( mParameters.mCrispEdges )
        {
            this->find_sharp_edges();
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Surface_Mesh_Geometry::get_geometric_region(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aNodeCoordinates )
    {
        // Cuts are only final where they were made. A node on this surface is on the interface, and a node on an edge that was
        // left after this surface was cut is on the side of that edge, even if it is within round-off of the surface.
        if ( mParameters.mCrispEdges and mNodeManager and not mNodeManager->is_background_node( aNodeIndex ) )
        {
            const Node_Manager& tNodeManager = *mNodeManager;
            const Derived_Node& tDerivedNode = tNodeManager.get_derived_node( aNodeIndex );
            if ( tDerivedNode.is_on_interface( *this ) )
            {
                return Geometric_Region::INTERFACE;
            }

            const Intersection_Node* tIntersectionNode = dynamic_cast< const Intersection_Node* >( &tDerivedNode );
            if ( tIntersectionNode and this->get_decomposition_index() < tIntersectionNode->get_interface_decomposition_index() )
            {
                const Vector< Basis_Node >& tLocators     = tDerivedNode.get_locator_nodes();
                Geometric_Region            tFirstRegion  = this->get_geometric_region( tLocators( 0 ).get_index(), tLocators( 0 ).get_global_coordinates() );
                Geometric_Region            tSecondRegion = this->get_geometric_region( tLocators( 1 ).get_index(), tLocators( 1 ).get_global_coordinates() );
                if ( tFirstRegion == tSecondRegion or tSecondRegion == Geometric_Region::INTERFACE )
                {
                    return tFirstRegion;
                }
                else if ( tFirstRegion == Geometric_Region::INTERFACE )
                {
                    return tSecondRegion;
                }
            }
        }

        return this->get_geometric_region_at_point( aNodeCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Surface_Mesh_Geometry::get_geometric_region_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        sdf::Object_Region tRegion = raycast_point( *this, aCoordinates );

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

    void Surface_Mesh_Geometry::set_node_manager( Node_Manager& aNodeManager )
    {
        mNodeManager = &aNodeManager;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Surface_Mesh_Geometry::can_change_region_inside_cell() const
    {
        return mParameters.mCrispEdges;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Surface_Mesh_Geometry::has_crisp_edges() const
    {
        return mParameters.mCrispEdges;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Surface_Mesh_Geometry::get_num_creases()
    {
        return mCreases.size();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Surface_Mesh_Geometry::find_creases(
            const Matrix< DDRMat >& aCorners,
            bool                    aIsIntersected,
            Vector< bool >&         aIsNeeded )
    {
        // Bounding box of the cell. Background cells are aligned with the axes, so this is the cell itself.
        uint tNumDimensions = this->get_dimension();
        real tMin[ 3 ];
        real tMax[ 3 ];
        for ( uint iDimension = 0; iDimension < tNumDimensions; iDimension++ )
        {
            tMin[ iDimension ] = aCorners( 0, iDimension );
            tMax[ iDimension ] = aCorners( 0, iDimension );
            for ( uint iCorner = 1; iCorner < ( 1u << tNumDimensions ); iCorner++ )
            {
                tMin[ iDimension ] = std::min( tMin[ iDimension ], aCorners( iCorner, iDimension ) );
                tMax[ iDimension ] = std::max( tMax[ iDimension ], aCorners( iCorner, iDimension ) );
            }
        }

        // Look for sharp edges inside the cell
        bool tIsIntersected = aIsIntersected;
        for ( uint iCrease = 0; iCrease < mCreases.size(); iCrease++ )
        {
            for ( const Sharp_Edge& iEdge : mCreases( iCrease ) )
            {
                // Clip the edge to the cell
                real tStart = 0.0;
                real tEnd   = 1.0;
                for ( uint iDimension = 0; iDimension < tNumDimensions and tStart <= tEnd; iDimension++ )
                {
                    real tFirst = iEdge.mFirstPoint[ iDimension ];
                    real tDelta = iEdge.mSecondPoint[ iDimension ] - tFirst;
                    if ( tDelta == 0.0 )
                    {
                        if ( tFirst <= tMin[ iDimension ] or tFirst >= tMax[ iDimension ] )
                        {
                            tEnd = -1.0;
                        }
                    }
                    else
                    {
                        real tEnter = ( ( tDelta > 0.0 ? tMin[ iDimension ] : tMax[ iDimension ] ) - tFirst ) / tDelta;
                        real tLeave = ( ( tDelta > 0.0 ? tMax[ iDimension ] : tMin[ iDimension ] ) - tFirst ) / tDelta;
                        tStart      = std::max( tStart, tEnter );
                        tEnd        = std::min( tEnd, tLeave );
                    }
                }
                if ( tStart <= tEnd )
                {
                    aIsNeeded( iCrease ) = true;
                    tIsIntersected       = true;
                    break;
                }
            }
        }
        return tIsIntersected;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Geometry > Surface_Mesh_Geometry::create_crease_geometry(
            uint          aCreaseIndex,
            real          aTolerance,
            Node_Manager& aNodeManager )
    {
        Level_Set_Parameters tParameters;
        tParameters.mUseAnalyticIntersection = true;
        tParameters.mIsocontourTolerance     = aTolerance;
        auto tCrease                         = std::make_shared< Surface_Mesh_Crease_Field >(
                mCreases( aCreaseIndex ),
                mName + "_crease_" + std::to_string( aCreaseIndex ) );
        return std::make_shared< Level_Set_Geometry >( tCrease, tParameters, aNodeManager );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Geometry::find_sharp_edges()
    {
        using Point = std::array< real, 3 >;

        uint tNumDimensions = this->get_dimension();
        uint tNumFacets     = this->get_num_facets();

        // Facets which share an edge, or a vertex in 2D. Facets share exactly the same vertex coordinates.
        std::map< std::pair< Point, Point >, Vector< uint > > tFacetsOnEdge;
        Vector< Point >                                       tNormals( tNumFacets );
        for ( uint iFacet = 0; iFacet < tNumFacets; iFacet++ )
        {
            // Get vertices
            Matrix< DDRMat > tCoordinates = this->get_facet( iFacet ).get_vertex_coords();
            Point            tVertices[ 3 ];
            for ( uint iVertex = 0; iVertex < tNumDimensions; iVertex++ )
            {
                tVertices[ iVertex ] = { 0.0, 0.0, 0.0 };
                for ( uint iDimension = 0; iDimension < tNumDimensions; iDimension++ )
                {
                    tVertices[ iVertex ][ iDimension ] = tCoordinates( iVertex, iDimension );
                }
            }

            // Compute the normal from the vertex order, so that it is consistent between facets
            Point tNormal;
            Point tFirst;
            Point tSecond;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                tFirst[ iDimension ]  = tVertices[ 1 ][ iDimension ] - tVertices[ 0 ][ iDimension ];
                tSecond[ iDimension ] = tNumDimensions == 3 ? tVertices[ 2 ][ iDimension ] - tVertices[ 0 ][ iDimension ] : real( iDimension == 2 );
            }
            real tLength = 0.0;
            for ( uint iDimension = 0; iDimension < 3; iDimension++ )
            {
                uint tNext            = ( iDimension + 1 ) % 3;
                uint tLast            = ( iDimension + 2 ) % 3;
                tNormal[ iDimension ] = tFirst[ tNext ] * tSecond[ tLast ] - tFirst[ tLast ] * tSecond[ tNext ];
                tLength += tNormal[ iDimension ] * tNormal[ iDimension ];
            }
            for ( real& iComponent : tNormal )
            {
                iComponent = tLength > 0.0 ? iComponent / std::sqrt( tLength ) : 0.0;
            }
            tNormals( iFacet ) = tNormal;

            // Register edges
            for ( uint iVertex = 0; iVertex < tNumDimensions; iVertex++ )
            {
                const Point& tStart = tVertices[ iVertex ];
                const Point& tEnd   = tNumDimensions == 3 ? tVertices[ ( iVertex + 1 ) % 3 ] : tStart;
                tFacetsOnEdge[ { std::min( tStart, tEnd ), std::max( tStart, tEnd ) } ].push_back( iFacet );
            }
        }

        // Groups of connected items, given by the first item of each group
        auto tFindGroup = []( Vector< uint >& aGroups, uint aItem ) {
            while ( aGroups( aItem ) != aItem )
            {
                aGroups( aItem ) = aGroups( aGroups( aItem ) );
                aItem            = aGroups( aItem );
            }
            return aItem;
        };
        auto tJoinGroups = [ &tFindGroup ]( Vector< uint >& aGroups, uint aFirstItem, uint aSecondItem ) {
            uint tFirstGroup                               = tFindGroup( aGroups, aFirstItem );
            uint tSecondGroup                              = tFindGroup( aGroups, aSecondItem );
            aGroups( std::max( tFirstGroup, tSecondGroup ) ) = std::min( tFirstGroup, tSecondGroup );
        };

        // Join facets into smooth faces, and collect the edges in between
        real                               tMaxCosine = std::cos( mParameters.mCrispEdgeAngle * M_PI / 180.0 );
        Vector< uint >                     tFaces( tNumFacets );
        Vector< std::pair< Point, Point > > tSharpEdges;
        std::iota( tFaces.begin(), tFaces.end(), 0 );
        uint tNumOpenEdges = 0;
        for ( const auto& [ iEdge, iFacets ] : tFacetsOnEdge )
        {
            // Edges with one facet, or more than two, do not separate two faces
            if ( iFacets.size() != 2 )
            {
                tNumOpenEdges++;
                continue;
            }

            const Point& tFirst  = tNormals( iFacets( 0 ) );
            const Point& tSecond = tNormals( iFacets( 1 ) );
            if ( tFirst[ 0 ] * tSecond[ 0 ] + tFirst[ 1 ] * tSecond[ 1 ] + tFirst[ 2 ] * tSecond[ 2 ] > tMaxCosine )
            {
                tJoinGroups( tFaces, iFacets( 0 ), iFacets( 1 ) );
            }
            else
            {
                tSharpEdges.push_back( iEdge );
            }
        }
        if ( tNumOpenEdges > 0 )
        {
            MORIS_LOG_WARNING( "crisp_edges on %s: %u edges do not have exactly two facets and are ignored", mName.c_str(), tNumOpenEdges );
        }

        // Join sharp edges that share a vertex and separate the same faces
        Vector< uint >                                  tChains( tSharpEdges.size() );
        std::map< std::tuple< Point, uint, uint >, uint > tEdgeAtVertex;
        std::iota( tChains.begin(), tChains.end(), 0 );
        for ( uint iEdge = 0; iEdge < tSharpEdges.size(); iEdge++ )
        {
            const Vector< uint >& tFacets     = tFacetsOnEdge[ tSharpEdges( iEdge ) ];
            uint                  tFirstFace  = tFindGroup( tFaces, tFacets( 0 ) );
            uint                  tSecondFace = tFindGroup( tFaces, tFacets( 1 ) );
            for ( const Point& iPoint : { tSharpEdges( iEdge ).first, tSharpEdges( iEdge ).second } )
            {
                auto [ tEntry, tIsNew ] = tEdgeAtVertex.insert( { { iPoint, std::min( tFirstFace, tSecondFace ), std::max( tFirstFace, tSecondFace ) }, iEdge } );
                if ( not tIsNew )
                {
                    tJoinGroups( tChains, iEdge, tEntry->second );
                }
            }
        }

        // Store the chains
        std::map< uint, uint > tCreaseOfChain;
        mCreases.clear();
        for ( uint iEdge = 0; iEdge < tSharpEdges.size(); iEdge++ )
        {
            auto [ tEntry, tIsNew ] = tCreaseOfChain.insert( { tFindGroup( tChains, iEdge ), mCreases.size() } );
            if ( tIsNew )
            {
                mCreases.push_back( {} );
            }

            // The first normal is the one of the face with the lower index
            const Vector< uint >& tFacets    = tFacetsOnEdge[ tSharpEdges( iEdge ) ];
            bool                  tIsSwapped = tFindGroup( tFaces, tFacets( 0 ) ) > tFindGroup( tFaces, tFacets( 1 ) );
            mCreases( tEntry->second ).push_back( { tSharpEdges( iEdge ).first, tSharpEdges( iEdge ).second, tNormals( tFacets( tIsSwapped ) ), tNormals( tFacets( not tIsSwapped ) ) } );
        }
        MORIS_LOG_INFO( "crisp_edges on %s: %zu sharp edges in %zu creases", mName.c_str(), (size_t)tSharpEdges.size(), (size_t)mCreases.size() );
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

        // With crisp edges, the mesh has nodes on creases, and the edges between them hit the sharp edges exactly, where two facets
        // meet. The number of intersections says nothing there, so the regions of the parents decide.
        Geometric_Region tFirstRegion = Geometric_Region::INTERFACE;
        if ( mParameters.mCrispEdges )
        {
            tFirstRegion                   = this->get_geometric_region( aFirstParentNode.get_index(), tFirstParentCoordinates );
            Geometric_Region tSecondRegion = this->get_geometric_region( aSecondParentNode.get_index(), tSecondParentCoordinates );
            if ( tFirstRegion == tSecondRegion or tFirstRegion == Geometric_Region::INTERFACE or tSecondRegion == Geometric_Region::INTERFACE )
            {
                return MORIS_REAL_MAX;
            }
        }

        // Ray parameters of the intersections: 0 at the first parent, 1 at the second parent
        Vector< real > tLocalCoordinate = sdf::compute_ray_facet_intersections( *this, tFirstParentCoordinates, tParentVector );

        // shift local coordinate to be between -1 and 1
        for ( uint iIntersection = 0; iIntersection < tLocalCoordinate.size(); iIntersection++ )
        {
            tLocalCoordinate( iIntersection ) = 2.0 * tLocalCoordinate( iIntersection ) - 1.0;
        }

        if ( mParameters.mCrispEdges )
        {
            // Use the first intersection strictly between the parents
            for ( real iLocalCoordinate : tLocalCoordinate )
            {
                if ( iLocalCoordinate > -1.0 and iLocalCoordinate < 1.0 )
                {
                    return iLocalCoordinate;
                }
            }

            // Round-off can hide an intersection next to a parent or on a sharp edge. Search for the change of region instead.
            real tLower = 0.0;
            real tUpper = 1.0;
            for ( uint iIteration = 0; iIteration < 50; iIteration++ )
            {
                real             tMiddle = 0.5 * ( tLower + tUpper );
                Matrix< DDRMat > tPoint  = tFirstParentCoordinates;
                for ( uint iAxis = 0; iAxis < this->get_dimension(); iAxis++ )
                {
                    tPoint( iAxis ) += tMiddle * tParentVector( iAxis );
                }
                Geometric_Region tRegion = this->get_geometric_region_at_point( tPoint );
                if ( tRegion == Geometric_Region::INTERFACE )
                {
                    return 2.0 * tMiddle - 1.0;
                }
                ( tRegion == tFirstRegion ? tLower : tUpper ) = tMiddle;
            }
            return tLower + tUpper - 1.0;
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
