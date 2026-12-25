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

        // Shape variables
        for ( const char* iName : { "translation_x", "translation_y", "translation_z", "rotation_x", "rotation_y", "rotation_z", "uniform_scale", "stretch_x", "stretch_y", "stretch_z" } )
        {
            mShapeVariables.push_back( aParameterList.get< Design_Variable >( iName ) );
        }
        mDeformationCenter = aParameterList.get_vector< real >( "deformation_center" );

        // Lattice
        mLatticeCells         = aParameterList.get_vector< uint >( "lattice_cells" );
        mLatticeMin           = aParameterList.get_vector< real >( "lattice_min" );
        mLatticeMax           = aParameterList.get_vector< real >( "lattice_max" );
        mLatticeBasis         = aParameterList.get< std::string >( "lattice_basis" ) == "bernstein" ? Lattice_Basis::BERNSTEIN : Lattice_Basis::LINEAR;
        mLatticeDisplacements = aParameterList.get_vector< real >( "lattice_displacements" );
        mLatticeLowerBound    = aParameterList.get< real >( "lattice_displacement_lower_bound" );
        mLatticeUpperBound    = aParameterList.get< real >( "lattice_displacement_upper_bound" );
    }

    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Geometry::Surface_Mesh_Geometry( const Surface_Mesh_Parameters& aParameters )
            : Geometry( aParameters )
            , Object( aParameters.mFilePath, aParameters.mOffsets, aParameters.mScale )
            , mParameters( aParameters )
            , mDeformation( create_deformation( aParameters, this->get_dimension() ) )
            , mADVHandler( create_advs( aParameters, this->get_dimension(), nullptr ) )
            , mDependsOnADVs( false )
    {
        mName = aParameters.mFilePath.substr( aParameters.mFilePath.find_last_of( '/' ) + 1, aParameters.mFilePath.find_last_of( '.' ) );
        this->initialize_deformation();
    }

    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Geometry::Surface_Mesh_Geometry(
            const Surface_Mesh_Parameters& aParameters,
            ADV_Manager&                   aADVManager )
            : Geometry( aParameters )
            , Object( aParameters.mFilePath, aParameters.mOffsets, aParameters.mScale )
            , mParameters( aParameters )
            , mDeformation( create_deformation( aParameters, this->get_dimension() ) )
            , mADVHandler( create_advs( aParameters, this->get_dimension(), &aADVManager ) )
            , mDependsOnADVs( mADVHandler.has_advs() )
    {
        mName = aParameters.mFilePath.substr( aParameters.mFilePath.find_last_of( '/' ) + 1, aParameters.mFilePath.find_last_of( '.' ) );
        this->initialize_deformation();
    }

    //--------------------------------------------------------------------------------------------------------------

    Surface_Mesh_Deformation Surface_Mesh_Geometry::create_deformation(
            const Surface_Mesh_Parameters& aParameters,
            uint                           aDimension )
    {
        // Center
        MORIS_ERROR( aParameters.mDeformationCenter.size() == 0 or aParameters.mDeformationCenter.size() == aDimension,
                "GEN - Surface Mesh Geometry: deformation_center must be empty or have one entry per dimension of the surface mesh." );
        Deformation_Point tCenter = { 0.0, 0.0, 0.0 };
        for ( uint iAxis = 0; iAxis < aParameters.mDeformationCenter.size(); iAxis++ )
        {
            tCenter[ iAxis ] = aParameters.mDeformationCenter( iAxis );
        }

        // No lattice
        if ( aParameters.mLatticeCells.size() == 0 )
        {
            return Surface_Mesh_Deformation( aDimension, tCenter );
        }

        // Lattice
        MORIS_ERROR( aParameters.mLatticeCells.size() == aDimension
                             and aParameters.mLatticeMin.size() == aDimension
                             and aParameters.mLatticeMax.size() == aDimension,
                "GEN - Surface Mesh Geometry: lattice_cells, lattice_min and lattice_max must have one entry per dimension of the surface mesh." );
        std::array< std::size_t, 3 > tCells = { 0, 0, 0 };
        Deformation_Point            tMin   = { 0.0, 0.0, 0.0 };
        Deformation_Point            tMax   = { 0.0, 0.0, 0.0 };
        for ( uint iAxis = 0; iAxis < aDimension; iAxis++ )
        {
            MORIS_ERROR( aParameters.mLatticeCells( iAxis ) > 0 and aParameters.mLatticeMax( iAxis ) > aParameters.mLatticeMin( iAxis ),
                    "GEN - Surface Mesh Geometry: the lattice needs at least one cell and a positive size along every axis." );
            tCells[ iAxis ] = aParameters.mLatticeCells( iAxis );
            tMin[ iAxis ]   = aParameters.mLatticeMin( iAxis );
            tMax[ iAxis ]   = aParameters.mLatticeMax( iAxis );
        }
        return Surface_Mesh_Deformation( aDimension, tCenter, tCells, tMin, tMax, aParameters.mLatticeBasis );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< ADV > Surface_Mesh_Geometry::create_advs(
            const Surface_Mesh_Parameters& aParameters,
            uint                           aDimension,
            ADV_Manager*                   aADVManager )
    {
        Surface_Mesh_Deformation tDeformation = create_deformation( aParameters, aDimension );

        // Shape variables that this dimension uses, out of the ten that are stored for 3D
        Vector< uint > tUsedVariables = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
        if ( aDimension == 2 )
        {
            tUsedVariables = { 0, 1, 5, 6, 7, 8 };
        }
        MORIS_ASSERT( tUsedVariables.size() == tDeformation.get_num_affine_variables(),
                "GEN - Surface Mesh Geometry: inconsistent number of shape variables." );

        // Create ADVs in the layout of the deformation
        Vector< ADV > tADVs;
        tADVs.reserve( tDeformation.get_num_variables() );
        for ( uint iVariable : tUsedVariables )
        {
            const Design_Variable& tDesignVariable = aParameters.mShapeVariables( iVariable );
            if ( aADVManager )
            {
                tADVs.push_back( aADVManager->create_adv( tDesignVariable ) );
            }
            else
            {
                tADVs.push_back( ADV( tDesignVariable.get_value() ) );
            }
        }

        // Lattice control point displacements: design variables if bounds are given and there is an ADV manager
        bool tLatticeIsVariable   = aADVManager and aParameters.mLatticeLowerBound < aParameters.mLatticeUpperBound;
        uint tNumLatticeVariables = tDeformation.get_num_variables() - tDeformation.get_num_affine_variables();
        MORIS_ERROR( aParameters.mLatticeDisplacements.size() == 0 or aParameters.mLatticeDisplacements.size() == tNumLatticeVariables,
                "GEN - Surface Mesh Geometry: lattice_displacements must be empty or have %u entries (control points times dimensions).",
                tNumLatticeVariables );
        for ( uint iLatticeVariable = 0; iLatticeVariable < tNumLatticeVariables; iLatticeVariable++ )
        {
            real tDisplacement = aParameters.mLatticeDisplacements.size() > 0 ? aParameters.mLatticeDisplacements( iLatticeVariable ) : 0.0;
            if ( tLatticeIsVariable )
            {
                // Each of these gets a new, unique design variable ID, and therefore its own ADV
                tADVs.push_back( aADVManager->create_adv( Design_Variable( aParameters.mLatticeLowerBound, tDisplacement, aParameters.mLatticeUpperBound ) ) );
            }
            else
            {
                tADVs.push_back( ADV( tDisplacement ) );
            }
        }

        return tADVs;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Surface_Mesh_Geometry::get_num_lattice_advs( const Parameter_List& aParameterList )
    {
        // Constant lattice, or no lattice
        Vector< uint > tLatticeCells = aParameterList.get_vector< uint >( "lattice_cells" );
        if ( tLatticeCells.size() == 0
                or aParameterList.get< real >( "lattice_displacement_lower_bound" ) >= aParameterList.get< real >( "lattice_displacement_upper_bound" ) )
        {
            return 0;
        }

        // One displacement per dimension for every control point
        uint tNumLatticeADVs = tLatticeCells.size();
        for ( uint iCells : tLatticeCells )
        {
            tNumLatticeADVs *= iCells + 1;
        }
        return tNumLatticeADVs;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Geometry::initialize_deformation()
    {
        uint tDimension = this->get_dimension();

        // Store the imported position of every vertex
        for ( uint iFacet = 0; iFacet < this->get_num_facets(); iFacet++ )
        {
            Vector< mtk::Vertex* > tVertices = this->get_facet( iFacet ).get_vertex_pointers();
            for ( mtk::Vertex* iVertex : tVertices )
            {
                auto* tVertex = static_cast< sdf::Facet_Vertex* >( iVertex );
                uint  tIndex  = tVertex->get_index();
                if ( tIndex >= mReferenceCoordinates.size() )
                {
                    mReferenceCoordinates.resize( tIndex + 1, Deformation_Point{ 0.0, 0.0, 0.0 } );
                }
                for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
                {
                    mReferenceCoordinates[ tIndex ][ iAxis ] = tVertex->get_coord( iAxis );
                }
            }
        }

        // Leave the imported vertices untouched if the variables do not ask for anything
        std::vector< real > tVariables = this->get_shape_variables();
        if ( mDependsOnADVs or tVariables != mDeformation.get_default_variables() )
        {
            this->update_vertex_coordinates();
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    std::vector< real > Surface_Mesh_Geometry::get_shape_variables()
    {
        std::vector< real > tVariables( mDeformation.get_num_variables() );
        for ( uint iVariable = 0; iVariable < tVariables.size(); iVariable++ )
        {
            tVariables[ iVariable ] = mADVHandler.get_variable( iVariable );
        }
        return tVariables;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Geometry::update_vertex_coordinates()
    {
        uint                tDimension = this->get_dimension();
        std::vector< real > tVariables = this->get_shape_variables();

        // Nothing to do if the surface is, and stays, as imported
        if ( not mIsDeformed and tVariables == mDeformation.get_default_variables() )
        {
            return;
        }
        mIsDeformed = true;

        // Move every vertex; vertices shared between facets are simply set more than once
        Matrix< DDRMat > tCoordinates( tDimension, 1 );
        for ( uint iFacet = 0; iFacet < this->get_num_facets(); iFacet++ )
        {
            Vector< mtk::Vertex* > tVertices = this->get_facet( iFacet ).get_vertex_pointers();
            for ( mtk::Vertex* iVertex : tVertices )
            {
                auto*             tVertex  = static_cast< sdf::Facet_Vertex* >( iVertex );
                Deformation_Point tCurrent = mDeformation.deform( mReferenceCoordinates[ tVertex->get_index() ], tVariables );
                for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
                {
                    tCoordinates( iAxis ) = tCurrent[ iAxis ];
                }
                tVertex->set_node_coords( tCoordinates );
            }
        }

        // Recompute the facet data (normal, center, bounding box, ...)
        for ( uint iFacet = 0; iFacet < this->get_num_facets(); iFacet++ )
        {
            this->get_facet( iFacet ).update_data();
        }

        // The vertices were moved without going through the object, so drop its cached facet search tree
        this->invalidate_bvh();
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Surface_Mesh_Geometry::get_determining_adv_ids()
    {
        Vector< sint > tAllIDs = mADVHandler.get_determining_adv_ids();
        Vector< sint > tADVIDs;
        for ( sint iID : tAllIDs )
        {
            if ( iID >= 0 )
            {
                tADVIDs.push_back( iID );
            }
        }
        return tADVIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

    Edge_Facet_Intersection Surface_Mesh_Geometry::find_intersected_facet(
            const Matrix< DDRMat >& aFirstParentCoordinates,
            const Matrix< DDRMat >& aSecondParentCoordinates,
            real                    aLocalCoordinate,
            uint&                   aFacetIndex )
    {
        uint tDimension = this->get_dimension();

        // Parent coordinates
        Deformation_Point tFirstParent  = { 0.0, 0.0, 0.0 };
        Deformation_Point tSecondParent = { 0.0, 0.0, 0.0 };
        for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
        {
            tFirstParent[ iAxis ]  = aFirstParentCoordinates( iAxis );
            tSecondParent[ iAxis ] = aSecondParentCoordinates( iAxis );
        }

        // Find the facet whose intersection with the parent edge is the given one: the local coordinate must match,
        // and the intersection must be inside of the facet. Both are measured by one score, so that round-off in the
        // given local coordinate or an intersection on a facet boundary still gives the best candidate.
        Edge_Facet_Intersection tBestIntersection( tDimension, tFirstParent, tFirstParent, {} );
        real                    tBestScore = MORIS_REAL_MAX;
        for ( uint iFacet = 0; iFacet < this->get_num_facets(); iFacet++ )
        {
            // Facet vertices
            std::array< Deformation_Point, 3 > tFacetVertices{};
            Vector< mtk::Vertex* >             tVertices = this->get_facet( iFacet ).get_vertex_pointers();
            for ( uint iVertex = 0; iVertex < tDimension; iVertex++ )
            {
                auto* tVertex = static_cast< sdf::Facet_Vertex* >( tVertices( iVertex ) );
                for ( uint iAxis = 0; iAxis < tDimension; iAxis++ )
                {
                    tFacetVertices[ iVertex ][ iAxis ] = tVertex->get_coord( iAxis );
                }
            }

            // Intersection with this facet
            Edge_Facet_Intersection tIntersection( tDimension, tFirstParent, tSecondParent, tFacetVertices );
            if ( tIntersection.mExists )
            {
                real tScore = std::abs( tIntersection.mLocalCoordinate - aLocalCoordinate )
                            + std::max( 0.0, -tIntersection.get_min_barycentric( tDimension ) );
                if ( tScore < tBestScore )
                {
                    tBestScore        = tScore;
                    tBestIntersection = tIntersection;
                    aFacetIndex       = iFacet;
                }
            }
        }

        // Only accept a facet that really is where the intersection was computed
        if ( tBestScore > 1e-6 )
        {
            tBestIntersection.mExists = false;
        }
        return tBestIntersection;
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Surface_Mesh_Geometry::get_dlocal_coordinate_dadvs(
            uint                           aFacetIndex,
            const Edge_Facet_Intersection& aIntersection )
    {
        uint                tDimension = this->get_dimension();
        std::vector< real > tVariables = this->get_shape_variables();
        Vector< sint >      tAllIDs    = mADVHandler.get_determining_adv_ids();

        // d xi / d variable = sum over the facet vertices of ( d xi / d vertex ) . ( d vertex / d variable )
        std::vector< real >              tDxiDVariables( tVariables.size(), 0.0 );
        std::vector< Deformation_Point > tVertexDerivatives;
        Vector< mtk::Vertex* >           tVertices = this->get_facet( aFacetIndex ).get_vertex_pointers();
        for ( uint iVertex = 0; iVertex < tDimension; iVertex++ )
        {
            mDeformation.deform( mReferenceCoordinates[ tVertices( iVertex )->get_index() ], tVariables, tVertexDerivatives );
            Deformation_Point tDxiDVertex = aIntersection.get_dxi_dvertex( iVertex );
            for ( uint iVariable = 0; iVariable < tVariables.size(); iVariable++ )
            {
                tDxiDVariables[ iVariable ] += deformation_dot( tDxiDVertex, tVertexDerivatives[ iVariable ] );
            }
        }

        // Keep the variables that are ADVs
        uint tNumADVs = 0;
        for ( sint iID : tAllIDs )
        {
            tNumADVs += ( iID >= 0 );
        }
        Matrix< DDRMat > tSensitivities( 1, tNumADVs );
        uint             tADVIndex = 0;
        for ( uint iVariable = 0; iVariable < tVariables.size(); iVariable++ )
        {
            if ( tAllIDs( iVariable ) >= 0 )
            {
                tSensitivities( tADVIndex++ ) = tDxiDVariables[ iVariable ];
            }
        }
        return tSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Surface_Mesh_Geometry::set_advs( sol::Dist_Vector* aADVs )
    {
        // Point the shape variables to the new ADV vector, then move the surface
        mADVHandler.set_advs( aADVs );
        this->update_vertex_coordinates();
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
        // The shape variables point into the primitive ADV vector, which the geometry engine has already updated at
        // this point, so only the surface needs to follow. The call to the handler is for shared ADVs (none so far).
        mADVHandler.import_advs( aOwnedADVs );
        if ( mDependsOnADVs )
        {
            this->update_vertex_coordinates();
        }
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
