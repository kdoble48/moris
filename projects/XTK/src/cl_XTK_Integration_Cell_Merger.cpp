/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_XTK_Integration_Cell_Merger.cpp
 *
 */

#include "cl_XTK_Integration_Cell_Merger.hpp"

#include <algorithm>
#include <cmath>
#include <map>

#include "cl_Communication_Tools.hpp"
#include "cl_GEN_Geometry_Engine.hpp"
#include "cl_MTK_Mesh_Core.hpp"
#include "cl_Tracer.hpp"
#include "cl_XTK_Cell_No_CM.hpp"
#include "cl_XTK_Cut_Integration_Mesh.hpp"

namespace moris::xtk
{
    namespace
    {
        // round-off in the distance to a plane, relative to the size of the background cell, and in the direction of a plane
        constexpr real gRoundOff = 1.0e-10;

        // smallest tetrahedron created by a merge, relative to the volume of the background cell
        constexpr real gSmallestVolume = 1.0e-9;
    }    // namespace

    // ----------------------------------------------------------------------------------

    Integration_Cell_Merger::Integration_Cell_Merger(
            Cut_Integration_Mesh* aCutIntegrationMesh,
            mtk::Mesh*            aBackgroundMesh,
            gen::Geometry_Engine* aGeometryEngine )
            : mCutIntegrationMesh( aCutIntegrationMesh )
            , mBackgroundMesh( aBackgroundMesh )
            , mGeometryEngine( aGeometryEngine )
    {
        MORIS_ERROR( aCutIntegrationMesh->get_spatial_dim() == 3, "Integration_Cell_Merger - Integration cells can only be merged in 3D." );
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::perform( const Facet_Based_Connectivity& aFacetConnectivity )
    {
        Tracer tTracer( "XTK", "Integration_Cell_Merger", "Merge integration cells" );

        this->collect_tets();
        const uint tNumTetsBefore = this->count_tets();

        this->collect_positions();
        this->collect_planes( aFacetConnectivity );
        this->merge_vertices();
        this->communicate();
        const uint tNumTetsAfter = this->count_tets();
        this->update_mesh();

        MORIS_LOG_INFO( "Merged %u integration cells into %u", tNumTetsBefore, tNumTetsAfter );
    }

    // ----------------------------------------------------------------------------------

    uint
    Integration_Cell_Merger::count_tets() const
    {
        const uint tNumTets = std::count_if( mTets.begin(), mTets.end(), [ this ]( const Tet& aTet ) {
            return aTet.mIsUsed and mCutIntegrationMesh->mIntegrationCellGroupsParentCell( aTet.mCellGroup )->get_owner() == par_rank();
        } );
        return sum_all( tNumTets );
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::collect_tets()
    {
        const uint tNumTets     = mCutIntegrationMesh->mControlledIgCells.size();
        const uint tNumVertices = mCutIntegrationMesh->mIntegrationVertices.size();

        mCoordinates.resize( tNumVertices );
        for ( uint iVertex = 0; iVertex < tNumVertices; iVertex++ )
        {
            const Matrix< DDRMat > tCoordinates = mCutIntegrationMesh->mIntegrationVertices( iVertex )->get_coords();
            mCoordinates( iVertex )             = { tCoordinates( 0 ), tCoordinates( 1 ), tCoordinates( 2 ) };
        }

        mTets.resize( tNumTets );
        mTetsAtVertex.resize( tNumVertices );
        mCellGroupSize.resize( mCutIntegrationMesh->mIntegrationCellGroups.size(), 0.0 );
        for ( uint iTet = 0; iTet < tNumTets; iTet++ )
        {
            const Vector< mtk::Vertex* > tVertices = mCutIntegrationMesh->mControlledIgCells( iTet )->get_vertex_pointers();
            MORIS_ERROR( tVertices.size() == 4, "Integration_Cell_Merger - Integration cell with %zu vertices, expected 4.", (size_t)tVertices.size() );

            const moris_index tCellIndex = mCutIntegrationMesh->mFirstControlledCellIndex + (moris_index)iTet;
            Tet&              tTet       = mTets( iTet );
            tTet.mBulkPhase              = mCutIntegrationMesh->mIntegrationCellBulkPhase( tCellIndex );
            tTet.mCellGroup              = mCutIntegrationMesh->mIntegrationCellToCellGroupIndex( tCellIndex )( 0 );
            for ( uint iVertex = 0; iVertex < 4; iVertex++ )
            {
                tTet.mVertices[ iVertex ] = tVertices( iVertex )->get_index();
                mTetsAtVertex( tTet.mVertices[ iVertex ] ).push_back( iTet );
            }
            mCellGroupSize( tTet.mCellGroup ) += this->compute_volume( tTet.mVertices );
        }

        for ( real& iSize : mCellGroupSize )
        {
            iSize = std::cbrt( iSize );
        }
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::collect_positions()
    {
        const uint tNumVertices = mTetsAtVertex.size();
        mPositions.resize( tNumVertices );
        mIsFixed.resize( tNumVertices, false );

        for ( uint iGroup = 0; iGroup < mCellGroupSize.size(); iGroup++ )
        {
            if ( mCellGroupSize( iGroup ) == 0.0 )
            {
                continue;    // not cut
            }

            const mtk::Cell*      tCell     = mCutIntegrationMesh->mIntegrationCellGroupsParentCell( iGroup );
            const mtk::Cell_Info* tCellInfo = tCell->get_cell_info();
            const bool            tIsOwned  = tCell->get_owner() == par_rank();

            // corners, edges, and sides of the background cell
            std::array< Matrix< IndexMat >, 3 > tEntities;
            for ( uint iRank = 0; iRank < 3; iRank++ )
            {
                tEntities[ iRank ] = mBackgroundMesh->get_entity_connected_to_entity_loc_inds(
                        tCell->get_index(), mtk::EntityRank::ELEMENT, mtk::get_entity_rank_from_index( iRank ) );
            }

            for ( mtk::Cell* iTet : mCutIntegrationMesh->mIntegrationCellGroups( iGroup )->mIgCellGroup )
            {
                for ( mtk::Vertex* iVertex : iTet->get_vertex_pointers() )
                {
                    const moris_index tVertex = iVertex->get_index();
                    if ( mPositions( tVertex ).size() > 0 and mPositions( tVertex ).back().mCellGroup == (moris_index)iGroup )
                    {
                        continue;    // already done
                    }

                    // sides of the background cell which the entity that the vertex descends from belongs to
                    uint              tSides = 0;
                    const moris_index tRank  = mCutIntegrationMesh->mIgVertexParentEntityRank( tVertex );
                    if ( tRank < 3 )
                    {
                        const Matrix< IndexMat >& tEntitiesOfRank = tEntities[ tRank ];
                        const moris_index*        tEntity         = std::find( tEntitiesOfRank.data(), tEntitiesOfRank.data() + tEntitiesOfRank.numel(), mCutIntegrationMesh->mIgVertexParentEntityIndex( tVertex ) );
                        const moris_index         tOrdinal        = tEntity - tEntitiesOfRank.data();
                        MORIS_ERROR( tOrdinal < (moris_index)tEntitiesOfRank.numel(),
                                "Integration_Cell_Merger::collect_positions() - Vertex %d does not descend from an entity of background cell %d.",
                                tVertex,
                                tCell->get_index() );
                        for ( uint iSide = 0; iSide < tCellInfo->get_num_facets(); iSide++ )
                        {
                            if ( tCellInfo->is_entity_connected_to_facet( iSide, tOrdinal, tRank ) )
                            {
                                tSides |= 1u << iSide;
                            }
                        }
                    }
                    mPositions( tVertex ).push_back( { (moris_index)iGroup, tSides } );
                    mIsFixed( tVertex ) = mIsFixed( tVertex ) or not tIsOwned;
                }
            }
        }
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::collect_planes( const Facet_Based_Connectivity& aFacetConnectivity )
    {
        mPlanes.resize( mTetsAtVertex.size() );

        for ( uint iFacet = 0; iFacet < aFacetConnectivity.mFacetToCell.size(); iFacet++ )
        {
            // facets between two phases
            const Vector< mtk::Cell* >& tCells = aFacetConnectivity.mFacetToCell( iFacet );
            if ( tCells.size() < 2
                    or mCutIntegrationMesh->mIntegrationCellBulkPhase( tCells( 0 )->get_index() )
                               == mCutIntegrationMesh->mIntegrationCellBulkPhase( tCells( 1 )->get_index() ) )
            {
                continue;
            }

            const Vector< mtk::Vertex* >& tVertices = aFacetConnectivity.mFacetVertices( iFacet );
            const Point&                  tA        = mCoordinates( tVertices( 0 )->get_index() );
            const Point&                  tB        = mCoordinates( tVertices( 1 )->get_index() );
            const Point&                  tC        = mCoordinates( tVertices( 2 )->get_index() );

            Plane tPlane = {
                ( tB[ 1 ] - tA[ 1 ] ) * ( tC[ 2 ] - tA[ 2 ] ) - ( tB[ 2 ] - tA[ 2 ] ) * ( tC[ 1 ] - tA[ 1 ] ),
                ( tB[ 2 ] - tA[ 2 ] ) * ( tC[ 0 ] - tA[ 0 ] ) - ( tB[ 0 ] - tA[ 0 ] ) * ( tC[ 2 ] - tA[ 2 ] ),
                ( tB[ 0 ] - tA[ 0 ] ) * ( tC[ 1 ] - tA[ 1 ] ) - ( tB[ 1 ] - tA[ 1 ] ) * ( tC[ 0 ] - tA[ 0 ] ),
                0.0
            };
            const real tTwiceArea = std::sqrt( tPlane[ 0 ] * tPlane[ 0 ] + tPlane[ 1 ] * tPlane[ 1 ] + tPlane[ 2 ] * tPlane[ 2 ] );
            const real tSize      = mCellGroupSize( mCutIntegrationMesh->mIntegrationCellToCellGroupIndex( tCells( 0 )->get_index() )( 0 ) );

            // a facet without an area has no direction, but its vertices are on an interface
            const bool tHasArea = tTwiceArea > 1.0e-10 * tSize * tSize;

            // flat now, but bent by the next design
            const bool tCanBend = std::any_of( tVertices.begin(), tVertices.end(), [ this ]( const mtk::Vertex* aVertex ) {
                return mGeometryEngine->is_on_bending_interface( aVertex->get_index() );
            } );
            if ( tHasArea )
            {
                for ( uint iDim = 0; iDim < 3; iDim++ )
                {
                    tPlane[ iDim ] /= tTwiceArea;
                    tPlane[ 3 ] += tPlane[ iDim ] * tA[ iDim ];
                }
            }

            for ( mtk::Vertex* iVertex : tVertices )
            {
                Vector< Plane >& tPlanes = mPlanes( iVertex->get_index() );

                // planes through the same vertex are the same if they have the same direction
                const bool tIsKnown = std::any_of( tPlanes.begin(), tPlanes.end(), [ &tPlane ]( const Plane& aPlane ) {
                    // compare the directions themselves, because their cosine does not change to first order in the angle
                    const real tSign = aPlane[ 0 ] * tPlane[ 0 ] + aPlane[ 1 ] * tPlane[ 1 ] + aPlane[ 2 ] * tPlane[ 2 ] < 0.0 ? -1.0 : 1.0;
                    return std::hypot( aPlane[ 0 ] - tSign * tPlane[ 0 ], aPlane[ 1 ] - tSign * tPlane[ 1 ], aPlane[ 2 ] - tSign * tPlane[ 2 ] ) < gRoundOff;
                } );
                if ( tHasArea and not tIsKnown )
                {
                    tPlanes.push_back( tPlane );
                }
                if ( not tHasArea or tCanBend )
                {
                    mIsFixed( iVertex->get_index() ) = true;
                }
            }
        }
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::merge_vertices()
    {
        const uint     tNumVertices = mTetsAtVertex.size();
        Vector< bool > tIsToCheck( tNumVertices, true );

        // moving a vertex can make room for its neighbors, so try these again
        for ( bool tAnyMoved = true; tAnyMoved; )
        {
            // vertices on edges and sides of the background cells first, and vertices with few tetrahedra first
            Vector< std::pair< int, moris_index > > tOrder;
            for ( uint iVertex = 0; iVertex < tNumVertices; iVertex++ )
            {
                if ( tIsToCheck( iVertex ) and not mIsFixed( iVertex ) and mTetsAtVertex( iVertex ).size() > 0 )
                {
                    const int tRank = mCutIntegrationMesh->mIgVertexParentEntityRank( iVertex );
                    tOrder.push_back( { 1000 * tRank + (int)mTetsAtVertex( iVertex ).size(), iVertex } );
                }
            }
            std::sort( tOrder.begin(), tOrder.end() );

            std::fill( tIsToCheck.begin(), tIsToCheck.end(), false );
            tAnyMoved = false;
            for ( const auto& [ tPriority, tVertex ] : tOrder )
            {
                const Vector< moris_index > tNeighbors = this->get_neighbors( tVertex );
                for ( moris_index iNeighbor : tNeighbors )
                {
                    if ( this->is_allowed( tVertex, iNeighbor ) )
                    {
                        this->move_vertex( tVertex, iNeighbor );
                        for ( moris_index iOther : tNeighbors )
                        {
                            tIsToCheck( iOther ) = true;
                        }
                        tAnyMoved = true;
                        break;
                    }
                }
            }
        }
    }

    // ----------------------------------------------------------------------------------

    Vector< moris_index >
    Integration_Cell_Merger::get_neighbors( moris_index aVertex ) const
    {
        Vector< moris_index > tAll;
        tAll.reserve( 3 * mTetsAtVertex( aVertex ).size() );
        for ( moris_index iTet : mTetsAtVertex( aVertex ) )
        {
            for ( moris_index iVertex : mTets( iTet ).mVertices )
            {
                if ( iVertex != aVertex )
                {
                    tAll.push_back( iVertex );
                }
            }
        }
        std::sort( tAll.begin(), tAll.end() );

        // number of tetrahedra in between, distance, and index of each neighbor
        Vector< std::pair< std::pair< int, real >, moris_index > > tCandidates;
        for ( uint iStart = 0, iEnd = 0; iStart < tAll.size(); iStart = iEnd )
        {
            while ( iEnd < tAll.size() and tAll( iEnd ) == tAll( iStart ) )
            {
                iEnd++;
            }
            real tDistance = 0.0;
            for ( uint iDim = 0; iDim < 3; iDim++ )
            {
                tDistance += std::pow( mCoordinates( tAll( iStart ) )[ iDim ] - mCoordinates( aVertex )[ iDim ], 2 );
            }
            tCandidates.push_back( { { -(int)( iEnd - iStart ), tDistance }, tAll( iStart ) } );
        }
        std::sort( tCandidates.begin(), tCandidates.end() );

        Vector< moris_index > tNeighbors( tCandidates.size() );
        std::transform( tCandidates.begin(), tCandidates.end(), tNeighbors.begin(), []( const auto& aCandidate ) { return aCandidate.second; } );
        return tNeighbors;
    }

    // ----------------------------------------------------------------------------------

    bool
    Integration_Cell_Merger::is_allowed( moris_index aFrom, moris_index aTo ) const
    {
        // stay on the sides of all background cells around the vertex
        real tSize = MORIS_REAL_MAX;
        for ( const Position& iFrom : mPositions( aFrom ) )
        {
            const Vector< Position >& tPositions = mPositions( aTo );
            if ( std::none_of( tPositions.begin(), tPositions.end(), [ &iFrom ]( const Position& aPosition ) {
                     return aPosition.mCellGroup == iFrom.mCellGroup and ( aPosition.mSides & iFrom.mSides ) == iFrom.mSides;
                 } ) )
            {
                return false;
            }
            tSize = std::min( tSize, mCellGroupSize( iFrom.mCellGroup ) );
        }

        if ( mPlanes( aFrom ).size() > 0 )
        {
            // stay on the interface
            for ( const Plane& iPlane : mPlanes( aFrom ) )
            {
                const Point& tPoint = mCoordinates( aTo );
                if ( std::abs( iPlane[ 0 ] * tPoint[ 0 ] + iPlane[ 1 ] * tPoint[ 1 ] + iPlane[ 2 ] * tPoint[ 2 ] - iPlane[ 3 ] ) > gRoundOff * tSize )
                {
                    return false;
                }
            }

            // a vertex between several phases stays between them
            for ( moris_index iTet : mTetsAtVertex( aFrom ) )
            {
                const Vector< moris_index >& tTets = mTetsAtVertex( aTo );
                if ( std::none_of( tTets.begin(), tTets.end(), [ & ]( moris_index aTet ) { return mTets( aTet ).mBulkPhase == mTets( iTet ).mBulkPhase; } ) )
                {
                    return false;
                }
            }
        }

        // no remaining tetrahedron is turned inside out
        const real tSmallestVolume = gSmallestVolume * tSize * tSize * tSize;
        bool       tAnyRemains     = false;
        for ( moris_index iTet : mTetsAtVertex( aFrom ) )
        {
            std::array< moris_index, 4 > tVertices = mTets( iTet ).mVertices;
            if ( std::find( tVertices.begin(), tVertices.end(), aTo ) != tVertices.end() )
            {
                continue;
            }
            const real tVolumeBefore = this->compute_volume( tVertices );
            std::replace( tVertices.begin(), tVertices.end(), aFrom, aTo );
            const real tVolume = this->compute_volume( tVertices );
            if ( tVolume <= 0.0 or tVolume < std::min( tSmallestVolume, 0.5 * tVolumeBefore ) )
            {
                return false;
            }
            tAnyRemains = true;
        }
        return tAnyRemains and this->keeps_single_interface_facets( aFrom, aTo );
    }

    // ----------------------------------------------------------------------------------

    bool
    Integration_Cell_Merger::keeps_single_interface_facets( moris_index aFrom, moris_index aTo ) const
    {
        // the facets around the target are the only ones that can come to an interface
        if ( mPlanes( aTo ).size() == 0 and not mIsFixed( aTo ) )
        {
            return true;
        }

        // tetrahedra around the target after the move, starting with the ones that change
        Vector< std::pair< moris_index, std::array< moris_index, 4 > > > tTets;
        for ( moris_index iTet : mTetsAtVertex( aFrom ) )
        {
            std::array< moris_index, 4 > tVertices = mTets( iTet ).mVertices;
            if ( std::find( tVertices.begin(), tVertices.end(), aTo ) == tVertices.end() )
            {
                std::replace( tVertices.begin(), tVertices.end(), aFrom, aTo );
                tTets.push_back( { iTet, tVertices } );
            }
        }
        const uint tNumChanged = tTets.size();
        for ( moris_index iTet : mTetsAtVertex( aTo ) )
        {
            const std::array< moris_index, 4 >& tVertices = mTets( iTet ).mVertices;
            if ( std::find( tVertices.begin(), tVertices.end(), aFrom ) == tVertices.end() )
            {
                tTets.push_back( { iTet, tVertices } );
            }
        }

        for ( uint iChanged = 0; iChanged < tNumChanged; iChanged++ )
        {
            const auto& [ tTet, tVertices ] = tTets( iChanged );

            Vector< moris_index > tOtherPhases;
            for ( uint iOpposite = 0; iOpposite < 4; iOpposite++ )
            {
                std::array< moris_index, 3 > tFacet;
                std::copy_if( tVertices.begin(), tVertices.end(), tFacet.begin(), [ tOpposite = tVertices[ iOpposite ] ]( moris_index aVertex ) { return aVertex != tOpposite; } );

                // phase on the other side of the facet
                const auto tFindPhase = [ &, tIndex = tTet ]( moris_index aTet, const std::array< moris_index, 4 >& aVertices ) {
                    const bool tIsNeighbor = aTet != tIndex and std::all_of( tFacet.begin(), tFacet.end(), [ &aVertices ]( moris_index aVertex ) {
                        return std::find( aVertices.begin(), aVertices.end(), aVertex ) != aVertices.end();
                    } );
                    if ( tIsNeighbor and mTets( aTet ).mBulkPhase != mTets( tIndex ).mBulkPhase )
                    {
                        tOtherPhases.push_back( mTets( aTet ).mBulkPhase );
                    }
                };
                if ( tVertices[ iOpposite ] == aTo )
                {
                    for ( moris_index iTet : mTetsAtVertex( tFacet[ 0 ] ) )
                    {
                        tFindPhase( iTet, mTets( iTet ).mVertices );
                    }
                }
                else
                {
                    for ( const auto& [ iTet, iVertices ] : tTets )
                    {
                        tFindPhase( iTet, iVertices );
                    }
                }
            }

            std::sort( tOtherPhases.begin(), tOtherPhases.end() );
            if ( std::adjacent_find( tOtherPhases.begin(), tOtherPhases.end() ) != tOtherPhases.end() )
            {
                return false;
            }
        }
        return true;
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::move_vertex( moris_index aFrom, moris_index aTo )
    {
        for ( moris_index iTet : mTetsAtVertex( aFrom ) )
        {
            Tet& tTet = mTets( iTet );
            if ( std::find( tTet.mVertices.begin(), tTet.mVertices.end(), aTo ) == tTet.mVertices.end() )
            {
                std::replace( tTet.mVertices.begin(), tTet.mVertices.end(), aFrom, aTo );
                mTetsAtVertex( aTo ).push_back( iTet );
                continue;
            }

            // the tetrahedron is between the two vertices
            tTet.mIsUsed = false;
            for ( moris_index iVertex : tTet.mVertices )
            {
                if ( iVertex != aFrom )
                {
                    Vector< moris_index >& tTets = mTetsAtVertex( iVertex );
                    tTets.data().erase( std::find( tTets.begin(), tTets.end(), iTet ) );
                }
            }
        }
        mTetsAtVertex( aFrom ).clear();

        // the vertex is now also part of the interface around the removed one
        for ( const Plane& iPlane : mPlanes( aFrom ) )
        {
            if ( std::find( mPlanes( aTo ).begin(), mPlanes( aTo ).end(), iPlane ) == mPlanes( aTo ).end() )
            {
                mPlanes( aTo ).push_back( iPlane );
            }
        }
    }

    // ----------------------------------------------------------------------------------

    real
    Integration_Cell_Merger::compute_volume( const std::array< moris_index, 4 >& aVertices ) const
    {
        const Point& tOrigin = mCoordinates( aVertices[ 0 ] );
        real         tEdges[ 3 ][ 3 ];
        for ( uint iEdge = 0; iEdge < 3; iEdge++ )
        {
            for ( uint iDim = 0; iDim < 3; iDim++ )
            {
                tEdges[ iEdge ][ iDim ] = mCoordinates( aVertices[ iEdge + 1 ] )[ iDim ] - tOrigin[ iDim ];
            }
        }
        return ( tEdges[ 0 ][ 0 ] * ( tEdges[ 1 ][ 1 ] * tEdges[ 2 ][ 2 ] - tEdges[ 1 ][ 2 ] * tEdges[ 2 ][ 1 ] )
                       - tEdges[ 0 ][ 1 ] * ( tEdges[ 1 ][ 0 ] * tEdges[ 2 ][ 2 ] - tEdges[ 1 ][ 2 ] * tEdges[ 2 ][ 0 ] )
                       + tEdges[ 0 ][ 2 ] * ( tEdges[ 1 ][ 0 ] * tEdges[ 2 ][ 1 ] - tEdges[ 1 ][ 1 ] * tEdges[ 2 ][ 0 ] ) )
             / 6.0;
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::communicate()
    {
        if ( par_size() == 1 )
        {
            return;
        }

        const Matrix< IdMat >             tCommTable     = mCutIntegrationMesh->get_communication_table();
        std::map< moris_id, moris_index > tProcToOrdinal = mCutIntegrationMesh->get_communication_map();
        const uint                        tNumProcs      = tCommTable.numel();

        // tetrahedra of each cut background cell, in the order of its cell group
        const auto tGetTets = [ this ]( moris_index aGroup ) {
            Vector< moris_index > tTets;
            for ( mtk::Cell* iCell : mCutIntegrationMesh->mIntegrationCellGroups( aGroup )->mIgCellGroup )
            {
                tTets.push_back( iCell->get_index() - mCutIntegrationMesh->mFirstControlledCellIndex );
            }
            return tTets;
        };

        // ask the owners of the cut background cells
        Vector< Vector< moris_index > > tGroups( tNumProcs );
        for ( uint iGroup = 0; iGroup < mCellGroupSize.size(); iGroup++ )
        {
            if ( mCellGroupSize( iGroup ) != 0.0 )
            {
                const moris_id tOwner = mCutIntegrationMesh->mIntegrationCellGroupsParentCell( iGroup )->get_owner();
                if ( tOwner != par_rank() )
                {
                    tGroups( tProcToOrdinal.at( tOwner ) ).push_back( iGroup );
                }
            }
        }
        Vector< Matrix< IdMat > > tRequests( tNumProcs );
        for ( uint iProc = 0; iProc < tNumProcs; iProc++ )
        {
            tRequests( iProc ).set_size( tGroups( iProc ).size(), 1 );
            for ( uint iGroup = 0; iGroup < tGroups( iProc ).size(); iGroup++ )
            {
                tRequests( iProc )( iGroup ) = mCutIntegrationMesh->mIntegrationCellGroupsParentCell( tGroups( iProc )( iGroup ) )->get_id();
            }
        }
        Vector< Matrix< IdMat > > tReceivedRequests;
        communicate_mats( tCommTable, tRequests, tReceivedRequests );

        // answer with the number of tetrahedra per background cell, and the vertex IDs and the bulk phase of each tetrahedron
        Vector< Matrix< IdMat > > tNumTets( tNumProcs );
        Vector< Matrix< IdMat > > tTets( tNumProcs );
        for ( uint iProc = 0; iProc < tNumProcs; iProc++ )
        {
            Vector< moris_id > tData;
            tNumTets( iProc ).set_size( tReceivedRequests( iProc ).numel(), 1 );
            for ( uint iRequest = 0; iRequest < tReceivedRequests( iProc ).numel(); iRequest++ )
            {
                const moris_index tCell = mBackgroundMesh->get_loc_entity_ind_from_entity_glb_id( tReceivedRequests( iProc )( iRequest ), mtk::EntityRank::ELEMENT );

                tNumTets( iProc )( iRequest ) = 0;
                for ( moris_index iTet : tGetTets( mCutIntegrationMesh->mParentCellCellGroupIndex( tCell ) ) )
                {
                    if ( mTets( iTet ).mIsUsed )
                    {
                        for ( moris_index iVertex : mTets( iTet ).mVertices )
                        {
                            tData.push_back( mCutIntegrationMesh->mIntegrationVertices( iVertex )->get_id() );
                        }
                        tData.push_back( mTets( iTet ).mBulkPhase );
                        tNumTets( iProc )( iRequest )++;
                    }
                }
            }
            tTets( iProc ).set_size( tData.size(), 1 );
            std::copy( tData.begin(), tData.end(), tTets( iProc ).data() );
        }
        Vector< Matrix< IdMat > > tReceivedNumTets;
        Vector< Matrix< IdMat > > tReceivedTets;
        communicate_mats( tCommTable, tNumTets, tReceivedNumTets );
        communicate_mats( tCommTable, tTets, tReceivedTets );

        // none of the tetrahedra in these background cells was changed, so there are enough to be overwritten
        for ( uint iProc = 0; iProc < tNumProcs; iProc++ )
        {
            uint tPosition = 0;
            for ( uint iGroup = 0; iGroup < tGroups( iProc ).size(); iGroup++ )
            {
                const Vector< moris_index > tTetsInGroup = tGetTets( tGroups( iProc )( iGroup ) );
                const uint                  tNumReceived = tReceivedNumTets( iProc )( iGroup );
                MORIS_ERROR( tNumReceived <= tTetsInGroup.size(),
                        "Integration_Cell_Merger::communicate() - Background cell is cut into fewer tetrahedra than on the processor that owns it." );

                for ( uint iTet = 0; iTet < tTetsInGroup.size(); iTet++ )
                {
                    Tet& tTet    = mTets( tTetsInGroup( iTet ) );
                    tTet.mIsUsed = iTet < tNumReceived;
                    if ( tTet.mIsUsed )
                    {
                        for ( moris_index& iVertex : tTet.mVertices )
                        {
                            iVertex = mCutIntegrationMesh->get_loc_entity_ind_from_entity_glb_id( tReceivedTets( iProc )( tPosition++ ), mtk::EntityRank::NODE );
                        }
                        tTet.mBulkPhase = tReceivedTets( iProc )( tPosition++ );
                    }
                }
            }
        }
    }

    // ----------------------------------------------------------------------------------

    void
    Integration_Cell_Merger::update_mesh()
    {
        Cut_Integration_Mesh& tMesh           = *mCutIntegrationMesh;
        const moris_index     tFirstCellIndex = tMesh.mFirstControlledCellIndex;

        // close the gaps between the remaining tetrahedra
        moris_index tNumTets = 0;
        for ( uint iTet = 0; iTet < mTets.size(); iTet++ )
        {
            if ( not mTets( iTet ).mIsUsed )
            {
                continue;
            }

            Vector< mtk::Vertex* > tVertices( 4 );
            for ( uint iVertex = 0; iVertex < 4; iVertex++ )
            {
                tVertices( iVertex ) = tMesh.mIntegrationVertices( mTets( iTet ).mVertices[ iVertex ] );
            }

            const moris_index                 tCellIndex = tFirstCellIndex + tNumTets;
            std::shared_ptr< Cell_XTK_No_CM > tCell      = tMesh.mControlledIgCells( iTet );
            tCell->set_index( tCellIndex );
            tCell->set_id( tCellIndex + 1 );
            tCell->set_vertex_pointers( tVertices );

            tMesh.mControlledIgCells( tNumTets )                 = tCell;
            tMesh.mIntegrationCells( tCellIndex )                = tCell.get();
            tMesh.mIntegrationCellBulkPhase( tCellIndex )        = mTets( iTet ).mBulkPhase;
            tMesh.mIntegrationCellToCellGroupIndex( tCellIndex ) = { mTets( iTet ).mCellGroup };
            tNumTets++;
        }

        // the background cells look up their tetrahedra by position, so fill the groups before the removed ones are deleted
        for ( uint iGroup = 0; iGroup < mCellGroupSize.size(); iGroup++ )
        {
            if ( mCellGroupSize( iGroup ) != 0.0 )
            {
                *tMesh.mIntegrationCellGroups( iGroup ) = IG_Cell_Group();
            }
        }
        for ( moris_index iTet = 0; iTet < tNumTets; iTet++ )
        {
            const moris_index tCellIndex = tFirstCellIndex + iTet;
            tMesh.mIntegrationCellGroups( tMesh.mIntegrationCellToCellGroupIndex( tCellIndex )( 0 ) )->add_Cell( tMesh.mIntegrationCells( tCellIndex ) );
        }
        tMesh.mControlledIgCells.resize( tNumTets );
        tMesh.mIntegrationCells.resize( tFirstCellIndex + tNumTets );
        tMesh.mIntegrationCellBulkPhase.resize( tFirstCellIndex + tNumTets );
        tMesh.mIntegrationCellToCellGroupIndex.resize( tFirstCellIndex + tNumTets );

        // keep the vertices themselves, because the geometry engine refers to them by index, but not in the groups
        for ( uint iGroup = 0; iGroup < mCellGroupSize.size(); iGroup++ )
        {
            if ( mCellGroupSize( iGroup ) == 0.0 )
            {
                continue;
            }

            Vector< moris_index > tUsedVertices;
            for ( mtk::Cell* iCell : tMesh.mIntegrationCellGroups( iGroup )->mIgCellGroup )
            {
                for ( mtk::Vertex* iVertex : iCell->get_vertex_pointers() )
                {
                    tUsedVertices.push_back( iVertex->get_index() );
                }
            }
            std::sort( tUsedVertices.begin(), tUsedVertices.end() );

            IG_Vertex_Group& tOldGroup = *tMesh.mIntegrationVertexGroups( iGroup );
            IG_Vertex_Group  tNewGroup( tOldGroup.size() );
            for ( uint iVertex = 0; iVertex < tOldGroup.size(); iVertex++ )
            {
                const mtk::Vertex* tVertex = tOldGroup.get_vertex( iVertex );
                if ( std::binary_search( tUsedVertices.begin(), tUsedVertices.end(), tVertex->get_index() ) )
                {
                    tNewGroup.add_vertex( tVertex, tOldGroup.get_vertex_local_coords( tVertex->get_index() ) );
                }
            }
            tOldGroup = tNewGroup;
        }
    }
}    // namespace moris::xtk
