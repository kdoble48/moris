/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * UT_XTK_Decomposition_Data.cpp
 *
 */

#include "catch.hpp"

#include "cl_MTK_Vertex_XTK_Impl.hpp"
#include "cl_XTK_Decomposition_Data.hpp"

namespace moris::xtk
{
    TEST_CASE( "New nodes on different edges and faces of one cell", "[XTK][XTK_DECOMPOSITION_DATA]" )
    {
        mtk::Vertex_XTK tVertexA( 47928, 0, 0, nullptr );
        mtk::Vertex_XTK tVertexB( 52056, 1, 0, nullptr );
        mtk::Vertex_XTK tVertexC( 59770, 2, 0, nullptr );
        mtk::Vertex_XTK tVertexD( 59778, 3, 0, nullptr );

        // In a mesh with this many vertices, a pairing function for the two IDs of an edge does not fit into an integer. The Cantor
        // pairing function gives the first two edges the same number then.
        const Vector< Vector< mtk::Vertex* > > tEntities = {
            { &tVertexA, &tVertexB },
            { &tVertexC, &tVertexD },
            { &tVertexA, &tVertexC },
            { &tVertexA, &tVertexB, &tVertexC },
            { &tVertexA, &tVertexB, &tVertexD }
        };

        Decomposition_Data tData;
        tData.mHasSecondaryIdentifier = true;
        for ( mtk::EntityRank iRank : { mtk::EntityRank::ELEMENT, mtk::EntityRank::FACE, mtk::EntityRank::EDGE } )
        {
            Vector< moris_index > tRequests;
            for ( const Vector< mtk::Vertex* >& iVertices : tEntities )
            {
                const Secondary_Identifier tIdentifier = Decomposition_Data::get_secondary_identifier( iVertices );
                moris_index                tRequest    = MORIS_INDEX_MAX;
                CHECK_FALSE( tData.request_exists( 7, tIdentifier, iRank, tRequest ) );
                tRequests.push_back( tData.register_new_request( 7, tIdentifier, 0, iRank, Matrix< DDRMat >( 1, 3, 0.0 ) ) );
            }

            // Another cell or processor can list the vertices in another order
            for ( uint iEntity = 0; iEntity < tEntities.size(); iEntity++ )
            {
                Vector< mtk::Vertex* > tVertices = tEntities( iEntity );
                std::reverse( tVertices.begin(), tVertices.end() );
                moris_index tRequest = MORIS_INDEX_MAX;
                CHECK( tData.request_exists( 7, Decomposition_Data::get_secondary_identifier( tVertices ), iRank, tRequest ) );
                CHECK( tRequest == tRequests( iEntity ) );
            }
        }
    }
}    // namespace moris::xtk
