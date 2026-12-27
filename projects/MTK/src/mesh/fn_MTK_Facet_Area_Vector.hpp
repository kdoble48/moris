/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_MTK_Facet_Area_Vector.hpp
 *
 */

#pragma once

#include "cl_Matrix.hpp"
#include "fn_norm.hpp"
#include "linalg_typedefs.hpp"
#include "moris_typedefs.hpp"

namespace moris::mtk
{
    /**
     * @brief Vector normal to a line in 2D or a triangle in 3D, with the length or area of the facet as its norm.
     * The vertices of cut cells are ordered such that it points out of the cell.
     * @param aVertexCoordinates one column for each vertex
     */
    inline Matrix< DDRMat >
    facet_area_vector( Matrix< DDRMat > const &aVertexCoordinates )
    {
        Matrix< DDRMat > const &tX = aVertexCoordinates;

        if ( tX.n_rows() == 2 )
        {
            MORIS_ASSERT( tX.n_cols() == 2, "facet_area_vector: only implemented for lines in 2D" );

            return Matrix< DDRMat >( { { tX( 1, 1 ) - tX( 1, 0 ) }, { tX( 0, 0 ) - tX( 0, 1 ) } } );
        }

        MORIS_ASSERT( tX.n_rows() == 3 && tX.n_cols() == 3, "facet_area_vector: only implemented for triangles in 3D" );

        // half the cross product of the edges at the first vertex
        Matrix< DDRMat > tAreaVector( 3, 1 );
        for ( uint iDim = 0; iDim < 3; iDim++ )
        {
            uint const tJ = ( iDim + 1 ) % 3;
            uint const tK = ( iDim + 2 ) % 3;

            tAreaVector( iDim ) = 0.5 * ( ( tX( tJ, 1 ) - tX( tJ, 0 ) ) * ( tX( tK, 2 ) - tX( tK, 0 ) )    //
                                          - ( tX( tK, 1 ) - tX( tK, 0 ) ) * ( tX( tJ, 2 ) - tX( tJ, 0 ) ) );
        }
        return tAreaVector;
    }

    /**
     * @brief The vector scaled to length one, or zero if it has no length. Facets of cut cells can have collapsed
     * to a point or a line. They have no normal, and a zero vector makes sure that no ray from them hits anything.
     */
    inline Matrix< DDRMat >
    unit_vector_or_zero( Matrix< DDRMat > const &aVector )
    {
        real const tLength = norm( aVector );
        return tLength > 0.0 ? Matrix< DDRMat >( aVector / tLength ) : Matrix< DDRMat >( aVector.numel(), 1, 0.0 );
    }
}    // namespace moris::mtk
