/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_HMR_balanced_decomposition.hpp
 *
 */

#pragma once

#include "moris_typedefs.hpp"
#include "cl_Vector.hpp"

namespace moris::hmr
{
    /**
     * Split of the coarsest background mesh into a grid of boxes, one box per processor.
     */
    struct Balanced_Decomposition
    {
        //! number of processors per dimension
        Vector< uint > mProcessorDimensions;

        //! element cuts per dimension: processor i owns elements mCuts( iDim )( i ) to mCuts( iDim )( i + 1 ) - 1
        Vector< Vector< uint > > mCuts;

        //! load of all elements, divided by the number of processors and by the largest load of a processor with its aura;
        //! 1 is a perfect balance without work on the aura
        real mEfficiency = 0.0;
    };

    //--------------------------------------------------------------------------------

    /**
     * Chooses the processor grid and the positions of its cuts such that the most loaded processor gets as little load
     * as possible, counting the work on its aura. The cuts run through the whole mesh, so every processor keeps the
     * neighbors of a uniform grid. Among grids that balance about equally well, the one with the smallest interface
     * between processors is taken.
     *
     * The result depends on the arguments only: processors that pass the same loads get the same decomposition.
     *
     * @param aNumElements number of elements per dimension; 1, 2 or 3 dimensions
     * @param aLoads load of each element, the first dimension runs fastest; must not be negative
     * @param aNumProcessors number of processors
     * @param aMinElementsPerProcessor smallest number of elements a processor may own in a dimension that is split
     * @param aAuraSize number of element layers around its own elements that a processor also works on
     * @return the decomposition; empty processor dimensions if the mesh is too coarse for the number of processors
     */
    Balanced_Decomposition compute_balanced_decomposition(
            const Vector< uint >& aNumElements,
            const Vector< real >& aLoads,
            uint                  aNumProcessors,
            uint                  aMinElementsPerProcessor,
            uint                  aAuraSize );
}    // namespace moris::hmr
