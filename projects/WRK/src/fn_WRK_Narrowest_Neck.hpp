/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Narrowest_Neck.hpp
 *
 */

#pragma once

#include <array>
#include <string>

#include "cl_Vector.hpp"
#include "fn_WRK_Wall_Thickness.hpp"
#include "moris_typedefs.hpp"

namespace moris::mtk
{
    class Integration_Mesh;
}

namespace moris::wrk
{
    /**
     * A piece of the material of a phase.
     */
    struct Material_Cell
    {
        uint                            mPhase = 0;
        Vector< std::array< real, 3 > > mCorners;    // 3 of a triangle in 2D, 4 of a tetrahedron in 3D, or all of a box along the axes
    };

    /**
     * How a phase holds together.
     */
    struct Narrowest_Neck
    {
        uint                  mPhase  = 0;
        uint                  mPieces = 0;                 // parts of the phase that do not touch each other
        real                  mCells  = MORIS_REAL_MAX;    // width of the narrowest neck, in background cells
        real                  mWidth  = MORIS_REAL_MAX;    // the same width
        std::array< real, 3 > mPosition{};                 // a point in the middle of it
        bool                  mIsAtSide = false;           // whether a side of the domain bounds the neck. At a symmetry plane, the whole neck is twice as wide.
        real                  mSamples  = 0.0;             // number of sample points, if they are too many and nothing was measured
    };

    /**
     * Gets the material of phases from the bulk sets of a cut mesh, for the clusters of this processor.
     *
     * @param aMesh Cut mesh
     * @param aPhases Bulk phases
     * @return Cells and pieces of cells
     */
    Vector< Material_Cell > get_material_cells(
            const mtk::Integration_Mesh& aMesh,
            const Vector< uint >&        aPhases );

    /**
     * Finds the narrowest place that holds each phase together. Think of a layer that is taken off the whole surface. The thickness
     * at which the phase first falls into two is half the width of its narrowest neck. In contrast to a thin wall, a neck
     * can be as thick as its surroundings in one direction. An arm or a wall of even width is no neck.
     *
     * The phase is sampled at four points per cell in each direction, so a width can come out up to about half a cell too small.
     * Sides of the domain count as surface. With too many sample points for the memory, nothing is measured.
     * Has to be called on all processors.
     *
     * @param aFacets Surface pieces of this processor, see get_wall_facets()
     * @param aCells Material of this processor
     * @param aPhases Bulk phases
     * @param aNumberOfDimensions 2 or 3
     * @param aMaximumCells Width in background cells up to which necks are looked for
     * @return One entry for each phase, the same on all processors
     */
    Vector< Narrowest_Neck > find_narrowest_necks(
            const Vector< Wall_Facet >&    aFacets,
            const Vector< Material_Cell >& aCells,
            const Vector< uint >&          aPhases,
            uint                           aNumberOfDimensions,
            real                           aMaximumCells );

    /**
     * Describes a neck that is too narrow, or a phase in several pieces.
     *
     * @param aNeck Narrowest neck of a phase
     * @param aNumberOfDimensions 2 or 3
     * @param aMinimumCells Number of cells that a neck needs
     * @return One or two sentences, empty if the phase holds together
     */
    std::string describe_neck(
            const Narrowest_Neck& aNeck,
            uint                  aNumberOfDimensions,
            real                  aMinimumCells );
}    // namespace moris::wrk
