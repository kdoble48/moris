/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Wall_Thickness.hpp
 *
 */

#pragma once

#include <array>
#include <string>

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

namespace moris::mtk
{
    class Integration_Mesh;
}

namespace moris::wrk
{
    /**
     * A piece of the surface of a phase: a line in 2D, or a triangle in 3D.
     */
    struct Wall_Facet
    {
        uint                                   mPhase = 0;
        std::array< std::array< real, 3 >, 3 > mCorners{};           // the first two in 2D
        std::array< real, 3 >                  mNormal{};            // unit vector, out of the phase
        real                                   mCellLength = 0.0;    // length of the background cell along the normal
        uint                                   mNeighbor   = MORIS_UINT_MAX;    // phase on the other side, MORIS_UINT_MAX at a side of the domain
    };

    /**
     * The walls of a phase that are thinner than a minimum.
     */
    struct Thin_Walls
    {
        uint                  mPhase       = 0;
        real                  mSurface     = 0.0;               // whole surface of the phase: area in 3D and length in 2D
        real                  mThinSurface = 0.0;               // part of the surface with a wall below the minimum
        real                  mCells       = MORIS_REAL_MAX;    // thinnest wall that was found, in background cells
        real                  mThickness   = MORIS_REAL_MAX;    // thickness of the same wall
        std::array< real, 3 > mPosition{};                      // point on the surface of the same wall
    };

    /**
     * Gets the number of cells that a wall needs across its thickness. With fewer than two cells, a level set loses parts of a
     * wall. With linear elements, a wall with fewer than four cells is much too stiff in bending.
     *
     * @param aOrder Polynomial order of the elements
     * @return Number of cells
     */
    real get_default_minimum_wall_cells( uint aOrder );

    /**
     * Gets the surfaces of phases from the interface and domain side sets of a cut mesh, for the clusters of this processor.
     *
     * @param aMesh Cut mesh
     * @param aPhases Bulk phases
     * @return Surface pieces
     */
    Vector< Wall_Facet > get_wall_facets(
            const mtk::Integration_Mesh& aMesh,
            const Vector< uint >&        aPhases );

    /**
     * Measures the walls of each phase, from the middle of each surface piece straight through the material to the opposite
     * surface. Two surfaces at more than 60 degrees to each other are a corner and no wall. Has to be called on all processors.
     * Slivers of surface that the cut leaves, together less than 5% of one side of a cell, do not count as a wall.
     * Only the material that is in the mesh can be measured, so a wall that the cut has lost completely is not found.
     *
     * @param aFacets Surface pieces of this processor
     * @param aPhases Bulk phases
     * @param aNumberOfDimensions 2 or 3
     * @param aMinimumCells Number of background cells that a wall needs across its thickness. Thicker walls are not measured.
     * @return One entry for each phase, the same on all processors
     */
    Vector< Thin_Walls > find_thin_walls(
            const Vector< Wall_Facet >& aFacets,
            const Vector< uint >&       aPhases,
            uint                        aNumberOfDimensions,
            real                        aMinimumCells );

    /**
     * Describes the thin walls of a phase.
     *
     * @param aWalls Thin walls of a phase
     * @param aNumberOfDimensions 2 or 3
     * @param aMinimumCells Number of cells that a wall needs
     * @param aShare Share of the surface that may have thinner walls
     * @return Two sentences, empty if no more than this share has thin walls
     */
    std::string describe_thin_walls(
            const Thin_Walls& aWalls,
            uint              aNumberOfDimensions,
            real              aMinimumCells,
            real              aShare = 0.0 );
}    // namespace moris::wrk
