/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_XTK_Integration_Cell_Merger.hpp
 *
 */

#ifndef PROJECTS_XTK_SRC_XTK_CL_XTK_INTEGRATION_CELL_MERGER_HPP_
#define PROJECTS_XTK_SRC_XTK_CL_XTK_INTEGRATION_CELL_MERGER_HPP_

#include <array>
#include <utility>

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

namespace moris::mtk
{
    class Mesh;
}

namespace moris::gen
{
    class Geometry_Engine;
}

namespace moris::xtk
{
    class Cut_Integration_Mesh;
    struct Facet_Based_Connectivity;

    /**
     * Reduces the number of tetrahedra in the cut background cells. Vertices are moved onto one of their neighbors one after
     * another, which removes the tetrahedra between the two. A vertex may move if
     *
     *  - it stays on the faces and edges of the background cells it is on, so that every background cell stays filled and the
     *    tetrahedra of neighboring background cells still match,
     *  - it stays on the interfaces it is on, so only vertices in flat parts and on straight edges of an interface can move,
     *  - no geometry can bend the interface there, because each vertex then carries its own share of the shape sensitivities,
     *  - no tetrahedron gets a second facet on the interface to the same phase, because contact identifies a facet by its
     *    tetrahedron,
     *  - no tetrahedron is turned inside out.
     *
     * The interfaces and the volume of each phase do not change. The shape of the tetrahedra is not limited, because they only
     * carry integration points.
     *
     * Vertices next to background cells of another processor stay. The tetrahedra in these cells are copied from their owner.
     */
    class Integration_Cell_Merger
    {
      private:
        // one plane of an interface: normal and distance to the origin
        using Plane = std::array< real, 4 >;
        using Point = std::array< real, 3 >;

        // tetrahedron: vertices, bulk phase, and background cell
        struct Tet
        {
            std::array< moris_index, 4 > mVertices;
            moris_index                  mBulkPhase;
            moris_index                  mCellGroup;
            bool                         mIsUsed = true;
        };

        // background cell a vertex is in, and the sides of this cell the vertex is on (one bit per side)
        struct Position
        {
            moris_index mCellGroup;
            uint        mSides;
        };

        Cut_Integration_Mesh* mCutIntegrationMesh;
        mtk::Mesh*            mBackgroundMesh;
        gen::Geometry_Engine* mGeometryEngine;

        Vector< Tet >                   mTets;             // in the order of the controlled integration cells
        Vector< Point >                 mCoordinates;      // input: vertex index
        Vector< Vector< moris_index > > mTetsAtVertex;     // input: vertex index || output: indices into mTets
        Vector< Vector< Position > >    mPositions;        // input: vertex index
        Vector< Vector< Plane > >       mPlanes;           // input: vertex index || output: planes of the interfaces the vertex represents
        Vector< bool >                  mIsFixed;          // input: vertex index || output: whether the vertex has to stay
        Vector< real >                  mCellGroupSize;    // input: cell group index || output: edge length of a cube with the same volume

      public:
        Integration_Cell_Merger(
                Cut_Integration_Mesh* aCutIntegrationMesh,
                mtk::Mesh*            aBackgroundMesh,
                gen::Geometry_Engine* aGeometryEngine );

        /**
         * Merges the integration cells. The bulk phases have to be known, the IDs of the integration cells must not be assigned yet.
         *
         * @param aFacetConnectivity facets of the integration cells, out of date afterwards
         */
        void perform( const Facet_Based_Connectivity& aFacetConnectivity );

      private:
        void collect_tets();

        /**
         * number of remaining tetrahedra on all processors
         */
        uint count_tets() const;

        void collect_positions();

        void collect_planes( const Facet_Based_Connectivity& aFacetConnectivity );

        void merge_vertices();

        /**
         * neighbors of a vertex, in the order in which they are tried: the ones with the most tetrahedra in between first
         */
        Vector< moris_index > get_neighbors( moris_index aVertex ) const;

        bool is_allowed( moris_index aFrom, moris_index aTo ) const;

        /**
         * Whether every tetrahedron still has at most one facet on the interface to each other phase after a vertex has moved.
         */
        bool keeps_single_interface_facets( moris_index aFrom, moris_index aTo ) const;

        void move_vertex( moris_index aFrom, moris_index aTo );

        real compute_volume( const std::array< moris_index, 4 >& aVertices ) const;

        /**
         * takes over the tetrahedra in background cells of other processors from their owners
         */
        void communicate();

        /**
         * writes the remaining tetrahedra to the integration mesh
         */
        void update_mesh();
    };
}    // namespace moris::xtk

#endif /* PROJECTS_XTK_SRC_XTK_CL_XTK_INTEGRATION_CELL_MERGER_HPP_ */
