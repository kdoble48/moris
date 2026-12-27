/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 * ------------------------------------------------------------------------------------
 *
 * cl_MTK_QuadraturePointMapper_Ray_ArborX.cpp
 *
 */

#include "cl_MTK_QuadraturePointMapper_Ray_ArborX.hpp"
#include "cl_Logger.hpp"
#include "cl_MTK_MappingResult.hpp"
#include "cl_MTK_QuadraturePointMapper_Ray_ArborX_Details.hpp"
#include "cl_Matrix.hpp"
#include "cl_MTK_Ray_Line_Intersection.hpp"
#include "cl_MTK_Ray_Triangle_Intersection.hpp"
#include "fn_join_horiz.hpp"
#include "moris_typedefs.hpp"
#include "cl_Tracer.hpp"

#include <memory>

namespace moris::mtk
{
    MappingResult QuadraturePointMapper_ArborX::map(
            moris_index             aSourceMeshIndex,
            Matrix< DDRMat > const &aParametricCoordinates,
            real                    aMaxNegativeRayLength,
            real                    aMaxPositiveRayLength ) const
    {
        Tracer                tTracer( "Quadrature Point Mapper", "Map", "Map Quadrature Points" );
        Surface_Mesh const    tSurfaceMesh = get_surface_meshes()( aSourceMeshIndex );
        Side_Set const *const tSideSet     = get_side_sets()( aSourceMeshIndex );

        // skip, if the side set is empty
        if ( tSideSet->get_num_clusters_on_set() == 0 )
        {
            MORIS_LOG_WARNING( "Side set '%s' is empty. Skipping it in Contact Detection", tSideSet->get_set_name().c_str() );
            return { aSourceMeshIndex, tSideSet->get_spatial_dim(), 0 };
        }

        // initialize the mapping result with the correct size and the parametric coordinates and normals on each cell
        MappingResult tMappingResult = initialize_source_points( aSourceMeshIndex, aParametricCoordinates );
        auto const    tBoxRayMap     = arborx::map_rays_to_boxes( tMappingResult, get_target_surface_meshes( aSourceMeshIndex ), aMaxNegativeRayLength, aMaxPositiveRayLength );

        // check the intersections of the rays with the target cells
        // since ArborX only tells which rays come close to the bounding box of a cell, we need to check the intersection with the actual cell (e.g. line segment)
        check_cell_intersections( tMappingResult, aMaxNegativeRayLength, aMaxPositiveRayLength, tBoxRayMap );

        return tMappingResult;
    }
    void QuadraturePointMapper_ArborX::check_cell_intersections(
            MappingResult                  &tMappingResult,
            real                            aMaxNegativeRayLength,
            real                            aMaxPositiveRayLength,
            arborx::cell_locator_map const &tBoxRayMap ) const
    {
        Tracer tTracer( "Quadrature Point Mapper", "Map", "Check Cell Intersections" );
        for ( auto const &[ tTargetMeshIndex, tTargetCells ] : tBoxRayMap )
        {
            Surface_Mesh const &tTargetMesh = get_surface_meshes()( tTargetMeshIndex );
            for ( auto const &[ tTargetCellIndex, tRayIndices ] : tTargetCells )
            {
                // get the basic information from the cell like the vertex coordinates and calculate the origin and direction of the cell facet
                // i.e. the line segment between the first and second vertex (2D) or the triangle (3D)
                Matrix< DDRMat > tTargetCellCoordinates = tTargetMesh.get_vertex_coordinates_of_cell( tTargetCellIndex );

                /* Because the segments will always be oriented in opposing directions (e.g. the vertices of each triangle will be ordered counter-clockwise),
                 * the parametric coordinate will also be measured in opposing directions.
                 *              2\
                 *              │  \  Source
                 *              │    \
                 *  Source      │      \
                 *  Param.      0────────1
                 *  Direction-- ──────────► xi
                 *
                 *
                 *  Target ---- ◄────────── xi
                 *  Param.      1────────0 --Segment Origin
                 *  Direction   │      /
                 *              │    /
                 *              │  /  Target
                 *              2/
                 */
                Matrix< DDRMat > const tTargetOrigin = tTargetCellCoordinates.get_column( 0 );
                Matrix< DDRMat >       tTargetSpan   = tTargetCellCoordinates.get_column( 1 ) - tTargetOrigin;

                // in 3D, the facets are triangles and the second edge from the first vertex completes the span
                bool const tIsTriangle = tTargetOrigin.n_rows() == 3;
                if ( tIsTriangle )
                {
                    MORIS_ASSERT( tTargetCellCoordinates.n_cols() == 3, "Contact detection in 3D is only implemented for triangles." );
                    tTargetSpan = join_horiz( tTargetSpan, Matrix< DDRMat >( tTargetCellCoordinates.get_column( 2 ) - tTargetOrigin ) );
                }

                std::unique_ptr< Ray_Intersection > const tIntersection =
                        tIsTriangle ? std::unique_ptr< Ray_Intersection >( std::make_unique< Ray_Triangle_Intersection >() )
                                    : std::unique_ptr< Ray_Intersection >( std::make_unique< Ray_Line_Intersection >( tTargetOrigin.n_rows() ) );

                Ray_Intersection &tRayIntersection = *tIntersection;
                tRayIntersection.set_target_origin( tTargetOrigin );
                tRayIntersection.set_target_span( tTargetSpan );
                for ( auto const &tRayIndex : tRayIndices )
                {
                    tRayIntersection.set_ray_origin( tMappingResult.mSourcePhysicalCoordinate.get_column( tRayIndex ) );
                    tRayIntersection.set_ray_direction( tMappingResult.mNormals.get_column( tRayIndex ) );
                    tRayIntersection.perform_raytracing();
                    if ( tRayIntersection.has_intersection()                                                               // check if the ray intersects the line segment or triangle
                            && tRayIntersection.get_signed_ray_length() > aMaxNegativeRayLength                            // check that the ray is not too long in the negative direction
                            && tRayIntersection.get_signed_ray_length() < aMaxPositiveRayLength                            //
                            && ( tRayIntersection.get_signed_ray_length() < tMappingResult.mSignedDistance( tRayIndex )    // check if the intersection is closer than the previous one
                                    || tMappingResult.mTargetCellIndices( tRayIndex ) == -1 ) )                            // or if the ray has not intersected anything before (initial distance is 0.0)
                    {
                        tMappingResult.mTargetParametricCoordinate.set_column( tRayIndex, tRayIntersection.get_intersection_parametric() );
                        tMappingResult.mTargetPhysicalCoordinate.set_column( tRayIndex, tRayIntersection.get_intersection_physical() );
                        tMappingResult.mSignedDistance( tRayIndex )       = tRayIntersection.get_signed_ray_length();
                        tMappingResult.mTargetSideSetIndices( tRayIndex ) = tTargetMeshIndex;
                        tMappingResult.mTargetCellIndices( tRayIndex )    = tTargetMesh.get_global_cell_index( tTargetCellIndex );
                        tMappingResult.mTargetClusterIndex( tRayIndex )   = tTargetMesh.get_cluster_of_cell( tTargetCellIndex );
                    }
                }
            }
        }
    }

    Vector< std::pair< moris_index, Surface_Mesh > > QuadraturePointMapper_ArborX::get_target_surface_meshes( moris_index aSourceMeshIndex ) const
    {
        Vector< std::pair< moris_index, Surface_Mesh > > tTargetSurfaceMeshes;
        for ( auto const &[ tSourceCandidateIndex, tTargetCandidateIndex ] : get_candidate_pairs() )
        {
            if ( tSourceCandidateIndex == aSourceMeshIndex )
            {
                tTargetSurfaceMeshes.push_back( { tTargetCandidateIndex, get_surface_meshes()( tTargetCandidateIndex ) } );
            }
        }
        return tTargetSurfaceMeshes;
    }

}    // namespace moris::mtk
