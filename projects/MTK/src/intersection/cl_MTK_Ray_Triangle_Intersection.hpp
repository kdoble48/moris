/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_MTK_Ray_Triangle_Intersection.hpp
 *
 */

#ifndef CL_MTK_RAY_TRIANGLE_INTERSECTION_HPP
#define CL_MTK_RAY_TRIANGLE_INTERSECTION_HPP

#include "cl_MTK_Ray_Intersection.hpp"

namespace moris::mtk
{
    /**
     * @brief Intersection of a ray with a flat three-node triangle in 3D.
     * @details With the triangle vertices p0, p1, p2, the target origin is p0 and the target span holds the two edges { p1 - p0, p2 - p0 } as columns.
     * The parametric coordinates follow the TRI3 interpolation function: ( zeta_0, zeta_1 ), with vertex 0 at (1,0), vertex 1 at (0,1) and vertex 2 at (0,0).
     */
    class Ray_Triangle_Intersection : public Ray_Intersection
    {
      public:
        /**
         * @param aTolerance distance (as a share of the triangle size) by which the hit may lie outside the triangle. The default only
         * covers round-off, so that rays through an edge that two triangles share do not slip through.
         */
        explicit Ray_Triangle_Intersection( real const aTolerance = 1.0e-10 )
                : Ray_Intersection( Geometry_Type::TRI, 3 )
                , mTolerance( aTolerance ){};

        ~Ray_Triangle_Intersection() override = default;

        void perform_raytracing() override;

        Matrix< DDRMat > get_intersection_parametric() const override;

        real get_signed_ray_length() const override;

      private:
        real mTolerance;
        real mZeta0           = 0.0;
        real mZeta1           = 0.0;
        real mSignedRayLength = 0.0;
    };

}    // namespace moris::mtk

#endif    // CL_MTK_RAY_TRIANGLE_INTERSECTION_HPP
