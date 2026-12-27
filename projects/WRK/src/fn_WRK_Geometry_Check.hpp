/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Geometry_Check.hpp
 *
 */

#pragma once

#include <map>
#include <string>

#include "cl_Vector.hpp"
#include "moris_typedefs.hpp"

namespace moris
{
    class Module_Parameter_Lists;
    namespace mtk
    {
        class Integration_Mesh;
    }
}    // namespace moris

namespace moris::wrk
{
    /**
     * What the cut mesh of the first design looks like.
     */
    struct Geometry_Summary
    {
        struct Set
        {
            std::string mName;
            bool        mIsBulk  = false;    // cells of a material, or a surface
            real        mMeasure = 0.0;      // bulk: volume in 3D and area in 2D; surface: area in 3D and length in 2D
        };

        uint                  mNumberOfDimensions = 0;
        std::map< uint, real > mPhases;    // volume, or area in 2D, of each bulk phase
        Vector< Set >         mSets;       // without ghost sets
        Vector< std::string > mFindings;   // likely mistakes
        std::string           mNote;       // what the check cannot see
    };

    /**
     * Parts of a geometry that are smaller than the background cells, so that the cut mesh does not have them.
     */
    struct Lost_Features
    {
        bool mIsSampled      = false;    // if the exact shape could be compared with the cut
        uint mEdges          = 0;        // background edges that cross the surface more often than the cut
        uint mUnseenCells    = 0;        // cells with a part of the shape that the cut does not have at all
        uint mChangedCells   = 0;        // cells where the cut joins or separates parts of the shape
    };

    /**
     * Describes the lost features of all geometries.
     *
     * @param aLostFeatures One entry for each geometry
     * @return One sentence for each geometry with lost features
     */
    Vector< std::string > describe_lost_features( const Vector< Lost_Features >& aLostFeatures );

    /**
     * Says which lost features the check cannot find.
     *
     * @param aLostFeatures One entry for each geometry
     * @return Text for the user
     */
    std::string describe_blind_spots( const Vector< Lost_Features >& aLostFeatures );

    /**
     * Measures all sets of a cut mesh, over all processors. Has to be called on all of them.
     *
     * @param aMesh Cut mesh
     * @return Measures, no findings yet
     */
    Geometry_Summary summarize_geometry( const mtk::Integration_Mesh& aMesh );

    /**
     * Finds terms and IQIs of the finite element model that act on nothing, and phases without any material.
     *
     * @param aSummary Measures of all sets
     * @param aFEMParameterLists FEM parameters
     * @return One description for each finding
     */
    Vector< std::string > find_empty_regions(
            const Geometry_Summary& aSummary,
            Module_Parameter_Lists& aFEMParameterLists );

    /**
     * Gets the phases that the finite element model has material in.
     *
     * @param aSummary Measures of all sets
     * @param aFEMParameterLists FEM parameters
     * @return Phases with a volume; all of them if the terms of the model do not name bulk sets
     */
    Vector< uint > get_material_phases(
            const Geometry_Summary& aSummary,
            Module_Parameter_Lists& aFEMParameterLists );

    /**
     * Writes the measures and findings as text.
     *
     * @param aSummary Measures and findings
     * @return Text with several lines
     */
    std::string print_geometry_summary( const Geometry_Summary& aSummary );
}    // namespace moris::wrk
