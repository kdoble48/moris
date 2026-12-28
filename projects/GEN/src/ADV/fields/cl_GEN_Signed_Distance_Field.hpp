/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Signed_Distance_Field.hpp
 *
 */

#pragma once

#include <memory>

#include "cl_GEN_Field_Discrete_Integration.hpp"
#include "cl_SDF_Object.hpp"
#include "cl_MTK_Mesh_Core.hpp"
#include "cl_Matrix.hpp"
#include "cl_Vector.hpp"

namespace moris::gen
{
    class Signed_Distance_Field : public Field_Discrete_Integration
    {

      private:
        std::string    mObjectPath;
        Vector< real > mObjectOffset = { 0, 0, 0 };
        real           mShift        = 0;
        Vector< std::string > mFaces;           // groups of facets to measure from, all facets with a sign if empty
        real                  mBand = 0.0;      // limit on the size of the values, 0 = none

        Matrix< DDRMat > mValues;

        // Object for evaluating the field at a point, only loaded if needed, and the positions of mFaces in its groups
        std::unique_ptr< sdf::Object > mObject;
        Vector< uint >                 mGroups;

      public:
        /**
         * Constructor
         *
         * @param aObjectPath Path to the object file
         * @param aObjectOffset Offset of the object
         * @param aSDFShift Value to add to the distance
         * @param aFaces Names of groups of facets. If there are any, the field is the distance to them, positive on both sides.
         * @param aBand Values are limited to this size, 0 for no limit
         * @param aName Name of this field, by default the path to the object file
         */
        Signed_Distance_Field( const std::string& aObjectPath,
                Vector< real >                    aObjectOffset,
                real                              aSDFShift = 0,
                Vector< std::string >             aFaces    = {},
                real                              aBand     = 0.0,
                std::string                       aName     = "" );

        /**
         * Given a node index, returns the field value.
         *
         * @param aNodeIndex Node index
         * @return Field value
         */
        real get_field_value( uint aNodeIndex ) override;

        /**
         * Returns the nodal value if it is available. Otherwise, computes the distance at the given coordinates. This
         * is the case during the initial mesh refinement, before the field knows about any mesh.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Node coordinates
         * @return Field value
         */
        real get_field_value(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates ) override;

        void evaluate_nodal_values();

        /**
         * Resets the nodal data for this signed distance field, evaluating the nodal values on the given mesh.
         *
         * @param aMesh New interpolation mesh for evaluating nodal values
         */
        void reset_nodal_data( mtk::Interpolation_Mesh* aMesh ) override;

        const Matrix< DDRMat >&
        get_dfield_dadvs( uint aNodeIndex ) override;

      private:
        /**
         * Computes the value of the field at a point from the object.
         */
        real compute_value( const Matrix< DDRMat >& aCoordinates );

        /**
         * Given a node index, evaluates the sensitivity of the field with respect to all of the
         * field variables. This is currently not implemented for a signed distance field.
         *
         * @param aNodeIndex Node index
         * @return Vector of sensitivities
         */
        const Matrix< DDRMat >&
        get_base_dfield_dadvs(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates )
        {
            MORIS_ERROR( false, "get_base_dfield_dadvs(), not implemented for a signed distance field" );
            return mValues;
        }
    };
}    // namespace moris::gen
