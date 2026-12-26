/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_OPT_Criteria_Interface.cpp
 *
 */

#include "cl_OPT_Criteria_Interface.hpp"

namespace moris::opt
{

    //--------------------------------------------------------------------------------------------------------------

    Vector< real > Criteria_Interface::get_criteria( Vector< real >& aNewADVs )
    {
        mEvaluated = false;

        Vector< real > tCriteria = this->perform( aNewADVs );

        if ( mCriteriaObserver )
        {
            mCriteriaObserver( tCriteria, aNewADVs );
        }

        return tCriteria;
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Criteria_Interface::get_dcriteria_dadv()
    {
        if ( !mInitializeOptimizationRestart )
        {
            if ( !mEvaluated )
            {
                mSensitivities = this->compute_dcriteria_dadv();
                mEvaluated     = true;
            }
        }
        return mSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------
    }
