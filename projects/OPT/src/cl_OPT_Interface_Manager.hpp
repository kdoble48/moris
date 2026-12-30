/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_OPT_Interface_Manager.hpp
 *
 */

#pragma once

#include "cl_OPT_Criteria_Interface.hpp"
#include "cl_Parameter_List.hpp"

namespace moris::opt
{
    class Interface_Manager : public Criteria_Interface
    {
      private:
        Vector< std::shared_ptr< Criteria_Interface > > mInterfaces;

        Matrix< DDUMat > mNumADVsPerInterface;
        Matrix< DDUMat > mNumCriteriaPerInterface;
        Matrix< DDSMat > mProcessorBoundaries;

        uint mNumInterfaces;

        bool mSharedADVs;
        bool mParallel;

      public:
        /**
         * Constructor
         */
        Interface_Manager(
                const Parameter_List&                           aParameterList,
                Vector< std::shared_ptr< Criteria_Interface > > aInterfaces );

        /**
         * Destructor
         */
        ~Interface_Manager() override
        {
        }

        /**
         * Sets the individual interfaces based on a cell of parameter lists
         */
        void set_interfaces();

        /**
         * Initializes the vectors of ADV values, lower bounds, and upper bounds
         *
         * @param aGlobalADVs Global ADVs
         * @param aGlobalLowerBounds Global lower bounds
         * @param aGlobalUpperBounds Global upper bounds
         */
        void initialize(
                Vector< real >& aGlobalADVs,
                Vector< real >& aGlobalLowerBounds,
                Vector< real >& aGlobalUpperBounds,
                Matrix< IdMat >&  aIjklIds ) override;

        /**
         * Gets the names of the global ADVs
         *
         * @return vector of names, empty for ADVs without a name
         */
        Vector< std::string > get_adv_names() override;

        /**
         * Gets the criteria values
         *
         * @return vector of criteria
         */
        Vector< real > perform( Vector< real >& aNewADVs ) override;

        /**
         * Gets the derivative of the criteria with respect to the advs
         *
         * @return matrix d(criteria)_i/d(adv)_j
         */
        Matrix< DDRMat > compute_dcriteria_dadv() override;

        /**
         * Forwards the in-place redistance suppression to every sub-interface
         */
        void
        set_reinit_suppressed( bool aSuppressed ) override
        {
            Criteria_Interface::set_reinit_suppressed( aSuppressed );
            for ( uint iInterface = 0; iInterface < mInterfaces.size(); iInterface++ )
            {
                mInterfaces( iInterface )->set_reinit_suppressed( aSuppressed );
            }
        }

        /**
         * Forwards the design direction (TD_SLERP) of the only sub-interface; several sub-interfaces are not supported
         * (their ADV vectors are not mapped)
         */
        Vector< real >
        get_design_direction() override
        {
            MORIS_ERROR( mInterfaces.size() == 1,
                    "Interface_Manager::get_design_direction - supported for one criteria interface only (%u given).",
                    (uint)mInterfaces.size() );
            return mInterfaces( 0 )->get_design_direction();
        }

        /**
         * Forwards the design mass inner product (TD_SLERP) of the only sub-interface
         */
        real
        mass_inner_product( const Vector< real >& aFirst, const Vector< real >& aSecond ) override
        {
            MORIS_ERROR( mInterfaces.size() == 1,
                    "Interface_Manager::mass_inner_product - supported for one criteria interface only (%u given).",
                    (uint)mInterfaces.size() );
            return mInterfaces( 0 )->mass_inner_product( aFirst, aSecond );
        }

        /**
         * Gets the local advs based on whether or not they are shared
         */
        Vector< real > get_local_advs(
                Vector< real > aGlobalADVs,
                uint           tInterfaceIndex );
    };
}    // namespace moris::opt
