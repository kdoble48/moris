/*
* Copyright (c) 2022 University of Colorado
* Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
*
*------------------------------------------------------------------------------------
*
* cl_Design_Variable.hpp
*
*/

#include "moris_typedefs.hpp"

#pragma once

namespace moris
{
    /**
     * Design variable class, for ADV parameters
     */
    class Design_Variable
    {
      private:
        sint mID;
        real mValue;
        real mLowerBound;
        real mUpperBound;
        bool mIsConstant;
        std::string mName;

        // How many design variables have been created, used for having a unique ID
        inline static sint mCount = 0;

      public:
        /**
         * Constructor for a constant variable.
         *
         * @param aConstantValue Constant value for this variable
         */
        Design_Variable( real aConstantValue = 0.0 ); // NOLINT implicit conversion is fine here

        /**
         * Constructor for a varying design variable.
         *
         * @param aLowerBound Variable lower bound
         * @param aInitialValue Initial value for this variable
         * @param aUpperBound Variable upper bound
         * @param aName Name of the variable. Variables with the same name are the same variable. It is written beside the
         *              value in the design files and in run.json.
         */
        Design_Variable(
                real               aLowerBound,
                real               aInitialValue,
                real               aUpperBound,
                const std::string& aName = "" );

        /**
         * Gets if this design variable is constant or not.
         *
         * @return Is constant
         */
        bool is_constant() const;

        /**
         * Gets a unique ID for this design variable.
         * Used to determine if design variables are the same after being copied.
         *
         * @return ID
         */
        sint get_id() const;

        /**
         * Gets the value of this design variable.
         *
         * @return Current value
         */
        real get_value() const;

        /**
         * Gets the lower bound of this design variable.
         *
         * @return Lower bound
         */
        real get_lower_bound() const;

        /**
         * Gets the upper bound of this design variable.
         *
         * @return Upper bound
         */
        real get_upper_bound() const;

        /**
         * Gets the name of this design variable.
         *
         * @return Name, empty if none was given
         */
        const std::string& get_name() const;
    };

    /**
     * Less than operator for design variables, comparing both the value and bounds.
     *
     * @param aLeft Left design variable argument
     * @param aRight Right design variable argument
     * @return If left is less than right
     */
    bool operator <( const Design_Variable& aLeft, const Design_Variable& aRight );

    /**
     * Greater than operator for design variables, comparing both the value and bounds.
     *
     * @param aLeft Left design variable argument
     * @param aRight Right design variable argument
     * @return If left is greater than right
     */
    bool operator >( const Design_Variable& aLeft, const Design_Variable& aRight );
}
