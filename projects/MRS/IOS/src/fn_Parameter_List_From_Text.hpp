/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_Parameter_List_From_Text.hpp
 *
 */

#pragma once

#include <string>

#include "cl_Library_Enums.hpp"
#include "cl_Parameter_List.hpp"
#include "cl_Vector.hpp"

namespace moris
{
    /**
     * Creates the kind of parameter list that a submodule needs for the given parameters, with default values. Where a submodule
     * holds different kinds of lists, one of the parameters selects the kind: "geometry_type" and "field_type" for geometries,
     * "field_type" for properties and fields, "algorithm" for optimization algorithms, "Solver_Implementation" for linear
     * algorithms and "Preconditioner_Implementation" for preconditioners. Enums are given by their name or by their number.
     *
     * @param aModule Module
     * @param aSubmodule Submodule index
     * @param aNames Names of the parameters that are given
     * @param aValues Value of each of these parameters, as text
     * @return Parameter list with default values
     */
    Parameter_List create_default_parameter_list(
            Module_Type                  aModule,
            uint                         aSubmodule,
            const Vector< std::string >& aNames,
            const Vector< std::string >& aValues );

    /**
     * Sets parameters from their values as text. Names that the list does not have are left out, except for the variables of a
     * user-defined field ("variable_1" and so on), which are added.
     *
     * @param aParameterList Parameter list to change. Parameters that are locked are replaced.
     * @param aDefaults Parameter list of the same kind with default values, which are not locked
     * @param aNames Parameter names
     * @param aValues Value of each parameter, as text
     */
    void set_parameters_from_text(
            Parameter_List&              aParameterList,
            const Parameter_List&        aDefaults,
            const Vector< std::string >& aNames,
            const Vector< std::string >& aValues );
}    // namespace moris
