/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Parameter_Schema.hpp
 *
 */

#pragma once

#include <ostream>
#include <string>

#include "cl_Library_Enums.hpp"
#include "cl_Module_Parameter_Lists.hpp"
#include "cl_Vector.hpp"

namespace moris::wrk
{
    /**
     * Gets all modules that have parameters.
     *
     * @return Module types
     */
    Vector< Module_Type > get_all_modules();

    /**
     * Writes the parameters of modules as JSON, with their types, default values, and allowed values. All of it is
     * taken from the parameter lists and their validators, so it is always up to date.
     * See projects/WRK/doc/Machine_Readable_Output.md for the format.
     *
     * @param aStream Stream to write to
     * @param aModules Modules to write
     */
    void write_parameter_schema(
            std::ostream&                aStream,
            const Vector< Module_Type >& aModules = get_all_modules() );

    /**
     * Finds everything in an XML input file that MORIS ignores when reading it, such as misspelled parameters.
     *
     * @param aXmlFile Path to the XML input file
     * @param aParameterLists Parameter lists of all modules, which have been read from this file
     * @return Description of each ignored entry
     */
    Vector< std::string > find_ignored_xml_entries(
            const std::string&                      aXmlFile,
            const Vector< Module_Parameter_Lists >& aParameterLists );
}    // namespace moris::wrk
