/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * deck_formula_fixture.cpp
 *
 * Input deck with the objective and constraints as formulas, used by UT_IOS_Input_Deck_Formulas.cpp.
 */

#include "moris_typedefs.hpp"
#include "parameters.hpp"

extern "C" {
namespace moris
{
    void
    OPTParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.set( "is_optimization_problem", true );
        aParameterLists.set( "objective", "IQIEnergy / initial( IQIEnergy )" );
        aParameterLists.set( "constraints", "IQIVolume <= 0.5" );
    }

    void
    GENParameterList( Module_Parameter_Lists& aParameterLists )
    {
    }

    void
    FEMParameterList( Module_Parameter_Lists& aParameterLists )
    {
        aParameterLists.hack_for_legacy_fem();

        // a total load, which needs the area that it acts on
        aParameterLists( FEM::IWG ).add_parameter_list();
        aParameterLists.set( "load_area_IQI", "IQILoadedArea" );

        for ( const std::string iName : { "IQIEnergy", "IQIVolume", "IQILoadedArea" } )
        {
            aParameterLists( FEM::IQI ).add_parameter_list();
            aParameterLists.set( "IQI_name", iName );
        }
    }
}    // namespace moris
}    // extern "C"
