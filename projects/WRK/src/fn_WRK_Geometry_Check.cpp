/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_WRK_Geometry_Check.cpp
 *
 */

#include "fn_WRK_Geometry_Check.hpp"

#include <algorithm>
#include <cstdio>
#include <set>
#include <sstream>
#include <tuple>
#include <vector>

#include "cl_Communication_Tools.hpp"
#include "cl_MTK_Cluster.hpp"
#include "cl_MTK_Integration_Mesh.hpp"
#include "cl_MTK_Set.hpp"
#include "cl_Library_Enums.hpp"
#include "cl_Module_Parameter_Lists.hpp"
#include "fn_Parsing_Tools.hpp"

namespace moris::wrk
{
    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the bulk phase of a set like HMR_dummy_c_p2.
     *
     * @return Phase, or MORIS_UINT_MAX if the set does not have the cells of a phase
     */
    static uint get_bulk_phase( const std::string& aSetName )
    {
        for ( const std::string tPrefix : { "HMR_dummy_n_p", "HMR_dummy_c_p" } )
        {
            const std::string tNumber = aSetName.substr( std::min( tPrefix.size(), aSetName.size() ) );
            if ( aSetName.compare( 0, tPrefix.size(), tPrefix ) == 0
                    and !tNumber.empty()
                    and tNumber.find_first_not_of( "0123456789" ) == std::string::npos )
            {
                return static_cast< uint >( std::stoul( tNumber ) );
            }
        }
        return MORIS_UINT_MAX;
    }

    //--------------------------------------------------------------------------------------------------------------

    static std::string to_text( real aValue )
    {
        char tText[ 32 ];
        std::snprintf( tText, sizeof( tText ), "%.6g", aValue );
        return tText;
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometry_Summary
    summarize_geometry( const mtk::Integration_Mesh& aMesh )
    {
        Geometry_Summary tSummary;
        tSummary.mNumberOfDimensions = aMesh.get_spatial_dim();

        const uint tNumberOfSets = aMesh.get_num_sets();
        MORIS_ERROR( min_all( tNumberOfSets ) == max_all( tNumberOfSets ),
                "summarize_geometry() - The processors have different sets." );

        for ( uint iSet = 0; iSet < tNumberOfSets; iSet++ )
        {
            const mtk::Set* tSet = aMesh.get_set_by_index( iSet );

            Geometry_Summary::Set tMeasured;
            tMeasured.mName   = tSet->get_set_name();
            tMeasured.mIsBulk = tSet->get_set_type() == mtk::SetType::BULK;

            // ghost sets have the sides between background cells, which are no part of the geometry
            if ( tMeasured.mName.rfind( "ghost", 0 ) == 0 or tMeasured.mName.rfind( "Ghost", 0 ) == 0 )
            {
                continue;
            }

            for ( const mtk::Cluster* iCluster : tSet->get_clusters_on_set() )
            {
                tMeasured.mMeasure += tMeasured.mIsBulk ? iCluster->compute_cluster_cell_measure() : iCluster->compute_cluster_cell_side_measure();
            }
            tMeasured.mMeasure = sum_all( tMeasured.mMeasure );

            const uint tPhase = tMeasured.mIsBulk ? get_bulk_phase( tMeasured.mName ) : MORIS_UINT_MAX;
            if ( tPhase != MORIS_UINT_MAX )
            {
                tSummary.mPhases[ tPhase ] += tMeasured.mMeasure;
            }
            tSummary.mSets.push_back( tMeasured );
        }

        return tSummary;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::string >
    find_empty_regions(
            const Geometry_Summary& aSummary,
            Module_Parameter_Lists& aFEMParameterLists )
    {
        Vector< std::string > tFindings;

        for ( const auto& [ iPhase, iVolume ] : aSummary.mPhases )
        {
            if ( iVolume == 0.0 )
            {
                tFindings.push_back( "Phase " + std::to_string( iPhase ) + " is not in the mesh. Its geometry is outside of the mesh or too small for the cells, or the phase table has a phase that cannot occur." );
            }
        }

        if ( aFEMParameterLists.size() == 0 )
        {
            return tFindings;
        }

        const std::vector< std::tuple< uint, std::string, std::string > > tUsers = {
            { static_cast< uint >( FEM_Submodule::IWG ), "IWG", "IWG_name" },
            { static_cast< uint >( FEM_Submodule::IQI ), "IQI", "IQI_name" }
        };
        for ( const auto& [ iSubmodule, iKind, iNameParameter ] : tUsers )
        {
            for ( const Parameter_List& iUser : aFEMParameterLists( iSubmodule ) )
            {
                Vector< std::string > tSetNames;
                string_to_vector( iUser.get< std::string >( "mesh_set_names" ), tSetNames );

                bool        tHasGhost = false;
                bool        tIsEmpty  = true;
                std::string tMissing;
                for ( const std::string& iSetName : tSetNames )
                {
                    tHasGhost   = tHasGhost or iSetName.rfind( "ghost", 0 ) == 0 or iSetName.rfind( "Ghost", 0 ) == 0;
                    auto tFound = std::find_if( aSummary.mSets.begin(), aSummary.mSets.end(), [ &iSetName ]( const Geometry_Summary::Set& aSet ) {
                        return aSet.mName == iSetName;
                    } );
                    if ( tFound == aSummary.mSets.end() )
                    {
                        tMissing += ( tMissing.empty() ? "" : ", " ) + iSetName;
                    }
                    else
                    {
                        tIsEmpty = tIsEmpty and tFound->mMeasure == 0.0;
                    }
                }

                // without names, the model gets its sets from the phases
                if ( !tSetNames.empty() and !tHasGhost and tIsEmpty )
                {
                    tFindings.push_back( iKind + " " + iUser.get< std::string >( iNameParameter ) + " acts on nothing: "
                                         + iUser.get< std::string >( "mesh_set_names" )
                                         + ( tMissing.empty() ? " is empty." : " is empty. The mesh does not have " + tMissing + "." ) );
                }
            }
        }

        return tFindings;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::string >
    describe_lost_features( const Vector< Lost_Features >& aLostFeatures )
    {
        Vector< std::string > tDescriptions;
        for ( uint iGeometry = 0; iGeometry < aLostFeatures.size(); iGeometry++ )
        {
            const Lost_Features& tLost = aLostFeatures( iGeometry );
            if ( tLost.mEdges + tLost.mUnseenCells + tLost.mChangedCells > 0 )
            {
                tDescriptions.push_back( "Geometry " + std::to_string( iGeometry ) + " has walls or gaps thinner than a cell that the mesh has lost or changed: at "
                                         + std::to_string( tLost.mEdges ) + " cell edges and in " + std::to_string( tLost.mUnseenCells + tLost.mChangedCells )
                                         + " cells. Use smaller cells there." );
            }
        }
        return tDescriptions;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string
    describe_blind_spots( const Vector< Lost_Features >& aLostFeatures )
    {
        std::string tNotSampled;
        for ( uint iGeometry = 0; iGeometry < aLostFeatures.size(); iGeometry++ )
        {
            if ( !aLostFeatures( iGeometry ).mIsSampled )
            {
                tNotSampled += ( tNotSampled.empty() ? "" : ", " ) + std::to_string( iGeometry );
            }
        }
        return "The check measures the walls that are in the mesh. A wall that the mesh has lost completely is only found if it is "
               "thicker than about a quarter of a cell"
             + ( tNotSampled.empty() ? "" : ", and not at all for geometry " + tNotSampled + ", which has no exact shape to compare with" )
             + ". Round holes and bars with a diameter below 2 cells can be too small in the mesh. Compare the volume of the phase with the CAD part.";
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< uint >
    get_material_phases(
            const Geometry_Summary& aSummary,
            Module_Parameter_Lists& aFEMParameterLists )
    {
        std::set< uint > tUsedPhases;
        if ( aFEMParameterLists.size() > 0 )
        {
            for ( const Parameter_List& iTerm : aFEMParameterLists( static_cast< uint >( FEM_Submodule::IWG ) ) )
            {
                Vector< std::string > tSetNames;
                string_to_vector( iTerm.get< std::string >( "mesh_set_names" ), tSetNames );
                for ( const std::string& iSetName : tSetNames )
                {
                    tUsedPhases.insert( get_bulk_phase( iSetName ) );
                }
            }
        }
        tUsedPhases.erase( MORIS_UINT_MAX );

        Vector< uint > tPhases;
        for ( const auto& [ iPhase, iVolume ] : aSummary.mPhases )
        {
            if ( iVolume > 0.0 and ( tUsedPhases.empty() or tUsedPhases.count( iPhase ) > 0 ) )
            {
                tPhases.push_back( iPhase );
            }
        }
        return tPhases;
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string
    print_geometry_summary( const Geometry_Summary& aSummary )
    {
        const bool        tIs3D    = aSummary.mNumberOfDimensions == 3;
        const std::string tVolume  = tIs3D ? "volume" : "area";
        const std::string tSurface = tIs3D ? "area" : "length";

        std::ostringstream tText;
        tText << "Geometry check of the first design\n";
        for ( const auto& [ iPhase, iVolume ] : aSummary.mPhases )
        {
            tText << "  phase " << iPhase << ": " << tVolume << ' ' << to_text( iVolume ) << '\n';
        }
        for ( const Geometry_Summary::Set& iSet : aSummary.mSets )
        {
            if ( !iSet.mIsBulk and iSet.mMeasure > 0.0 )
            {
                tText << "  " << iSet.mName << ": " << tSurface << ' ' << to_text( iSet.mMeasure ) << '\n';
            }
        }
        for ( const std::string& iFinding : aSummary.mFindings )
        {
            tText << "  Warning: " << iFinding << '\n';
        }
        if ( !aSummary.mNote.empty() )
        {
            tText << "  Note: " << aSummary.mNote << '\n';
        }
        return tText.str();
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::wrk
