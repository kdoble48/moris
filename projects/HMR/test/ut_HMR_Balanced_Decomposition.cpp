/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * ut_HMR_Balanced_Decomposition.cpp
 *
 */

#include <catch.hpp>

#include <algorithm>

#include "cl_HMR_Background_Mesh_Base.hpp"
#include "cl_HMR_Factory.hpp"
#include "cl_HMR_Parameters.hpp"
#include "fn_HMR_balanced_decomposition.hpp"

#include "cl_Communication_Tools.hpp"

namespace moris::hmr
{
    namespace
    {
        /// load of every processor, added up element by element
        Vector< real >
        processor_loads(
                const Vector< uint >&         aNumElements,
                const Vector< real >&         aLoads,
                const Balanced_Decomposition& aDecomposition )
        {
            const uint tNumDims       = aNumElements.size();
            uint       tNumProcessors = 1;
            for ( uint iDim = 0; iDim < tNumDims; ++iDim )
            {
                tNumProcessors *= aDecomposition.mProcessorDimensions( iDim );
            }

            Vector< real > tLoads( tNumProcessors, 0.0 );
            for ( uint iElement = 0; iElement < aLoads.size(); ++iElement )
            {
                uint tRemainder = iElement;
                uint tProcessor = 0;
                for ( uint iDim = 0; iDim < tNumDims; ++iDim )
                {
                    const uint tPosition = tRemainder % aNumElements( iDim );
                    tRemainder /= aNumElements( iDim );

                    const Vector< uint >& tCuts  = aDecomposition.mCuts( iDim );
                    const uint            tCoord = std::upper_bound( tCuts.begin(), tCuts.end(), tPosition ) - tCuts.begin() - 1;

                    tProcessor = tProcessor * aDecomposition.mProcessorDimensions( iDim ) + tCoord;
                }
                tLoads( tProcessor ) += aLoads( iElement );
            }
            return tLoads;
        }

        /// all the work is in the first quarter of the x-direction
        real
        left_heavy_load( const Matrix< DDRMat >& aCoordinates )
        {
            return aCoordinates( 0 ) < 0.25 ? 9.0 : 1.0;
        }
    }    // namespace

    //--------------------------------------------------------------------------------

    TEST_CASE( "HMR balanced decomposition cuts", "[moris],[mesh],[hmr],[Balanced_Decomposition]" )
    {
        SECTION( "even load gives an even split with the smallest interface" )
        {
            const Balanced_Decomposition tDecomposition =
                    compute_balanced_decomposition( { 40, 10 }, Vector< real >( 400, 1.0 ), 4, 2, 0 );

            REQUIRE( tDecomposition.mProcessorDimensions.size() == 2 );
            CHECK( tDecomposition.mProcessorDimensions( 0 ) == 4 );
            CHECK( tDecomposition.mProcessorDimensions( 1 ) == 1 );
            CHECK( tDecomposition.mCuts( 0 )( 1 ) == 10 );
            CHECK( tDecomposition.mCuts( 0 )( 2 ) == 20 );
            CHECK( tDecomposition.mCuts( 0 )( 3 ) == 30 );
            CHECK( tDecomposition.mCuts( 0 )( 4 ) == 40 );
            CHECK( tDecomposition.mEfficiency == Approx( 1.0 ) );
        }

        SECTION( "cuts move towards the load" )
        {
            // 16 x 2 elements; the first 4 columns carry 9, the others 1: ( 4 * 9 + 12 ) * 2 = 96
            Vector< real > tLoads( 32 );
            for ( uint iElement = 0; iElement < 32; ++iElement )
            {
                tLoads( iElement ) = iElement % 16 < 4 ? 9.0 : 1.0;
            }
            const Balanced_Decomposition tDecomposition = compute_balanced_decomposition( { 16, 2 }, tLoads, 2, 2, 0 );

            // three columns on the first processor and the rest on the second: 54 against 42; two and two: 36 against 60
            CHECK( tDecomposition.mCuts( 0 )( 1 ) == 3 );
            CHECK( tDecomposition.mEfficiency == Approx( 48.0 / 54.0 ) );
        }

        SECTION( "3D: valid split, better than a uniform one" )
        {
            const Vector< uint > tNumElements = { 24, 20, 16 };

            Vector< real > tLoads( 24 * 20 * 16 );
            for ( uint k = 0; k < 16; ++k )
            {
                for ( uint j = 0; j < 20; ++j )
                {
                    for ( uint i = 0; i < 24; ++i )
                    {
                        // a heavy shell around a corner
                        const uint tRadius = i * i + j * j + k * k;

                        tLoads( i + 24 * ( j + 20 * k ) ) = tRadius > 100 && tRadius < 170 ? 20.0 : 0.5;
                    }
                }
            }

            const Balanced_Decomposition tDecomposition = compute_balanced_decomposition( tNumElements, tLoads, 12, 3, 0 );
            REQUIRE( tDecomposition.mProcessorDimensions.size() == 3 );
            CHECK( tDecomposition.mProcessorDimensions( 0 ) * tDecomposition.mProcessorDimensions( 1 ) * tDecomposition.mProcessorDimensions( 2 ) == 12 );

            for ( uint iDim = 0; iDim < 3; ++iDim )
            {
                const Vector< uint >& tCuts = tDecomposition.mCuts( iDim );
                REQUIRE( tCuts.size() == tDecomposition.mProcessorDimensions( iDim ) + 1 );
                CHECK( tCuts( 0 ) == 0 );
                CHECK( tCuts( tCuts.size() - 1 ) == tNumElements( iDim ) );
                for ( uint i = 1; i < tCuts.size(); ++i )
                {
                    CHECK( tCuts( i ) >= tCuts( i - 1 ) + 3 );
                }
            }

            const auto tEfficiency = [ & ]( const Balanced_Decomposition& aDecomposition ) {
                const Vector< real > tProcLoads = processor_loads( tNumElements, tLoads, aDecomposition );

                real tSum = 0.0;
                for ( real iLoad : tProcLoads )
                {
                    tSum += iLoad;
                }
                return tSum / tProcLoads.size() / *std::max_element( tProcLoads.begin(), tProcLoads.end() );
            };

            // the reported efficiency is the real one
            CHECK( tDecomposition.mEfficiency == Approx( tEfficiency( tDecomposition ) ) );

            // the grid that MPI picks, with uniform cuts
            Balanced_Decomposition tUniform;
            tUniform.mProcessorDimensions = { 3, 2, 2 };
            tUniform.mCuts                = { { 0, 8, 16, 24 }, { 0, 10, 20 }, { 0, 8, 16 } };
            CHECK( tDecomposition.mEfficiency > 1.2 * tEfficiency( tUniform ) );
        }

        SECTION( "thin slabs lose against blocks because of their aura" )
        {
            // 16 slabs of 2 x 32 elements are as even as 4 x 4 blocks, but have an aura of 64 instead of 36 elements
            const Balanced_Decomposition tDecomposition =
                    compute_balanced_decomposition( { 32, 32 }, Vector< real >( 1024, 1.0 ), 16, 2, 1 );

            CHECK( tDecomposition.mProcessorDimensions( 0 ) == 4 );
            CHECK( tDecomposition.mProcessorDimensions( 1 ) == 4 );
            CHECK( tDecomposition.mEfficiency >= 0.999 * 64.0 / ( 64.0 + 0.5 * 36.0 ) );
            CHECK( tDecomposition.mEfficiency < 1.0 );
        }

        SECTION( "no load, one processor, and meshes that are too coarse" )
        {
            CHECK( compute_balanced_decomposition( { 8, 8 }, Vector< real >( 64, 0.0 ), 4, 2, 1 ).mEfficiency == Approx( 1.0 ) );

            const Balanced_Decomposition tSerial = compute_balanced_decomposition( { 3, 5 }, Vector< real >( 15, 2.0 ), 1, 4, 1 );
            CHECK( tSerial.mCuts( 0 )( 1 ) == 3 );
            CHECK( tSerial.mCuts( 1 )( 1 ) == 5 );

            CHECK( compute_balanced_decomposition( { 4, 4 }, Vector< real >( 16, 1.0 ), 7, 1, 1 ).mProcessorDimensions.size() == 0 );
        }
    }

    //--------------------------------------------------------------------------------

    TEST_CASE( "HMR background mesh with balanced decomposition", "[moris],[mesh],[hmr],[Balanced_Decomposition],[Background_Mesh]" )
    {
        if ( par_size() == 1 || par_size() == 2 || par_size() == 4 )
        {
            auto tParameters = new Parameters;
            tParameters->set_number_of_elements_per_dimension( 32, 1 );
            tParameters->set_domain_dimensions( 1.0, 0.03125 );
            tParameters->set_processor_decomp_method( 3 );
            tParameters->set_processor_load_function( &left_heavy_load );
            tParameters->set_severity_level( 0 );

            Factory               tFactory( tParameters );
            Background_Mesh_Base* tMesh = tFactory.create_background_mesh();

            // the processors own all elements, each one once
            const uint tNumOwned = tMesh->get_number_of_active_elements_on_proc();
            CHECK( sum_all( tNumOwned ) == 32 );

            if ( par_size() == 2 )
            {
                // total load 8 * 9 + 24 = 96: the best cut is after 5 elements (45 against 51)
                CHECK( tNumOwned == ( par_rank() == 0 ? 5 : 27 ) );
            }

            delete tMesh;
            delete tParameters;
        }
    }
}    // namespace moris::hmr
