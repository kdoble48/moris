/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * fn_HMR_balanced_decomposition.cpp
 *
 */

#include "fn_HMR_balanced_decomposition.hpp"

#include <algorithm>
#include <array>
#include <vector>

#include "fn_assert.hpp"

namespace moris::hmr
{
    namespace
    {
        //! grids whose largest load is within this factor of the best one are considered equally balanced
        constexpr real gBalanceTolerance = 1.02;

        //! Work for an element in the aura, relative to an element that the processor owns. Processors decompose and enrich
        //! the elements in their aura, too, but do not assemble them. A fit to the time spent by 16 processors on a 3D shell
        //! with two different splits gave 0.49.
        constexpr real gAuraLoadFactor = 0.5;

        using Cuts = std::array< std::vector< uint >, 3 >;

        //--------------------------------------------------------------------------------

        /**
         * Sums of the element loads over boxes of elements, from a table of cumulative sums.
         */
        class Load_Table
        {
          private:
            std::array< uint, 3 > mNumElements;
            uint                  mAuraSize;
            std::vector< real >   mSums;    // sum over all elements below ( i, j, k )

            size_t
            index( uint aI, uint aJ, uint aK ) const
            {
                return aI + ( mNumElements[ 0 ] + 1 ) * ( aJ + ( mNumElements[ 1 ] + 1 ) * (size_t)aK );
            }

            /// sum of the loads of the elements aLow to aHigh - 1
            real
            box( const std::array< uint, 3 >& aLow, const std::array< uint, 3 >& aHigh ) const
            {
                real tSum = 0.0;
                for ( uint iCorner = 0; iCorner < 8; ++iCorner )
                {
                    const bool tI = iCorner & 1;
                    const bool tJ = iCorner & 2;
                    const bool tK = iCorner & 4;

                    const real tSign = ( ( tI + tJ + tK ) % 2 == 1 ) ? 1.0 : -1.0;
                    tSum += tSign * mSums[ index( tI ? aHigh[ 0 ] : aLow[ 0 ], tJ ? aHigh[ 1 ] : aLow[ 1 ], tK ? aHigh[ 2 ] : aLow[ 2 ] ) ];
                }
                return tSum;
            }

          public:
            Load_Table(
                    const std::array< uint, 3 >& aNumElements,
                    const Vector< real >&        aLoads,
                    uint                         aAuraSize )
                    : mNumElements( aNumElements )
                    , mAuraSize( aAuraSize )
                    , mSums( ( aNumElements[ 0 ] + 1 ) * (size_t)( aNumElements[ 1 ] + 1 ) * ( aNumElements[ 2 ] + 1 ), 0.0 )
            {
                size_t tElement = 0;
                for ( uint k = 1; k <= mNumElements[ 2 ]; ++k )
                {
                    for ( uint j = 1; j <= mNumElements[ 1 ]; ++j )
                    {
                        real tRow = 0.0;
                        for ( uint i = 1; i <= mNumElements[ 0 ]; ++i )
                        {
                            tRow += aLoads( tElement++ );
                            mSums[ index( i, j, k ) ] = tRow + mSums[ index( i, j - 1, k ) ]    //
                                                      + mSums[ index( i, j, k - 1 ) ] - mSums[ index( i, j - 1, k - 1 ) ];
                        }
                    }
                }
            }

            real
            total() const
            {
                return mSums.back();
            }

            /// load of a processor that owns the elements aLow to aHigh - 1, including its aura
            real
            processor( const std::array< uint, 3 >& aLow, const std::array< uint, 3 >& aHigh ) const
            {
                std::array< uint, 3 > tAuraLow;
                std::array< uint, 3 > tAuraHigh;
                for ( uint iDim = 0; iDim < 3; ++iDim )
                {
                    tAuraLow[ iDim ]  = aLow[ iDim ] - std::min( aLow[ iDim ], mAuraSize );
                    tAuraHigh[ iDim ] = std::min( aHigh[ iDim ] + mAuraSize, mNumElements[ iDim ] );
                }
                return ( 1.0 - gAuraLoadFactor ) * this->box( aLow, aHigh ) + gAuraLoadFactor * this->box( tAuraLow, tAuraHigh );
            }

            /// largest load of a processor within the elements aLow to aHigh - 1 of dimension aDim
            real
            max_in_slab( const Cuts& aCuts, uint aDim, uint aLow, uint aHigh ) const
            {
                const uint tDim1 = ( aDim + 1 ) % 3;
                const uint tDim2 = ( aDim + 2 ) % 3;

                std::array< uint, 3 > tLow;
                std::array< uint, 3 > tHigh;
                tLow[ aDim ]  = aLow;
                tHigh[ aDim ] = aHigh;

                real tMax = 0.0;
                for ( uint i = 0; i + 1 < aCuts[ tDim1 ].size(); ++i )
                {
                    tLow[ tDim1 ]  = aCuts[ tDim1 ][ i ];
                    tHigh[ tDim1 ] = aCuts[ tDim1 ][ i + 1 ];
                    for ( uint j = 0; j + 1 < aCuts[ tDim2 ].size(); ++j )
                    {
                        tLow[ tDim2 ]  = aCuts[ tDim2 ][ j ];
                        tHigh[ tDim2 ] = aCuts[ tDim2 ][ j + 1 ];
                        tMax           = std::max( tMax, this->processor( tLow, tHigh ) );
                    }
                }
                return tMax;
            }
        };

        //--------------------------------------------------------------------------------

        real
        max_load( const Load_Table& aTable, const Cuts& aCuts )
        {
            real tMax = 0.0;
            for ( uint i = 0; i + 1 < aCuts[ 0 ].size(); ++i )
            {
                tMax = std::max( tMax, aTable.max_in_slab( aCuts, 0, aCuts[ 0 ][ i ], aCuts[ 0 ][ i + 1 ] ) );
            }
            return tMax;
        }

        //--------------------------------------------------------------------------------

        std::vector< uint >
        uniform_cuts( uint aNumElements, uint aNumProcessors )
        {
            std::vector< uint > tCuts( aNumProcessors + 1, 0 );
            for ( uint i = 0; i < aNumProcessors; ++i )
            {
                tCuts[ i + 1 ] = tCuts[ i ] + aNumElements / aNumProcessors + ( i < aNumElements % aNumProcessors ? 1 : 0 );
            }
            return tCuts;
        }

        //--------------------------------------------------------------------------------

        /**
         * Cuts dimension aDim such that no processor exceeds aBound, with the cuts of the other dimensions fixed.
         * Each processor takes as many elements as it can. Returns an empty list if this is not possible.
         */
        std::vector< uint >
        cuts_below_bound(
                const Load_Table& aTable,
                const Cuts&       aCuts,
                uint              aDim,
                uint              aMinElements,
                real              aBound )
        {
            const uint tNumElements   = aCuts[ aDim ].back();
            const uint tNumProcessors = aCuts[ aDim ].size() - 1;

            std::vector< uint > tCuts = { 0 };
            for ( uint iProc = 0; iProc < tNumProcessors; ++iProc )
            {
                const uint tStart = tCuts.back();

                // range of the next cut; the upper limit leaves enough elements for the remaining processors
                uint tLow  = tStart + aMinElements;
                uint tHigh = tNumElements - aMinElements * ( tNumProcessors - 1 - iProc );

                // the last processor has to take all remaining elements
                if ( iProc == tNumProcessors - 1 )
                {
                    tLow = tNumElements;
                }

                if ( aTable.max_in_slab( aCuts, aDim, tStart, tLow ) > aBound )
                {
                    return {};
                }

                // the load grows with the size of the slab: bisect for the largest one within the bound
                while ( tLow < tHigh )
                {
                    const uint tMiddle = ( tLow + tHigh + 1 ) / 2;
                    if ( aTable.max_in_slab( aCuts, aDim, tStart, tMiddle ) > aBound )
                    {
                        tHigh = tMiddle - 1;
                    }
                    else
                    {
                        tLow = tMiddle;
                    }
                }
                tCuts.push_back( tLow );
            }
            return tCuts;
        }

        //--------------------------------------------------------------------------------

        /// moves the cuts, one dimension after the other, until the largest load does not improve anymore
        real
        balance_cuts( const Load_Table& aTable, Cuts& aCuts, uint aMinElements )
        {
            real tBest = max_load( aTable, aCuts );

            for ( uint iSweep = 0; iSweep < 10; ++iSweep )
            {
                const real tStart = tBest;
                for ( uint iDim = 0; iDim < 3; ++iDim )
                {
                    if ( aCuts[ iDim ].size() <= 2 )
                    {
                        continue;
                    }

                    // bisect for the smallest bound that can be met
                    real tLow = 0.0;
                    for ( uint iBisection = 0; iBisection < 30; ++iBisection )
                    {
                        const real                tBound = 0.5 * ( tLow + tBest );
                        const std::vector< uint > tCuts  = cuts_below_bound( aTable, aCuts, iDim, aMinElements, tBound );
                        if ( tCuts.empty() )
                        {
                            tLow = tBound;
                        }
                        else
                        {
                            aCuts[ iDim ] = tCuts;
                            tBest         = max_load( aTable, aCuts );
                        }
                    }
                }

                if ( tBest > 0.999 * tStart )
                {
                    break;
                }
            }
            return tBest;
        }
    }    // namespace

    //--------------------------------------------------------------------------------

    Balanced_Decomposition
    compute_balanced_decomposition(
            const Vector< uint >& aNumElements,
            const Vector< real >& aLoads,
            uint                  aNumProcessors,
            uint                  aMinElementsPerProcessor,
            uint                  aAuraSize )
    {
        const uint tNumDims = aNumElements.size();

        std::array< uint, 3 > tNumElements    = { 1, 1, 1 };
        size_t                tNumAllElements = 1;
        for ( uint iDim = 0; iDim < tNumDims; ++iDim )
        {
            tNumElements[ iDim ] = aNumElements( iDim );
            tNumAllElements *= aNumElements( iDim );
        }

        MORIS_ERROR( aLoads.size() == tNumAllElements,
                "hmr::compute_balanced_decomposition() - one load per element is needed." );

        const Load_Table tTable( tNumElements, aLoads, aAuraSize );
        const uint       tMinElements = std::max( aMinElementsPerProcessor, 1u );

        struct Candidate
        {
            Cuts mCuts;
            real mMaxLoad;
            real mInterface;
        };
        std::vector< Candidate > tCandidates;

        // try all processor grids
        for ( uint iX = 1; iX <= aNumProcessors; ++iX )
        {
            if ( aNumProcessors % iX != 0 )
            {
                continue;
            }
            for ( uint iY = 1; iY <= aNumProcessors / iX; ++iY )
            {
                if ( ( aNumProcessors / iX ) % iY != 0 )
                {
                    continue;
                }
                const std::array< uint, 3 > tGrid = { iX, iY, aNumProcessors / iX / iY };

                bool tFits = true;
                for ( uint iDim = 0; iDim < 3; ++iDim )
                {
                    tFits = tFits && ( tGrid[ iDim ] == 1 || (luint)tGrid[ iDim ] * tMinElements <= tNumElements[ iDim ] );
                }
                if ( !tFits )
                {
                    continue;
                }

                Candidate tCandidate;
                tCandidate.mInterface = 0.0;
                for ( uint iDim = 0; iDim < 3; ++iDim )
                {
                    tCandidate.mCuts[ iDim ] = uniform_cuts( tNumElements[ iDim ], tGrid[ iDim ] );
                    tCandidate.mInterface += (real)( tGrid[ iDim ] - 1 ) * tNumElements[ ( iDim + 1 ) % 3 ] * tNumElements[ ( iDim + 2 ) % 3 ];
                }
                tCandidate.mMaxLoad = balance_cuts( tTable, tCandidate.mCuts, tMinElements );
                tCandidates.push_back( tCandidate );
            }
        }

        Balanced_Decomposition tDecomposition;
        if ( tCandidates.empty() )
        {
            return tDecomposition;
        }

        // smallest interface among the grids that are about as balanced as the best one
        real tBestLoad = tCandidates.front().mMaxLoad;
        for ( const Candidate& iCandidate : tCandidates )
        {
            tBestLoad = std::min( tBestLoad, iCandidate.mMaxLoad );
        }
        const Candidate* tChoice = nullptr;
        for ( const Candidate& iCandidate : tCandidates )
        {
            if ( iCandidate.mMaxLoad <= gBalanceTolerance * tBestLoad
                    && ( tChoice == nullptr || iCandidate.mInterface < tChoice->mInterface ) )
            {
                tChoice = &iCandidate;
            }
        }

        for ( uint iDim = 0; iDim < tNumDims; ++iDim )
        {
            tDecomposition.mProcessorDimensions.push_back( tChoice->mCuts[ iDim ].size() - 1 );

            Vector< uint > tCuts;
            for ( uint iCut : tChoice->mCuts[ iDim ] )
            {
                tCuts.push_back( iCut );
            }
            tDecomposition.mCuts.push_back( tCuts );
        }
        tDecomposition.mEfficiency = tChoice->mMaxLoad > 0.0 ? tTable.total() / aNumProcessors / tChoice->mMaxLoad : 1.0;

        return tDecomposition;
    }
}    // namespace moris::hmr
