/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_DLA_Linear_Solver_MUMPS.cpp
 *
 */

#include "cl_DLA_Linear_Solver_MUMPS.hpp"

#include <cmath>
#include <cstring>

#include "Epetra_CrsMatrix.h"
#include "Epetra_FECrsMatrix.h"
#include "Epetra_Vector.h"

#include "cl_Communication_Tools.hpp"
#include "cl_DLA_Linear_Problem.hpp"
#include "cl_SOL_Dist_Matrix.hpp"
#include "cl_Tracer.hpp"
#include "cl_Vector_Epetra.hpp"

#ifdef MORIS_HAVE_MUMPS_INTERFACE
#include "dmumps_c.h"
#ifdef MORIS_HAVE_MUMPS_SINGLE
#include "smumps_c.h"
#endif
#endif

namespace moris::dla
{
    namespace
    {
#ifdef MORIS_HAVE_MUMPS_INTERFACE

        struct MUMPS_Options
        {
            int    mSymmetry;            // 0: unsymmetric, 1: positive definite, 2: symmetric
            int    mOrdering;            // ICNTL(7)
            int    mMemoryIncrease;      // ICNTL(14), percent
            double mLowRankTolerance;    // CNTL(7), 0: no compression
        };

        /**
         * tStruct is DMUMPS_STRUC_C or SMUMPS_STRUC_C, tReal the matching floating point type and tCall the entry point
         */
        template< typename tStruct, typename tReal, void ( *tCall )( tStruct* ) >
        class MUMPS_Factorization_Impl : public MUMPS_Factorization
        {
          private:
            tStruct mMumps;

            // right hand sides on the first process
            Vector< tReal > mValues;

            //------------------------------------------------------------------------------

            void
            run( int aJob, const char* aStage )
            {
                mMumps.job = aJob;
                tCall( &mMumps );

                MORIS_ERROR( mMumps.infog[ 0 ] >= 0,
                        "Linear_Solver_MUMPS - MUMPS failed in the %s with INFOG(1) = %i, INFOG(2) = %i.%s",
                        aStage,
                        mMumps.infog[ 0 ],
                        mMumps.infog[ 1 ],
                        mMumps.infog[ 0 ] == -10 || mMumps.infog[ 0 ] == -40
                                ? " The matrix is singular, or not positive definite although Symmetry says so."
                                : "" );
            }

          public:
            MUMPS_Factorization_Impl( const Epetra_CrsMatrix& aMatrix, const MUMPS_Options& aOptions )
            {
                std::memset( &mMumps, 0, sizeof( mMumps ) );

                mMumps.comm_fortran = MPI_Comm_c2f( get_comm() );
                mMumps.par          = 1;
                mMumps.sym          = aOptions.mSymmetry;
                this->run( -1, "initialization" );

                // no output
                for ( int iOutput = 0; iOutput < 4; iOutput++ )
                {
                    mMumps.icntl[ iOutput ] = iOutput < 3 ? -1 : 0;
                }

                mMumps.icntl[ 6 ]  = aOptions.mOrdering;
                mMumps.icntl[ 13 ] = aOptions.mMemoryIncrease;
                mMumps.icntl[ 17 ] = 3;    // every process provides its rows

                if ( aOptions.mLowRankTolerance > 0.0 )
                {
                    mMumps.icntl[ 34 ] = 2;
                    mMumps.cntl[ 6 ]   = aOptions.mLowRankTolerance;
                }

                // entries of the rows of this process, numbered from one. A symmetric matrix needs one triangle only.
                Vector< int >   tRows;
                Vector< int >   tColumns;
                Vector< tReal > tEntries;
                tRows.reserve( aMatrix.NumMyNonzeros() );
                tColumns.reserve( aMatrix.NumMyNonzeros() );
                tEntries.reserve( aMatrix.NumMyNonzeros() );

                const int tFirstId = aMatrix.RowMap().MinAllGID();

                for ( int iRow = 0; iRow < aMatrix.NumMyRows(); iRow++ )
                {
                    int     tNumEntries  = 0;
                    double* tRowValues   = nullptr;
                    int*    tRowColumns  = nullptr;
                    const int tRowId     = aMatrix.GRID( iRow );
                    aMatrix.ExtractMyRowView( iRow, tNumEntries, tRowValues, tRowColumns );

                    for ( int iEntry = 0; iEntry < tNumEntries; iEntry++ )
                    {
                        const int tColumnId = aMatrix.GCID( tRowColumns[ iEntry ] );

                        // MUMPS takes one triangle of a symmetric matrix. Entries that are zero are passed on as well:
                        // without them the dofs of a node lose their common pattern and the analysis takes 4 times longer.
                        if ( aOptions.mSymmetry != 0 && tColumnId < tRowId )
                        {
                            continue;
                        }

                        tRows.push_back( tRowId - tFirstId + 1 );
                        tColumns.push_back( tColumnId - tFirstId + 1 );
                        tEntries.push_back( static_cast< tReal >( tRowValues[ iEntry ] ) );
                    }
                }

                mMumps.n       = aMatrix.NumGlobalRows();
                mMumps.nnz_loc = tRows.size();
                mMumps.irn_loc = tRows.memptr();
                mMumps.jcn_loc = tColumns.memptr();
                mMumps.a_loc   = tEntries.memptr();

                const double tStartAnalysis = MPI_Wtime();
                this->run( 1, "analysis" );
                const double tStartFactorization = MPI_Wtime();
                this->run( 2, "factorization" );
                const double tEnd = MPI_Wtime();

                // the entries are not needed for the solve
                mMumps.irn_loc = nullptr;
                mMumps.jcn_loc = nullptr;
                mMumps.a_loc   = nullptr;

                MORIS_LOG_INFO( "MUMPS: analysis %.2f s, factorization %.2f s, ordering %i, %.3g million entries, %i MB",
                        tStartFactorization - tStartAnalysis,
                        tEnd - tStartFactorization,
                        mMumps.infog[ 6 ],
                        mMumps.infog[ 28 ] < 0 ? -1.0 * mMumps.infog[ 28 ] : 1.0e-6 * mMumps.infog[ 28 ],
                        mMumps.infog[ 21 ] );
            }

            //------------------------------------------------------------------------------

            ~MUMPS_Factorization_Impl() override
            {
                mMumps.job = -2;
                tCall( &mMumps );
            }

            //------------------------------------------------------------------------------

            void
            solve( double* aValues, int aNumRHS, bool aUseTranspose ) override
            {
                const bool   tIsFirstProcess = par_rank() == 0;
                const size_t tNumValues      = tIsFirstProcess ? static_cast< size_t >( mMumps.n ) * aNumRHS : 0;

                mValues.resize( tNumValues );
                std::copy( aValues, aValues + tNumValues, mValues.begin() );

                mMumps.rhs        = tIsFirstProcess ? mValues.memptr() : nullptr;
                mMumps.nrhs       = aNumRHS;
                mMumps.lrhs       = mMumps.n;
                mMumps.icntl[ 8 ] = aUseTranspose ? 0 : 1;

                this->run( 3, "solution" );

                std::copy( mValues.begin(), mValues.end(), aValues );
            }
        };

        void
        call_dmumps( DMUMPS_STRUC_C* aMumps )
        {
            dmumps_c( aMumps );
        }

#ifdef MORIS_HAVE_MUMPS_SINGLE
        void
        call_smumps( SMUMPS_STRUC_C* aMumps )
        {
            smumps_c( aMumps );
        }
#endif
#endif
    }    // namespace

    //------------------------------------------------------------------------------

    Linear_Solver_MUMPS::Linear_Solver_MUMPS( const Parameter_List& aParameterList )
            : Linear_Solver_Algorithm_Trilinos( aParameterList )
    {
#ifndef MORIS_HAVE_MUMPS_INTERFACE
        MORIS_ERROR( false, "Linear_Solver_MUMPS - MORIS was built without the MUMPS headers (MORIS_USE_MUMPS)." );
#endif
    }

    Linear_Solver_MUMPS::~Linear_Solver_MUMPS() = default;

    //------------------------------------------------------------------------------

    moris::sint
    Linear_Solver_MUMPS::solve_linear_system()
    {
        MORIS_ERROR( false, "Linear_Solver_MUMPS::solve_linear_system - needs a linear problem." );
        return 1;
    }

    //------------------------------------------------------------------------------

    void
    Linear_Solver_MUMPS::factorize( const Epetra_CrsMatrix& aMatrix )
    {
        // free the memory of the previous factorization first
        mFactorization.reset();
        mFactorizedMatrixId = 0;

#ifdef MORIS_HAVE_MUMPS_INTERFACE
        const Epetra_Map& tRowMap = aMatrix.RowMap();

        MORIS_ERROR( tRowMap.MaxAllGID() - tRowMap.MinAllGID() + 1 == tRowMap.NumGlobalElements(),
                "Linear_Solver_MUMPS::factorize - the ids of the rows must be consecutive." );

        // map with all rows on the first process
        mSerialMap    = std::make_unique< Epetra_Map >( -1, par_rank() == 0 ? tRowMap.NumGlobalElements() : 0, tRowMap.MinAllGID(), tRowMap.Comm() );
        mSerialImport = std::make_unique< Epetra_Import >( *mSerialMap, tRowMap );

        // translate the options
        const std::string& tSymmetry  = mParameterList.get< std::string >( "Symmetry" );
        const std::string& tPrecision = mParameterList.get< std::string >( "Precision" );

        MORIS_ERROR( tSymmetry == "unsymmetric" || tSymmetry == "symmetric" || tSymmetry == "positive_definite",
                "Linear_Solver_MUMPS - Symmetry must be unsymmetric, symmetric or positive_definite, not %s.",
                tSymmetry.c_str() );
        MORIS_ERROR( tPrecision == "double" || tPrecision == "single",
                "Linear_Solver_MUMPS - Precision must be double or single, not %s.",
                tPrecision.c_str() );

        MUMPS_Options tOptions;
        tOptions.mSymmetry         = tSymmetry == "unsymmetric" ? 0 : tSymmetry == "positive_definite" ? 1 : 2;
        tOptions.mOrdering         = mParameterList.get< sint >( "Ordering" );
        tOptions.mMemoryIncrease   = mParameterList.get< sint >( "Memory_Increase" );
        tOptions.mLowRankTolerance = mParameterList.get< real >( "Low_Rank_Tolerance" );

        // MUMPS only reads one triangle of a symmetric matrix and would silently solve another system
        if ( tOptions.mSymmetry != 0 )
        {
            Epetra_Vector tVector( tRowMap );
            Epetra_Vector tProduct( tRowMap );
            Epetra_Vector tTransposedProduct( tRowMap );
            real          tNorm       = 0.0;
            real          tDifference = 0.0;

            tVector.Random();
            aMatrix.Multiply( false, tVector, tProduct );
            aMatrix.Multiply( true, tVector, tTransposedProduct );
            tProduct.Norm2( &tNorm );
            tTransposedProduct.Update( 1.0, tProduct, -1.0 );
            tTransposedProduct.Norm2( &tDifference );

            MORIS_ERROR( tDifference <= 1.0e-10 * tNorm,
                    "Linear_Solver_MUMPS - Symmetry is %s but the matrix is not symmetric (relative difference %.2e). "
                    "Use Symmetry = unsymmetric, or symmetric weak forms such as the symmetric Nitsche method.",
                    tSymmetry.c_str(),
                    tDifference / tNorm );
        }

        if ( tPrecision == "single" )
        {
#ifdef MORIS_HAVE_MUMPS_SINGLE
            mFactorization = std::make_unique< MUMPS_Factorization_Impl< SMUMPS_STRUC_C, float, &call_smumps > >( aMatrix, tOptions );
#else
            MORIS_ERROR( false, "Linear_Solver_MUMPS - the MUMPS installation has no single precision library." );
#endif
        }
        else
        {
            mFactorization = std::make_unique< MUMPS_Factorization_Impl< DMUMPS_STRUC_C, double, &call_dmumps > >( aMatrix, tOptions );
        }
#endif
    }

    //------------------------------------------------------------------------------

    void
    Linear_Solver_MUMPS::apply_factorization( const Epetra_MultiVector& aRHS, Epetra_MultiVector& aLHS, bool aUseTranspose )
    {
        Epetra_MultiVector tSerial( *mSerialMap, aRHS.NumVectors() );

        tSerial.Import( aRHS, *mSerialImport, Insert );
        mFactorization->solve( tSerial.Values(), aRHS.NumVectors(), aUseTranspose );
        aLHS.Export( tSerial, *mSerialImport, Insert );
    }

    //------------------------------------------------------------------------------

    uint
    Linear_Solver_MUMPS::solve_with_refinement(
            const Epetra_CrsMatrix& aMatrix,
            const Epetra_Vector&    aRHS,
            Epetra_Vector&          aLHS,
            bool                    aUseTranspose )
    {
        const real tTolerance = mParameterList.get< real >( "Refinement_Tolerance" );
        const uint tMaxIter   = mParameterList.get< sint >( "Refinement_Max_Iter" );
        const uint tBasisSize = 30;

        aLHS.PutScalar( 0.0 );

        real tNormRHS = 0.0;
        aRHS.Norm2( &tNormRHS );
        if ( tNormRHS == 0.0 )
        {
            return 0;
        }

        Epetra_Vector tResidual( aRHS );
        real          tNorm = tNormRHS;
        uint          tIter = 0;

        while ( tNorm > tTolerance * tNormRHS && tIter < tMaxIter )
        {
            // orthonormal basis and its preconditioned vectors, Hessenberg matrix reduced by Givens rotations
            Vector< std::shared_ptr< Epetra_Vector > > tBasis;
            Vector< std::shared_ptr< Epetra_Vector > > tPreconditioned;
            Matrix< DDRMat >                           tHessenberg( tBasisSize + 1, tBasisSize, 0.0 );
            Matrix< DDRMat >                           tCos( tBasisSize, 1, 0.0 );
            Matrix< DDRMat >                           tSin( tBasisSize, 1, 0.0 );
            Matrix< DDRMat >                           tProjected( tBasisSize + 1, 1, 0.0 );

            tProjected( 0 ) = tNorm;
            tResidual.Scale( 1.0 / tNorm );
            tBasis.push_back( std::make_shared< Epetra_Vector >( tResidual ) );

            uint tSize = 0;
            while ( tSize < tBasisSize && tIter < tMaxIter && tNorm > tTolerance * tNormRHS )
            {
                tPreconditioned.push_back( std::make_shared< Epetra_Vector >( aRHS.Map() ) );
                tBasis.push_back( std::make_shared< Epetra_Vector >( aRHS.Map() ) );
                Epetra_Vector& tNext = *tBasis( tSize + 1 );

                this->apply_factorization( *tBasis( tSize ), *tPreconditioned( tSize ), aUseTranspose );
                aMatrix.Multiply( false, *tPreconditioned( tSize ), tNext );

                for ( uint iRow = 0; iRow <= tSize; iRow++ )
                {
                    tNext.Dot( *tBasis( iRow ), &tHessenberg( iRow, tSize ) );
                    tNext.Update( -tHessenberg( iRow, tSize ), *tBasis( iRow ), 1.0 );
                }
                real tNextNorm = 0.0;
                tNext.Norm2( &tNextNorm );
                if ( tNextNorm > 0.0 )
                {
                    tNext.Scale( 1.0 / tNextNorm );
                }

                // apply the previous rotations to the new column and eliminate its last entry
                for ( uint iRow = 0; iRow < tSize; iRow++ )
                {
                    const real tUpper                = tHessenberg( iRow, tSize );
                    const real tLower                = tHessenberg( iRow + 1, tSize );
                    tHessenberg( iRow, tSize )       = tCos( iRow ) * tUpper + tSin( iRow ) * tLower;
                    tHessenberg( iRow + 1, tSize )   = tCos( iRow ) * tLower - tSin( iRow ) * tUpper;
                }
                const real tDiagonal = std::hypot( tHessenberg( tSize, tSize ), tNextNorm );
                MORIS_ERROR( std::isfinite( tDiagonal ) && tDiagonal > 0.0,
                        "Linear_Solver_MUMPS - the correction of the approximate factorization broke down." );

                tCos( tSize )                = tHessenberg( tSize, tSize ) / tDiagonal;
                tSin( tSize )                = tNextNorm / tDiagonal;
                tHessenberg( tSize, tSize )  = tDiagonal;
                tProjected( tSize + 1 )      = -tSin( tSize ) * tProjected( tSize );
                tProjected( tSize )          = tCos( tSize ) * tProjected( tSize );

                tNorm = std::abs( tProjected( tSize + 1 ) );
                tSize++;
                tIter++;
            }

            // add the best combination of the preconditioned vectors
            for ( uint iColumn = tSize; iColumn-- > 0; )
            {
                for ( uint iOther = iColumn + 1; iOther < tSize; iOther++ )
                {
                    tProjected( iColumn ) -= tHessenberg( iColumn, iOther ) * tProjected( iOther );
                }
                tProjected( iColumn ) /= tHessenberg( iColumn, iColumn );
                aLHS.Update( tProjected( iColumn ), *tPreconditioned( iColumn ), 1.0 );
            }

            // true residual
            aMatrix.Multiply( false, aLHS, tResidual );
            tResidual.Update( 1.0, aRHS, -1.0 );
            tResidual.Norm2( &tNorm );
        }

        MORIS_LOG_INFO( "MUMPS correction: %u iterations, relative residual %.2e", tIter, tNorm / tNormRHS );

        // rounding limits the residual that can be reached, so only a clear miss is an error
        MORIS_ERROR( tNorm <= 10.0 * tTolerance * tNormRHS,
                "Linear_Solver_MUMPS - relative residual %.2e after %u corrections, Refinement_Tolerance is %.2e. "
                "Use Precision = double, a smaller Low_Rank_Tolerance, or a larger Refinement_Max_Iter.",
                tNorm / tNormRHS,
                tIter,
                tTolerance );

        return tIter;
    }

    //------------------------------------------------------------------------------

    moris::sint
    Linear_Solver_MUMPS::solve_linear_system(
            Linear_Problem* aLinearSystem,
            moris::sint     aIter )
    {
        Tracer tTracer( "LinearSolver", "MUMPS", "Solve" );

        mLinearSystem = aLinearSystem;

        const Epetra_CrsMatrix&   tMatrix = *aLinearSystem->get_matrix()->get_matrix();
        const Epetra_MultiVector& tRHS    = *dynamic_cast< Vector_Epetra* >( aLinearSystem->get_solver_RHS() )->get_epetra_vector();
        Epetra_MultiVector&       tLHS    = *dynamic_cast< Vector_Epetra* >( aLinearSystem->get_free_solver_LHS() )->get_epetra_vector();

        // a matrix that is the transpose of the factorized one can use the same factorization
        bool tUseTranspose = false;

        if ( mFactorizedMatrixId != 0 && aLinearSystem->get_matrix_id() == mFactorizedMatrixId )
        {
            MORIS_LOG_INFO( "Using the factorization of the previous solve again." );
        }
        else if ( mFactorizedMatrixId != 0 && aLinearSystem->get_transposed_matrix_id() == mFactorizedMatrixId )
        {
            MORIS_LOG_INFO( "Using the factorization of the transposed matrix." );
            tUseTranspose = true;
        }
        else
        {
            this->factorize( tMatrix );
            mFactorizedMatrixId = aLinearSystem->get_matrix_id();
        }

        const bool tIsApproximate = mParameterList.get< std::string >( "Precision" ) == "single"
                                 || mParameterList.get< real >( "Low_Rank_Tolerance" ) > 0.0;

        if ( tIsApproximate )
        {
            for ( int iRHS = 0; iRHS < tRHS.NumVectors(); iRHS++ )
            {
                this->solve_with_refinement( tMatrix, *tRHS( iRHS ), *tLHS( iRHS ), tUseTranspose );
            }
        }
        else
        {
            this->apply_factorization( tRHS, tLHS, tUseTranspose );
        }

        // the memory is only worth keeping if the factorization is used again
        if ( !aLinearSystem->is_matrix_used_again() )
        {
            mFactorization.reset();
            mFactorizedMatrixId = 0;
        }

        return 0;
    }
}    // namespace moris::dla
