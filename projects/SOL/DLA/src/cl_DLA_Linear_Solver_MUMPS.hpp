/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_DLA_Linear_Solver_MUMPS.hpp
 *
 */

#pragma once

#include <memory>

#include "Epetra_Import.h"
#include "Epetra_Map.h"
#include "Epetra_MultiVector.h"

#include "cl_DLA_Linear_Solver_Algorithm_Trilinos.hpp"

#include "fn_PRM_SOL_Parameters.hpp"

namespace moris::dla
{
    class Linear_Problem;

    //------------------------------------------------------------------------------

    /**
     * Factorization held by MUMPS, in double or single precision
     */
    class MUMPS_Factorization
    {
      public:
        virtual ~MUMPS_Factorization() = default;

        /**
         * Solves for all columns of a vector that is stored completely on the first process
         *
         * @param[in,out] aValues       right hand sides on input, solutions on output; only used on the first process
         * @param[in]     aNumRHS       number of columns
         * @param[in]     aUseTranspose whether to solve with the transposed matrix
         */
        virtual void solve( double* aValues, int aNumRHS, bool aUseTranspose ) = 0;
    };

    //------------------------------------------------------------------------------

    /**
     * Direct solver that calls MUMPS itself instead of going through Amesos. In addition to the Amesos wrapper it can
     *  - factorize a symmetric matrix in half the operations and memory (Symmetry),
     *  - factorize in single precision or with low-rank compression and correct the solution iteratively to a given
     *    residual (Precision, Low_Rank_Tolerance, Refinement_Tolerance),
     *  - keep the factorization and use it again for the transposed matrix of the adjoint solve
     *    (see NLA_reuse_jacobian_for_adjoint) and for further solves with the same matrix.
     */
    class Linear_Solver_MUMPS : public Linear_Solver_Algorithm_Trilinos
    {
      private:
        std::unique_ptr< MUMPS_Factorization > mFactorization;

        //! Identifier of the factorized matrix, see Linear_Problem::get_matrix_id
        uint mFactorizedMatrixId = 0;

        //! Map with all entries on the first process and the import from the distributed vectors to it
        std::unique_ptr< Epetra_Map >    mSerialMap;
        std::unique_ptr< Epetra_Import > mSerialImport;

        //------------------------------------------------------------------------------

        /**
         * applies the inverse of the factorized matrix
         */
        void apply_factorization( const Epetra_MultiVector& aRHS, Epetra_MultiVector& aLHS, bool aUseTranspose );

        /**
         * solves one right hand side by restarted GMRES with the factorization as right preconditioner. Used if the
         * factorization is approximate.
         *
         * @param[in] aUseTranspose whether aMatrix is the transpose of the factorized matrix
         *
         * @return number of iterations
         */
        uint solve_with_refinement(
                const Epetra_CrsMatrix& aMatrix,
                const Epetra_Vector&    aRHS,
                Epetra_Vector&          aLHS,
                bool                    aUseTranspose );

        void factorize( const Epetra_CrsMatrix& aMatrix );

      public:
        Linear_Solver_MUMPS( const Parameter_List& aParameterList = prm::create_linear_algorithm_parameter_list_mumps() );

        ~Linear_Solver_MUMPS() override;

        moris::sint solve_linear_system() override;

        moris::sint solve_linear_system( Linear_Problem* aLinearSystem, moris::sint aIter ) override;
    };
}    // namespace moris::dla
