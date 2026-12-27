/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Input_Deck_Expressions.hpp
 *
 * Criteria expressions for the single-entry-point deck API (Deck API v2, see
 * doc/internal/DECK_API_RFC.md): an objective or constraint is written as a small
 * arithmetic expression over named criteria,
 *
 *     aDeck.objective( criterion( "IQIBulkStrainEnergy" ) / tSE0
 *                    + 0.2 * criterion( "IQIPerimeter" ) / tP0 );
 *     aDeck.constraint( criterion( "IQIBulkVolume" ) / tMaxMass - 1.0 <= 0.0 );
 *
 * replacing the seven hand-written OPT callback functions. The criteria index order
 * (GEN IQI_types, coupling contract C1) is assigned by the expression collector in
 * first-appearance order — it cannot be wired wrong by hand — and the criteria
 * gradients are derived from the expression tree by reverse-mode differentiation.
 */

#pragma once

#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <string>

#include "assert.hpp"
#include "moris_typedefs.hpp"
#include "cl_Vector.hpp"

namespace moris::deck
{
    //------------------------------------------------------------------------------------------------------------------

    /**
     * A node-based scalar expression over named criteria and constants.
     * Cheap to copy (shared nodes); combine with + - * /, unary minus and pow(). Only initial() keeps a state, which is the value of
     * its expression in the first evaluation.
     */
    class Expression
    {
      public:
        enum class Op
        {
            LEAF,     // named criterion
            CONST,    // constant
            ADD,
            SUB,
            MUL,
            DIV,
            NEG,
            POW,       // power with a constant exponent
            INITIAL    // value of the operand when it is evaluated for the first time
        };

        struct Node
        {
            Op                      mOp;
            real                    mValue = 0.0;    // CONST, exponent of POW, INITIAL (not a number until the first evaluation)
            std::string             mName;           // LEAF
            std::shared_ptr< Node > mLeft;
            std::shared_ptr< Node > mRight;
        };

      private:
        std::shared_ptr< Node > mRoot;

      public:
        Expression() = default;

        explicit Expression( std::shared_ptr< Node > aRoot )
                : mRoot( std::move( aRoot ) )
        {
        }

        /* implicit */ Expression( real aValue )
                : mRoot( std::make_shared< Node >( Node{ Op::CONST, aValue, "", nullptr, nullptr } ) )
        {
        }

        bool
        is_valid() const
        {
            return mRoot != nullptr;
        }

        const std::shared_ptr< Node >&
        root() const
        {
            return mRoot;
        }

        /**
         * Collects the names of all criteria in this expression in first-appearance
         * (depth-first, left-to-right) order, appending only names not yet present.
         *
         * @param aNames Criteria name list to append to
         */
        void
        collect_criteria( Vector< std::string >& aNames ) const
        {
            collect( mRoot, aNames );
        }

        /**
         * Evaluates the expression for given criteria values.
         *
         * @param aCriteria Criteria values
         * @param aIndexOf Name -> index map into aCriteria
         * @return Expression value
         */
        real
        evaluate(
                const Vector< real >&                  aCriteria,
                const std::map< std::string, uint >& aIndexOf ) const
        {
            return eval( mRoot, aCriteria, aIndexOf );
        }

        /**
         * Accumulates d(expression)/d(criteria) into aGradient by reverse-mode
         * differentiation of the tree.
         *
         * @param aCriteria Criteria values (needed for product/quotient rules)
         * @param aIndexOf Name -> index map into aCriteria
         * @param aGradient Gradient vector (size = number of criteria), accumulated into
         */
        void
        accumulate_gradient(
                const Vector< real >&                  aCriteria,
                const std::map< std::string, uint >& aIndexOf,
                Vector< real >&                        aGradient ) const
        {
            backprop( mRoot, 1.0, aCriteria, aIndexOf, aGradient );
        }

      private:
        static void
        collect( const std::shared_ptr< Node >& aNode, Vector< std::string >& aNames )
        {
            if ( aNode == nullptr )
            {
                return;
            }
            if ( aNode->mOp == Op::LEAF )
            {
                for ( const std::string& iName : aNames )
                {
                    if ( iName == aNode->mName )
                    {
                        return;
                    }
                }
                aNames.push_back( aNode->mName );
                return;
            }
            collect( aNode->mLeft, aNames );
            collect( aNode->mRight, aNames );
        }

        static real
        eval(
                const std::shared_ptr< Node >&        aNode,
                const Vector< real >&                 aCriteria,
                const std::map< std::string, uint >& aIndexOf )
        {
            MORIS_ERROR( aNode != nullptr, "deck::Expression - evaluating an empty expression." );

            switch ( aNode->mOp )
            {
                case Op::CONST:
                    return aNode->mValue;
                case Op::LEAF:
                {
                    std::map< std::string, uint >::const_iterator tIterator = aIndexOf.find( aNode->mName );
                    MORIS_ERROR( tIterator != aIndexOf.end(),
                            "deck::Expression - criterion '%s' is not tracked.", aNode->mName.c_str() );
                    return aCriteria( tIterator->second );
                }
                case Op::ADD:
                    return eval( aNode->mLeft, aCriteria, aIndexOf ) + eval( aNode->mRight, aCriteria, aIndexOf );
                case Op::SUB:
                    return eval( aNode->mLeft, aCriteria, aIndexOf ) - eval( aNode->mRight, aCriteria, aIndexOf );
                case Op::MUL:
                    return eval( aNode->mLeft, aCriteria, aIndexOf ) * eval( aNode->mRight, aCriteria, aIndexOf );
                case Op::DIV:
                    return eval( aNode->mLeft, aCriteria, aIndexOf ) / eval( aNode->mRight, aCriteria, aIndexOf );
                case Op::NEG:
                    return -eval( aNode->mLeft, aCriteria, aIndexOf );
                case Op::POW:
                    return std::pow( eval( aNode->mLeft, aCriteria, aIndexOf ), aNode->mValue );
                case Op::INITIAL:
                    if ( std::isnan( aNode->mValue ) )
                    {
                        aNode->mValue = eval( aNode->mLeft, aCriteria, aIndexOf );
                    }
                    return aNode->mValue;
                default:
                    MORIS_ERROR( false, "deck::Expression - unknown operation." );
                    return 0.0;
            }
        }

        static void
        backprop(
                const std::shared_ptr< Node >&        aNode,
                real                                  aSeed,
                const Vector< real >&                 aCriteria,
                const std::map< std::string, uint >& aIndexOf,
                Vector< real >&                       aGradient )
        {
            MORIS_ERROR( aNode != nullptr, "deck::Expression - differentiating an empty expression." );

            switch ( aNode->mOp )
            {
                case Op::CONST:
                case Op::INITIAL:
                    return;
                case Op::LEAF:
                {
                    std::map< std::string, uint >::const_iterator tIterator = aIndexOf.find( aNode->mName );
                    MORIS_ERROR( tIterator != aIndexOf.end(),
                            "deck::Expression - criterion '%s' is not tracked.", aNode->mName.c_str() );
                    aGradient( tIterator->second ) += aSeed;
                    return;
                }
                case Op::ADD:
                    backprop( aNode->mLeft, aSeed, aCriteria, aIndexOf, aGradient );
                    backprop( aNode->mRight, aSeed, aCriteria, aIndexOf, aGradient );
                    return;
                case Op::SUB:
                    backprop( aNode->mLeft, aSeed, aCriteria, aIndexOf, aGradient );
                    backprop( aNode->mRight, -aSeed, aCriteria, aIndexOf, aGradient );
                    return;
                case Op::MUL:
                {
                    real tLeftValue  = eval( aNode->mLeft, aCriteria, aIndexOf );
                    real tRightValue = eval( aNode->mRight, aCriteria, aIndexOf );
                    backprop( aNode->mLeft, aSeed * tRightValue, aCriteria, aIndexOf, aGradient );
                    backprop( aNode->mRight, aSeed * tLeftValue, aCriteria, aIndexOf, aGradient );
                    return;
                }
                case Op::DIV:
                {
                    real tLeftValue  = eval( aNode->mLeft, aCriteria, aIndexOf );
                    real tRightValue = eval( aNode->mRight, aCriteria, aIndexOf );
                    backprop( aNode->mLeft, aSeed / tRightValue, aCriteria, aIndexOf, aGradient );
                    backprop( aNode->mRight, -aSeed * tLeftValue / ( tRightValue * tRightValue ), aCriteria, aIndexOf, aGradient );
                    return;
                }
                case Op::NEG:
                    backprop( aNode->mLeft, -aSeed, aCriteria, aIndexOf, aGradient );
                    return;
                case Op::POW:
                {
                    real tBase = eval( aNode->mLeft, aCriteria, aIndexOf );
                    backprop( aNode->mLeft, aSeed * aNode->mValue * std::pow( tBase, aNode->mValue - 1.0 ), aCriteria, aIndexOf, aGradient );
                    return;
                }
                default:
                    MORIS_ERROR( false, "deck::Expression - unknown operation." );
            }
        }
    };

    //------------------------------------------------------------------------------------------------------------------

    /**
     * Creates a leaf expression referencing a criterion (an IQI tracked by GEN) by name.
     */
    inline Expression
    criterion( const std::string& aIqiName )
    {
        return Expression( std::make_shared< Expression::Node >(
                Expression::Node{ Expression::Op::LEAF, 0.0, aIqiName, nullptr, nullptr } ) );
    }

    //------------------------------------------------------------------------------------------------------------------

    inline Expression
    make_binary( Expression::Op aOp, const Expression& aLeft, const Expression& aRight )
    {
        MORIS_ERROR( aLeft.is_valid() && aRight.is_valid(), "deck::Expression - combining an empty expression." );
        return Expression( std::make_shared< Expression::Node >(
                Expression::Node{ aOp, 0.0, "", aLeft.root(), aRight.root() } ) );
    }

    inline Expression operator+( const Expression& aLeft, const Expression& aRight ) { return make_binary( Expression::Op::ADD, aLeft, aRight ); }
    inline Expression operator-( const Expression& aLeft, const Expression& aRight ) { return make_binary( Expression::Op::SUB, aLeft, aRight ); }
    inline Expression operator*( const Expression& aLeft, const Expression& aRight ) { return make_binary( Expression::Op::MUL, aLeft, aRight ); }
    inline Expression operator/( const Expression& aLeft, const Expression& aRight ) { return make_binary( Expression::Op::DIV, aLeft, aRight ); }

    inline Expression
    operator-( const Expression& aOperand )
    {
        MORIS_ERROR( aOperand.is_valid(), "deck::Expression - negating an empty expression." );
        return Expression( std::make_shared< Expression::Node >(
                Expression::Node{ Expression::Op::NEG, 0.0, "", aOperand.root(), nullptr } ) );
    }

    /**
     * A power with a constant exponent. A root of a sum of powers, such as pow( criterion( "IQIMaxStress" ), 1.0 / 8.0 ), has the
     * unit of a stress again. The value to raise has to be positive if the exponent is not a whole number.
     */
    inline Expression
    pow( const Expression& aBase, real aExponent )
    {
        MORIS_ERROR( aBase.is_valid(), "deck::Expression - power of an empty expression." );
        return Expression( std::make_shared< Expression::Node >(
                Expression::Node{ Expression::Op::POW, aExponent, "", aBase.root(), nullptr } ) );
    }

    /**
     * The value that an expression has in the first design, which stays the same from then on. It serves as a reference, as in
     * criterion( "IQIStrainEnergy" ) / initial( criterion( "IQIStrainEnergy" ) ). A restarted optimization has a new first design.
     */
    inline Expression
    initial( const Expression& aOperand )
    {
        MORIS_ERROR( aOperand.is_valid(), "deck::Expression - initial value of an empty expression." );
        return Expression( std::make_shared< Expression::Node >(
                Expression::Node{ Expression::Op::INITIAL, std::numeric_limits< real >::quiet_NaN(), "", aOperand.root(), nullptr } ) );
    }

    //------------------------------------------------------------------------------------------------------------------

    /**
     * A constraint: an expression plus its type (0 = equality, 1 = inequality),
     * produced by the comparison sugar below. MORIS convention: inequality
     * constraints are satisfied when the value is <= 0.
     */
    struct Constraint
    {
        Expression mExpression;
        sint       mType;                    // 0 = equality, 1 = inequality
        bool       mIsUpToOne = false;       // whether it was written as "... <= 1"
    };

    inline Constraint
    operator<=( const Expression& aLeft, real aRight )
    {
        return { aRight == 0.0 ? aLeft : aLeft - Expression( aRight ), 1 };
    }

    inline Constraint
    operator==( const Expression& aLeft, real aRight )
    {
        return { aRight == 0.0 ? aLeft : aLeft - Expression( aRight ), 0 };
    }

    //------------------------------------------------------------------------------------------------------------------

    /**
     * Reads an expression from text, such as "IQIStrainEnergy / initial( IQIStrainEnergy ) + 0.2 * IQIPerimeter". It can have
     * criteria names, numbers, + - * /, powers with a constant exponent such as IQIStress ^ 0.125, parentheses and initial(). Names
     * with other characters than letters, digits and underscores go in single quotes.
     *
     * @param aText Text to read
     * @return Expression
     */
    Expression read_expression( const std::string& aText );

    /**
     * Reads constraints from text, separated by semicolons. Each compares two expressions with <=, >= or ==, such as
     * "IQIVolume <= 0.5; IQIMass >= 1". Lower than is "&lt;=" in an XML file, where >= needs no such replacement.
     *
     * @param aText Text to read
     * @return Constraints
     */
    Vector< Constraint > read_constraints( const std::string& aText );

    //------------------------------------------------------------------------------------------------------------------

}    // namespace moris::deck
