/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_Input_Deck_Expressions.cpp
 *
 */

#include "cl_Input_Deck_Expressions.hpp"

#include <cctype>
#include <cstdlib>
#include <sstream>

namespace moris::deck
{
    namespace
    {
        /**
         * Recursive descent over the text, one function per level of precedence.
         */
        class Expression_Reader
        {
          private:
            const std::string& mText;
            size_t             mPosition = 0;

          public:
            explicit Expression_Reader( const std::string& aText )
                    : mText( aText )
            {
            }

            //----------------------------------------------------------------------------------------------------------

            Expression
            read()
            {
                Expression tExpression = this->read_sum();
                this->require( this->next() == '\0', "an operator" );
                return tExpression;
            }

          private:
            //----------------------------------------------------------------------------------------------------------

            void
            require( bool aIsMet, const char* aExpected )
            {
                MORIS_ERROR( aIsMet,
                        "Expected %s at position %lu of the expression \"%s\".",
                        aExpected,
                        static_cast< unsigned long >( mPosition + 1 ),
                        mText.c_str() );
            }

            //----------------------------------------------------------------------------------------------------------

            /**
             * Skips white space and gets the next character without reading it, or zero at the end.
             */
            char
            next()
            {
                while ( mPosition < mText.size() and std::isspace( static_cast< unsigned char >( mText[ mPosition ] ) ) )
                {
                    mPosition++;
                }
                return mPosition < mText.size() ? mText[ mPosition ] : '\0';
            }

            //----------------------------------------------------------------------------------------------------------

            Expression
            read_sum()
            {
                Expression tSum = this->read_product();
                while ( this->next() == '+' or this->next() == '-' )
                {
                    const bool tIsAddition = mText[ mPosition++ ] == '+';
                    Expression tTerm       = this->read_product();
                    tSum                   = tIsAddition ? tSum + tTerm : tSum - tTerm;
                }
                return tSum;
            }

            //----------------------------------------------------------------------------------------------------------

            Expression
            read_product()
            {
                Expression tProduct = this->read_factor();
                while ( this->next() == '*' or this->next() == '/' )
                {
                    const bool tIsMultiplication = mText[ mPosition++ ] == '*';
                    Expression tFactor           = this->read_factor();
                    tProduct                     = tIsMultiplication ? tProduct * tFactor : tProduct / tFactor;
                }
                return tProduct;
            }

            //----------------------------------------------------------------------------------------------------------

            Expression
            read_parentheses()
            {
                this->require( this->next() == '(', "(" );
                mPosition++;
                Expression tExpression = this->read_sum();
                this->require( this->next() == ')', ")" );
                mPosition++;
                return tExpression;
            }

            //----------------------------------------------------------------------------------------------------------

            /**
             * Reads a value and its exponent, if it has one. The power comes before a minus sign, so -2 ^ 2 is -4.
             */
            Expression
            read_factor()
            {
                if ( this->next() == '+' or this->next() == '-' )
                {
                    const bool tIsNegative = mText[ mPosition++ ] == '-';
                    Expression tFactor     = this->read_factor();
                    return tIsNegative ? -tFactor : tFactor;
                }

                Expression tValue = this->read_value();
                if ( this->next() != '^' )
                {
                    return tValue;
                }
                mPosition++;
                Expression            tExponent = this->read_factor();
                Vector< std::string > tCriteria;
                tExponent.collect_criteria( tCriteria );
                MORIS_ERROR( tCriteria.size() == 0, "The exponent in the expression \"%s\" has to be a number.", mText.c_str() );
                return pow( tValue, tExponent.evaluate( {}, {} ) );
            }

            //----------------------------------------------------------------------------------------------------------

            Expression
            read_value()
            {
                const char tNext = this->next();
                if ( tNext == '(' )
                {
                    return this->read_parentheses();
                }
                if ( std::isdigit( static_cast< unsigned char >( tNext ) ) or tNext == '.' )
                {
                    const char* tStart  = mText.c_str() + mPosition;
                    char*       tEnd    = nullptr;
                    const real  tNumber = std::strtod( tStart, &tEnd );
                    this->require( tEnd != tStart, "a number" );
                    mPosition += tEnd - tStart;
                    return Expression( tNumber );
                }
                if ( tNext == '\'' )
                {
                    const size_t tEnd = mText.find( '\'', mPosition + 1 );
                    this->require( tEnd != std::string::npos, "a closing quote for the name" );
                    const std::string tName = mText.substr( mPosition + 1, tEnd - mPosition - 1 );
                    mPosition               = tEnd + 1;
                    return criterion( tName );
                }

                const size_t tStart = mPosition;
                while ( mPosition < mText.size()
                        and ( std::isalnum( static_cast< unsigned char >( mText[ mPosition ] ) ) or mText[ mPosition ] == '_' ) )
                {
                    mPosition++;
                }
                this->require( mPosition > tStart, "a criterion, a number or (" );
                const std::string tName = mText.substr( tStart, mPosition - tStart );
                if ( this->next() == '(' )
                {
                    MORIS_ERROR( tName == "initial",
                            "Unknown function %s in the expression \"%s\". The only function is initial.",
                            tName.c_str(),
                            mText.c_str() );
                    return initial( this->read_parentheses() );
                }
                return criterion( tName );
            }
        };
    }    // namespace

    //------------------------------------------------------------------------------------------------------------------

    Expression
    read_expression( const std::string& aText )
    {
        return Expression_Reader( aText ).read();
    }

    //------------------------------------------------------------------------------------------------------------------

    Vector< Constraint >
    read_constraints( const std::string& aText )
    {
        Vector< Constraint > tConstraints;
        std::istringstream   tStream( aText );
        std::string          tText;
        while ( std::getline( tStream, tText, ';' ) )
        {
            if ( tText.find_first_not_of( " \t\r\n" ) == std::string::npos )
            {
                continue;
            }
            const size_t tComparison = tText.find_first_of( "<>=" );
            MORIS_ERROR( tComparison != std::string::npos and tComparison + 1 < tText.size() and tText[ tComparison + 1 ] == '=',
                    "The constraint \"%s\" needs one of <=, >= and ==.",
                    tText.c_str() );

            // An inequality constraint is met if its value is not above zero
            Expression tLeft  = read_expression( tText.substr( 0, tComparison ) );
            Expression tRight = read_expression( tText.substr( tComparison + 2 ) );
            Vector< std::string > tCriteria;
            tRight.collect_criteria( tCriteria );
            const bool tIsUpToOne = tText[ tComparison ] == '<' and tCriteria.size() == 0 and tRight.evaluate( {}, {} ) == 1.0;
            tConstraints.push_back( { tText[ tComparison ] == '>' ? tRight - tLeft : tLeft - tRight, tText[ tComparison ] == '=' ? 0 : 1, tIsUpToOne } );
        }
        return tConstraints;
    }

    //------------------------------------------------------------------------------------------------------------------
}    // namespace moris::deck
