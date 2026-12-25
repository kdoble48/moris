// Standalone timing of how Moris reads the "phase_table" parameter.
//
// The loop below is copied from string_to_matrix in projects/MRS/IOS/src/fn_Parsing_Tools.hpp, with
// std::vector in place of moris::Matrix. It was NOT run inside Moris. It shows that the parse cost grows
// with the square of the string length, because the remaining string is copied after every value.
//
// Build and run:  g++ -O2 -o phase_table_parse phase_table_parse.cpp && ./phase_table_parse 20

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

typedef unsigned int uint;

static void
string_to_matrix( const std::string &aString, std::vector< uint > &aMat )
{
    if ( !aString.empty() )
    {
        uint tCountRow = std::count( aString.begin(), aString.end(), ';' ) + 1;
        uint tCountCol = ( std::count( aString.begin(), aString.end(), ',' ) / tCountRow ) + 1;

        std::string tString( aString );
        aMat.resize( tCountRow * tCountCol );
        size_t tPos;
        tString = aString;

        uint tRowIndex;
        uint tColIndex;
        for ( tRowIndex = 0; tRowIndex < tCountRow; tRowIndex++ )
        {
            for ( tColIndex = 0; tColIndex < tCountCol - 1; tColIndex++ )
            {
                tPos = tString.find( ',' );
                if ( tPos < tString.size() )
                {
                    aMat[ tRowIndex * tCountCol + tColIndex ] = stod( tString.substr( 0, tPos ) );
                    tString                                   = tString.substr( tPos + 1, tString.size() );
                }
            }
            tPos = tString.find( ';' );
            if ( tPos < tString.size() )
            {
                aMat[ tRowIndex * tCountCol + tColIndex ] = stod( tString.substr( 0, tPos ) );
                tString                                   = tString.substr( tPos + 1, tString.size() );
            }
            else
            {
                aMat[ tRowIndex * tCountCol + tColIndex ] = stod( tString );
            }
        }
    }
}

int
main( int argc, char **argv )
{
    int tMaxGeometries = argc > 1 ? atoi( argv[ 1 ] ) : 18;
    printf( "geometries,entries,string_bytes,table_bytes,parse_seconds\n" );
    for ( int n = 2; n <= tMaxGeometries; n += 2 )
    {
        size_t      tEntries = size_t( 1 ) << n;
        std::string tTable;
        for ( size_t i = 0; i < tEntries; i++ )
        {
            tTable += ( i ? "," : "" ) + std::to_string( i % 3 );
        }
        std::vector< uint > tMat;
        auto                t0 = std::chrono::steady_clock::now();
        string_to_matrix( tTable, tMat );
        double tSeconds = std::chrono::duration< double >( std::chrono::steady_clock::now() - t0 ).count();
        printf( "%d,%zu,%zu,%zu,%.4f\n", n, tEntries, tTable.size(), tEntries * sizeof( uint ), tSeconds );
        fflush( stdout );
    }
    return 0;
}
