/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Geometry_Engine.cpp
 *
 */

// MRS
#include <unordered_map>
#include <cmath>
#include <algorithm>

#include "cl_Module_Parameter_Lists.hpp"
#include "fn_Parsing_Tools.hpp"
#include "cl_Tracer.hpp"
#include "cl_Library_IO.hpp"

// GEN
#include "cl_GEN_Geometry_Engine.hpp"
#include "cl_GEN_Level_Set_Geometry.hpp"
#include "fn_linsolve.hpp"
#include "GEN_Data_Types.hpp"
#include "cl_GEN_Design_Factory.hpp"
#include "cl_GEN_BSpline_Field.hpp"
#include "cl_GEN_Summed_Fields.hpp"
#include "cl_GEN_Background_Node.hpp"
#include "cl_GEN_Basis_Node.hpp"
#include "cl_GEN_Parent_Node.hpp"

// MTK
#include "cl_MTK_Mesh_Factory.hpp"
#include "cl_MTK_Integration_Mesh.hpp"
#include "cl_MTK_Interpolation_Mesh.hpp"
#include "cl_MTK_Field.hpp"
#include "cl_MTK_Writer_Exodus.hpp"

// SOL TODO if we move this out of SOL, GEN doesn't have to depend on it
#include "cl_SOL_Matrix_Vector_Factory.hpp"
#include "cl_SOL_Dist_Map.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------
    // PUBLIC
    //--------------------------------------------------------------------------------------------------------------

    Geometry_Engine::Geometry_Engine(
            Module_Parameter_Lists  aParameterLists,
            const std::shared_ptr< Library_IO >& aLibrary,
            mtk::Mesh*                           aMesh )
            : mNodeManager( aMesh )
            , mPhaseTable( create_phase_table( aParameterLists, aLibrary ) )
            , mPDVHostManager( mNodeManager )
    {
        // Tracer
        Tracer tTracer( "GEN", "Create geometry engine" );

        // Requested IQIs
        mRequestedIQIs = aParameterLists( 0 )( 0 ).get_vector< std::string >( "IQI_types" );

        // Geometries
        mGeometryFieldFile = aParameterLists( 0 )( 0 ).get< std::string >( "geometry_field_file" );
        mOutputMeshFile    = aParameterLists( 0 )( 0 ).get< std::string >( "output_mesh_file" );
        mTimeOffset        = aParameterLists( 0 )( 0 ).get< real >( "time_offset" );

        // Create designs with the factory
        for ( uint iParameterIndex = 2; iParameterIndex < aParameterLists.size(); iParameterIndex++ )
        {
            aParameterLists( 1 ).append( aParameterLists( iParameterIndex ) );
        }
        Design_Factory tDesignFactory( aParameterLists( 1 ), mADVManager, aLibrary, aMesh, mNodeManager );

        // Set primitive ADVs FIXME don't copy, store in one place to begin with
        // mADVManager.mADVs is not cleared: the designs' ADVs read from it until distribute_advs() points them to mPrimitiveADVs
        mInitialPrimitiveADVs = mADVManager.mADVs;

        // Get geometries and properties from the factory
        mGeometries = tDesignFactory.get_geometries();
        mProperties = tDesignFactory.get_properties();

        MORIS_ERROR( mGeometries.size() <= MAX_GEOMETRIES,
                "Number of geometries exceeds MAX_GEOMETRIES, please change this in GEN_Data_Types.hpp" );

        // Tell each geometry its position in the decomposition order
        this->reset_decomposition_order();
        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            mGeometries( iGeometryIndex )->start_field_evaluation_log( iGeometryIndex );
        }

        // Set requested PDVs
        Vector< std::string > tRequestedPDVNames = aParameterLists( 0 )( 0 ).get_vector< std::string >( "PDV_types" );
        Vector< PDV_Type >    tRequestedPDVTypes( tRequestedPDVNames.size() );

        map< std::string, PDV_Type > tPDVTypeMap = get_pdv_type_map();

        for ( uint tPDVTypeIndex = 0; tPDVTypeIndex < tRequestedPDVTypes.size(); tPDVTypeIndex++ )
        {
            tRequestedPDVTypes( tPDVTypeIndex ) = tPDVTypeMap[ tRequestedPDVNames( tPDVTypeIndex ) ];
        }
        mPDVHostManager.set_requested_interpolation_pdv_types( tRequestedPDVTypes );

        // Initialize PDV type list
        this->initialize_pdv_type_list();

        // Print the phase table if requested
        if ( aParameterLists( 0 )( 0 ).get< bool >( "print_phase_table" ) and par_rank() == 0 )
        {
            mPhaseTable.print();
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometry_Engine::Geometry_Engine(
            mtk::Interpolation_Mesh*   aMesh,
            Geometry_Engine_Parameters aParameters )
            : mNodeManager( aMesh )
            , mGeometries( aParameters.mGeometries )
            , mProperties( aParameters.mProperties )
            , mPhaseTable( create_phase_table( aParameters.mGeometries.size(), aParameters.mBulkPhases ) )
            , mADVManager( aParameters.mADVManager )
            , mInitialPrimitiveADVs( aParameters.mADVManager.mADVs )
            , mTimeOffset( aParameters.mTimeOffset )
            , mPDVHostManager( mNodeManager )
    {
        // Tracer
        Tracer tTracer( "GEN", "Create geometry engine" );

        // Tell each geometry its position in the decomposition order
        this->reset_decomposition_order();
        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            mGeometries( iGeometryIndex )->start_field_evaluation_log( iGeometryIndex );
        }

        // Create integration mesh
        mtk::Integration_Mesh* tIntegrationMesh = create_integration_mesh_from_interpolation_mesh(
                aMesh->get_mesh_type(),
                aMesh );

        // Register mesh pair
        mtk::Mesh_Pair tMeshPair( aMesh, tIntegrationMesh );

        // Distribute ADVs
        this->distribute_advs( tMeshPair );
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometry_Engine::~Geometry_Engine()
    {
        // Delete stored distributed vectors
        delete mOwnedADVs;
        delete mPrimitiveADVs;

        // Delete queued intersection node, in case it wasn't admitted
        delete mQueuedIntersectionNode;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::set_advs( const Vector< real >& aNewADVs )
    {
        // ADV filter: keep the optimizer's variables, give the fields the filtered coefficients
        Vector< real > tFilteredADVs;
        if ( this->has_adv_filter() )
        {
            mUnfilteredADVs = aNewADVs;
            tFilteredADVs   = this->apply_adv_filter( aNewADVs );
        }
        const Vector< real >& tCoefficients = this->has_adv_filter() ? tFilteredADVs : aNewADVs;

        // Set new ADVs
        mOwnedADVs->vec_put_scalar( 0 );
        mOwnedADVs->replace_global_values( mFullADVIds, tCoefficients );
        mOwnedADVs->vector_global_assembly();
        mPrimitiveADVs->import_local_to_global( *mOwnedADVs );

        // Import ADVs into fields that need it
        for ( uint tGeometryIndex = 0; tGeometryIndex < mGeometries.size(); tGeometryIndex++ )
        {
            mGeometries( tGeometryIndex )->import_advs( mOwnedADVs );
        }
        for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
        {
            mProperties( tPropertyIndex )->import_advs( mOwnedADVs );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint >
    Geometry_Engine::get_design_determining_adv_ids( const std::string& aDesignName )
    {
        for ( uint tGeometryIndex = 0; tGeometryIndex < mGeometries.size(); tGeometryIndex++ )
        {
            if ( mGeometries( tGeometryIndex )->get_name() == aDesignName )
            {
                return mGeometries( tGeometryIndex )->get_field()->get_coefficient_adv_ids();
            }
        }
        for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
        {
            if ( mProperties( tPropertyIndex )->get_name() == aDesignName )
            {
                return mProperties( tPropertyIndex )->get_field()->get_coefficient_adv_ids();
            }
        }
        return Vector< sint >( 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint >
    Geometry_Engine::get_design_adv_positions( const std::string& aDesignName )
    {
        return this->get_adv_positions( this->get_design_determining_adv_ids( aDesignName ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint >
    Geometry_Engine::get_adv_positions( const Vector< sint >& aADVIds ) const
    {
        // global ADV ID -> position in the full ADV vector
        std::unordered_map< sint, sint > tPositionOfId;
        tPositionOfId.reserve( mFullADVIds.size() );
        for ( uint iPosition = 0; iPosition < mFullADVIds.size(); iPosition++ )
        {
            tPositionOfId[ mFullADVIds( iPosition ) ] = (sint)iPosition;
        }

        Vector< sint > tPositions( aADVIds.size(), -1 );
        for ( uint iCoefficient = 0; iCoefficient < aADVIds.size(); iCoefficient++ )
        {
            std::unordered_map< sint, sint >::const_iterator tFound = tPositionOfId.find( aADVIds( iCoefficient ) );
            if ( tFound != tPositionOfId.end() )
            {
                tPositions( iCoefficient ) = tFound->second;
            }
        }
        return tPositions;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::string >
    Geometry_Engine::get_additive_discretized_design_names() const
    {
        Vector< std::string > tNames;
        for ( const std::shared_ptr< Geometry >& iGeometry : mGeometries )
        {
            if ( iGeometry->uses_additive_discretization() )
            {
                tNames.push_back( iGeometry->get_name() );
            }
        }
        for ( const std::shared_ptr< Property >& iProperty : mProperties )
        {
            if ( iProperty->uses_additive_discretization() )
            {
                tNames.push_back( iProperty->get_name() );
            }
        }
        return tNames;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::has_additive_discretized_designs() const
    {
        return this->get_additive_discretized_design_names().size() > 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< real >&
    Geometry_Engine::get_advs()
    {
        // Create full ADVs
        sol::Matrix_Vector_Factory tDistributedFactory;

        sol::Dist_Map*    tFullMap    = tDistributedFactory.create_map( mFullADVIds );
        sol::Dist_Vector* tFullVector = tDistributedFactory.create_vector( tFullMap, 1, false, true );

        // Import ADVs
        tFullVector->import_local_to_global( *mOwnedADVs );

        // Extract copy
        tFullVector->extract_copy( mADVManager.mADVs );

        // Delete full ADVs/map
        delete tFullVector;

        // ADV filter: the optimizer's variables, not the filtered coefficients (before the first set_advs() they are the
        // initial coefficients)
        if ( this->has_adv_filter() and mUnfilteredADVs.size() == mADVManager.mADVs.size() )
        {
            mADVManager.mADVs = mUnfilteredADVs;
        }

        return mADVManager.mADVs;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Geometry_Engine::set_initial_primitive_advs( const Vector< real >& aADVs )
    {
        MORIS_ERROR( not mPrimitiveADVs,
                "Geometry_Engine::set_initial_primitive_advs() - the ADVs have been distributed already; use set_advs()." );
        MORIS_ERROR( aADVs.size() == mInitialPrimitiveADVs.size(),
                "Geometry_Engine::set_initial_primitive_advs() - %zu values for %zu primitive ADVs.",
                aADVs.size(),
                mInitialPrimitiveADVs.size() );

        // the designs look their ADVs up in mADVManager.mADVs until distribute_advs() points them to mPrimitiveADVs,
        // so the values are replaced in place; distribute_advs() starts from mInitialPrimitiveADVs
        real tMaxChange = 0.0;
        for ( uint iADV = 0; iADV < aADVs.size(); iADV++ )
        {
            tMaxChange                = std::max( tMaxChange, std::abs( aADVs( iADV ) - mADVManager.mADVs( iADV ) ) );
            mADVManager.mADVs( iADV ) = aADVs( iADV );
        }
        mInitialPrimitiveADVs = aADVs;

        // fields that copy their variables (user-defined fields) refresh them from the ADV vector; before the
        // distribution there is no distributed vector to import from
        for ( const std::shared_ptr< Geometry >& iGeometry : mGeometries )
        {
            if ( std::dynamic_pointer_cast< Level_Set_Geometry >( iGeometry ) )
            {
                iGeometry->import_advs( nullptr );
            }
        }
        for ( const std::shared_ptr< Property >& iProperty : mProperties )
        {
            iProperty->import_advs( nullptr );
        }
        return tMaxChange;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_num_primitive_advs() const
    {
        return mInitialPrimitiveADVs.size();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::advs_distributed() const
    {
        return mPrimitiveADVs != nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------

    // whether any design filters its B-spline coefficients
    bool
    Geometry_Engine::has_adv_filter() const
    {
        return mHasADVFilter;
    }

    //--------------------------------------------------------------------------------------------------------------

    // F * aADVs: filtered rows are weighted averages, all other entries pass through
    Vector< real >
    Geometry_Engine::apply_adv_filter( const Vector< real >& aADVs ) const
    {
        // start from the identity
        Vector< real > tFiltered = aADVs;

        // replace each filtered entry by the weighted average of its columns
        for ( const ADV_Filter_Row& iRow : mADVFilterRows )
        {
            real tValue = 0.0;
            for ( uint iColumn = 0; iColumn < iRow.mColumns.size(); iColumn++ )
            {
                tValue += iRow.mWeights( iColumn ) * aADVs( iRow.mColumns( iColumn ) );
            }
            tFiltered( iRow.mPosition ) = tValue;
        }
        return tFiltered;
    }

    //--------------------------------------------------------------------------------------------------------------

    // F^T * aValues: each filtered row distributes its value to its columns with its weights
    Vector< real >
    Geometry_Engine::apply_adv_filter_transpose( const Vector< real >& aValues ) const
    {
        // start from the identity and remove the identity part of the filtered rows
        Vector< real > tResult = aValues;
        for ( const ADV_Filter_Row& iRow : mADVFilterRows )
        {
            tResult( iRow.mPosition ) -= aValues( iRow.mPosition );
        }

        // scatter each filtered row's value to its columns
        for ( const ADV_Filter_Row& iRow : mADVFilterRows )
        {
            for ( uint iColumn = 0; iColumn < iRow.mColumns.size(); iColumn++ )
            {
                tResult( iRow.mColumns( iColumn ) ) += iRow.mWeights( iColumn ) * aValues( iRow.mPosition );
            }
        }
        return tResult;
    }

    //--------------------------------------------------------------------------------------------------------------

    // filter rows of every geometry with adv_filter_radius > 0, on processor 0's full ADV vector. The optimizer's ADVs and
    // the criteria sensitivities live on processor 0 only, so F and F^T act there and no other processor needs the rows
    void
    Geometry_Engine::build_adv_filter()
    {
        mHasADVFilter = false;
        mADVFilterRows.clear();
        mUnfilteredADVs.clear();

        // global ADV ID -> position in the full ADV vector (processor 0 holds the full vector)
        ADV_Position_Map tPositionOfId;
        for ( uint iPosition = 0; iPosition < mFullADVIds.size(); iPosition++ )
        {
            tPositionOfId[ mFullADVIds( iPosition ) ] = iPosition;
        }

        for ( const std::shared_ptr< Geometry >& iGeometry : mGeometries )
        {
            // skip unfiltered geometries
            real tRadius = iGeometry->get_adv_filter_radius();
            MORIS_ERROR( tRadius >= 0.0, "Geometry_Engine: adv_filter_radius of %s must be >= 0 (0 = off).", iGeometry->get_name().c_str() );
            if ( tRadius == 0.0 )
            {
                continue;
            }
            mHasADVFilter = true;

            // the filter acts on B-spline coefficients
            // an additive geometry is its original field plus a B-spline correction, the last field of the sum: filter the correction
            std::shared_ptr< Field > tField = iGeometry->get_field();
            if ( const auto tSummedFields = std::dynamic_pointer_cast< Summed_Fields >( tField ) )
            {
                const Vector< std::shared_ptr< Field > >& tSummands = tSummedFields->get_fields();
                tField                                              = tSummands( tSummands.size() - 1 );
            }
            std::shared_ptr< BSpline_Field > tBSplineField = std::dynamic_pointer_cast< BSpline_Field >( tField );
            MORIS_ERROR( tBSplineField != nullptr,
                    "Geometry_Engine: adv_filter_radius needs a B-spline discretized level set (discretization_mesh_index >= 0): %s",
                    iGeometry->get_name().c_str() );

            // Greville coordinates and ADV IDs of the coefficients of all processors
            Matrix< DDRMat > tCoordinates;
            Vector< sint >   tADVIds;
            tBSplineField->get_coefficient_coordinates( tCoordinates, tADVIds );
            if ( par_size() > 1 )
            {
                Geometry_Engine::gather_coefficient_coordinates( tCoordinates, tADVIds );
                if ( par_rank() > 0 )
                {
                    continue;
                }
            }

            // filter rows of this field
            std::string tType = iGeometry->get_adv_filter_type();
            MORIS_ERROR( tType == "linear" or tType == "helmholtz",
                    "Geometry_Engine: adv_filter_type of %s must be \"linear\" or \"helmholtz\", not \"%s\".",
                    iGeometry->get_name().c_str(),
                    tType.c_str() );
            uint tNumEntries      = tType == "linear"
                                          ? this->add_adv_filter_rows( tCoordinates, tADVIds, tRadius, tPositionOfId )
                                          : this->add_helmholtz_filter_rows( tCoordinates, tADVIds, tBSplineField->get_bspline_order(), tRadius, tPositionOfId );
            uint tNumCoefficients = tCoordinates.n_rows();

            // a radius below the coefficient spacing leaves every coefficient its own only neighbor
            if ( tNumEntries <= tNumCoefficients )
            {
                MORIS_LOG_WARNING( "ADV filter on %s: radius %g averages no neighbors (radius below the coefficient spacing); the filter is the identity",
                        iGeometry->get_name().c_str(),
                        tRadius );
            }

            MORIS_LOG_INFO( "ADV filter (%s) on %s: radius %g, %u coefficients, %.2f ADVs per filtered coefficient",
                    tType.c_str(),
                    iGeometry->get_name().c_str(),
                    tRadius,
                    tNumCoefficients,
                    tNumCoefficients > 0 ? (real)tNumEntries / tNumCoefficients : 0.0 );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // coordinates and ADV IDs of all processors' coefficients on processor 0
    void
    Geometry_Engine::gather_coefficient_coordinates(
            Matrix< DDRMat >& aCoordinates,
            Vector< sint >&   aADVIds )
    {
        // ADV IDs as a matrix, for the communication
        Matrix< IdMat > tLocalIds( aADVIds.size(), 1 );
        for ( uint iCoefficient = 0; iCoefficient < aADVIds.size(); iCoefficient++ )
        {
            tLocalIds( iCoefficient ) = aADVIds( iCoefficient );
        }

        Vector< Matrix< DDRMat > > tAllCoordinates;
        Vector< Matrix< IdMat > >  tAllIds;
        gatherv_mats( aCoordinates, tAllCoordinates );
        gatherv_mats( tLocalIds, tAllIds );

        // only processor 0 receives
        aADVIds.clear();
        if ( par_rank() > 0 )
        {
            aCoordinates.set_size( 0, 0 );
            return;
        }

        // stack the processors' lists
        uint tNumDimensions   = aCoordinates.n_cols();
        uint tNumCoefficients = 0;
        for ( const Matrix< IdMat >& iIds : tAllIds )
        {
            tNumCoefficients += iIds.numel();
        }
        aCoordinates.set_size( tNumCoefficients, tNumDimensions );
        aADVIds.reserve( tNumCoefficients );
        for ( uint iProcessor = 0; iProcessor < tAllIds.size(); iProcessor++ )
        {
            for ( uint iCoefficient = 0; iCoefficient < tAllIds( iProcessor ).numel(); iCoefficient++ )
            {
                for ( uint iDimension = 0; iDimension < tNumDimensions; iDimension++ )
                {
                    aCoordinates( aADVIds.size(), iDimension ) = tAllCoordinates( iProcessor )( iCoefficient, iDimension );
                }
                aADVIds.push_back( tAllIds( iProcessor )( iCoefficient ) );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // filter rows of one field: weights max( 0, r - |x_i - x_j| ), normalized per row (Kreissl and Maute 2012, Eq. 12)
    uint
    Geometry_Engine::add_adv_filter_rows(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< sint >&   aADVIds,
            real                    aRadius,
            const ADV_Position_Map& aPositionOfId )
    {
        uint tNumCoefficients = aCoordinates.n_rows();
        uint tDimensions      = aCoordinates.n_cols();

        // sort the coefficients into buckets of edge length r: all neighbors within r lie in the 3^d surrounding buckets
        Filter_Buckets              tBuckets;
        Vector< Filter_Bucket_Key > tKeys( tNumCoefficients );
        for ( uint iCoefficient = 0; iCoefficient < tNumCoefficients; iCoefficient++ )
        {
            Filter_Bucket_Key tKey = { 0, 0, 0 };
            for ( uint iDimension = 0; iDimension < tDimensions; iDimension++ )
            {
                tKey[ iDimension ] = (sint)std::floor( aCoordinates( iCoefficient, iDimension ) / aRadius );
            }
            tKeys( iCoefficient ) = tKey;
            tBuckets[ tKey ].push_back( iCoefficient );
        }

        // offsets to the surrounding buckets (3 x 3 in 2D, 3 x 3 x 3 in 3D)
        sint                        tOffsetLimitZ = tDimensions > 2 ? 1 : 0;
        Vector< Filter_Bucket_Key > tBucketOffsets;
        for ( sint iX = -1; iX <= 1; iX++ )
        {
            for ( sint iY = -1; iY <= 1; iY++ )
            {
                for ( sint iZ = -tOffsetLimitZ; iZ <= tOffsetLimitZ; iZ++ )
                {
                    tBucketOffsets.push_back( { iX, iY, iZ } );
                }
            }
        }

        uint tNumEntries = 0;
        for ( uint iCoefficient = 0; iCoefficient < tNumCoefficients; iCoefficient++ )
        {
            // coefficients without an ADV have no row
            ADV_Position_Map::const_iterator tRowPosition = aPositionOfId.find( aADVIds( iCoefficient ) );
            if ( tRowPosition == aPositionOfId.end() )
            {
                continue;
            }
            ADV_Filter_Row tRow;
            tRow.mPosition  = tRowPosition->second;
            real tWeightSum = 0.0;

            // weights of all coefficients within the radius, from the surrounding buckets
            for ( const Filter_Bucket_Key& iOffset : tBucketOffsets )
            {
                Filter_Bucket_Key tNeighborKey = { tKeys( iCoefficient )[ 0 ] + iOffset[ 0 ],
                    tKeys( iCoefficient )[ 1 ] + iOffset[ 1 ],
                    tKeys( iCoefficient )[ 2 ] + iOffset[ 2 ] };

                Filter_Buckets::const_iterator tBucket = tBuckets.find( tNeighborKey );
                if ( tBucket == tBuckets.end() )
                {
                    continue;
                }
                for ( uint iNeighbor : tBucket->second )
                {
                    // distance between the two Greville points
                    real tDistanceSquared = 0.0;
                    for ( uint iDimension = 0; iDimension < tDimensions; iDimension++ )
                    {
                        real tDelta = aCoordinates( iCoefficient, iDimension ) - aCoordinates( iNeighbor, iDimension );
                        tDistanceSquared += tDelta * tDelta;
                    }

                    // linear cone weight, for neighbors that are ADVs
                    real                             tWeight         = aRadius - std::sqrt( tDistanceSquared );
                    ADV_Position_Map::const_iterator tColumnPosition = aPositionOfId.find( aADVIds( iNeighbor ) );
                    if ( tWeight > 0.0 and tColumnPosition != aPositionOfId.end() )
                    {
                        tRow.mColumns.push_back( tColumnPosition->second );
                        tRow.mWeights.push_back( tWeight );
                        tWeightSum += tWeight;
                    }
                }
            }

            // normalize the row
            for ( uint iColumn = 0; iColumn < tRow.mWeights.size(); iColumn++ )
            {
                tRow.mWeights( iColumn ) /= tWeightSum;
            }
            tNumEntries += tRow.mColumns.size();
            mADVFilterRows.push_back( tRow );
        }
        return tNumEntries;
    }

    //--------------------------------------------------------------------------------------------------------------

    // value ( aDerivative = false ) or first derivative of the uniform cardinal B-spline of degree aDegree, support [0, aDegree + 1]
    static real
    cardinal_bspline(
            uint aDegree,
            real aT,
            bool aDerivative )
    {
        if ( aDerivative )
        {
            return aDegree == 0 ? 0.0 : cardinal_bspline( aDegree - 1, aT, false ) - cardinal_bspline( aDegree - 1, aT - 1.0, false );
        }
        if ( aDegree == 0 )
        {
            return ( aT >= 0.0 and aT < 1.0 ) ? 1.0 : 0.0;
        }
        return ( aT * cardinal_bspline( aDegree - 1, aT, false ) + ( aDegree + 1.0 - aT ) * cardinal_bspline( aDegree - 1, aT - 1.0, false ) ) / aDegree;
    }

    //--------------------------------------------------------------------------------------------------------------

    // 1D Galerkin mass and stiffness matrices of aNumBasis uniform B-splines of degree aDegree and spacing aSpacing whose
    // Greville points start at aFirstGreville, integrated over the domain they cover (aNumBasis - aDegree cells)
    static void
    bspline_mass_stiffness_1d(
            uint              aNumBasis,
            uint              aDegree,
            real              aSpacing,
            real              aFirstGreville,
            Matrix< DDRMat >& aMass,
            Matrix< DDRMat >& aStiffness )
    {
        aMass.set_size( aNumBasis, aNumBasis, 0.0 );
        aStiffness.set_size( aNumBasis, aNumBasis, 0.0 );

        // domain start: the first Greville point lies ( degree - 1 ) / 2 spacings before it
        real tDomainStart = aFirstGreville + 0.5 * ( aDegree - 1.0 ) * aSpacing;
        uint tNumCells    = aNumBasis - aDegree;

        // Gauss-Legendre points on [0, 1] (exact for the degree-2p products up to degree 3)
        const real tPoints[ 4 ]  = { 0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263 };
        const real tWeights[ 4 ] = { 0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269 };
        MORIS_ERROR( aDegree <= 3, "Geometry_Engine: the Helmholtz ADV filter supports B-splines up to order 3." );

        for ( uint iCell = 0; iCell < tNumCells; iCell++ )
        {
            for ( uint iPoint = 0; iPoint < 4; iPoint++ )
            {
                real tX      = tDomainStart + ( iCell + tPoints[ iPoint ] ) * aSpacing;
                real tWeight = tWeights[ iPoint ] * aSpacing;
                for ( uint iBasis = 0; iBasis < aNumBasis; iBasis++ )
                {
                    // basis i: support starts ( degree + 1 ) / 2 spacings before its Greville point
                    real tTi = ( tX - aFirstGreville - iBasis * aSpacing ) / aSpacing + 0.5 * ( aDegree + 1.0 );
                    real tNi = cardinal_bspline( aDegree, tTi, false );
                    real tDi = cardinal_bspline( aDegree, tTi, true ) / aSpacing;
                    if ( tNi == 0.0 and tDi == 0.0 )
                    {
                        continue;
                    }
                    for ( uint jBasis = 0; jBasis < aNumBasis; jBasis++ )
                    {
                        real tTj = ( tX - aFirstGreville - jBasis * aSpacing ) / aSpacing + 0.5 * ( aDegree + 1.0 );
                        aMass( iBasis, jBasis ) += tWeight * tNi * cardinal_bspline( aDegree, tTj, false );
                        aStiffness( iBasis, jBasis ) += tWeight * tDi * cardinal_bspline( aDegree, tTj, true ) / aSpacing;
                    }
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    // Helmholtz filter rows of one field: F = ( M + r^2 K )^-1 M on the field's uniform B-spline lattice
    uint
    Geometry_Engine::add_helmholtz_filter_rows(
            const Matrix< DDRMat >& aCoordinates,
            const Vector< sint >&   aADVIds,
            uint                    aOrder,
            real                    aRadius,
            const ADV_Position_Map& aPositionOfId )
    {
        uint tNumCoefficients = aCoordinates.n_rows();
        uint tDimensions      = aCoordinates.n_cols();

        // lattice of the Greville points: first point, spacing and size per dimension
        real tFirst[ 3 ]   = { 0.0, 0.0, 0.0 };
        real tSpacing[ 3 ] = { 1.0, 1.0, 1.0 };
        uint tSize[ 3 ]    = { 1, 1, 1 };
        for ( uint iDimension = 0; iDimension < tDimensions; iDimension++ )
        {
            Vector< real > tValues( tNumCoefficients );
            for ( uint iCoefficient = 0; iCoefficient < tNumCoefficients; iCoefficient++ )
            {
                tValues( iCoefficient ) = aCoordinates( iCoefficient, iDimension );
            }
            std::sort( tValues.begin(), tValues.end() );
            Vector< real > tUnique = { tValues( 0 ) };
            for ( real iValue : tValues )
            {
                if ( iValue - tUnique( tUnique.size() - 1 ) > 1e-9 * ( 1.0 + std::abs( iValue ) ) )
                {
                    tUnique.push_back( iValue );
                }
            }
            MORIS_ERROR( tUnique.size() > aOrder, "Geometry_Engine: Helmholtz ADV filter needs more coefficients than the B-spline order per dimension." );
            tFirst[ iDimension ]   = tUnique( 0 );
            tSize[ iDimension ]    = tUnique.size();
            tSpacing[ iDimension ] = ( tUnique( tUnique.size() - 1 ) - tUnique( 0 ) ) / ( tUnique.size() - 1 );
        }
        uint tNumLattice = tSize[ 0 ] * tSize[ 1 ] * tSize[ 2 ];
        MORIS_ERROR( tNumLattice == tNumCoefficients,
                "Geometry_Engine: Helmholtz ADV filter needs a uniform tensor B-spline lattice (no refinement): %u coefficients on a %u x %u x %u lattice",
                tNumCoefficients,
                tSize[ 0 ],
                tSize[ 1 ],
                tSize[ 2 ] );
        MORIS_ERROR( tNumLattice <= 20000, "Geometry_Engine: Helmholtz ADV filter forms F densely; %u coefficients is too many.", tNumLattice );

        // lattice index of every coefficient (uniform spacing checked point by point)
        Vector< uint > tCoefficientAt( tNumLattice, MORIS_UINT_MAX );
        Vector< uint > tLatticeIndex( tNumCoefficients );
        for ( uint iCoefficient = 0; iCoefficient < tNumCoefficients; iCoefficient++ )
        {
            uint tIndex = 0;
            uint tScale = 1;
            for ( uint iDimension = 0; iDimension < tDimensions; iDimension++ )
            {
                real tPosition = ( aCoordinates( iCoefficient, iDimension ) - tFirst[ iDimension ] ) / tSpacing[ iDimension ];
                real tRounded  = std::round( tPosition );
                MORIS_ERROR( std::abs( tPosition - tRounded ) < 1e-6, "Geometry_Engine: Helmholtz ADV filter needs uniformly spaced B-spline coefficients." );
                tIndex += tScale * (uint)tRounded;
                tScale *= tSize[ iDimension ];
            }
            MORIS_ERROR( tCoefficientAt( tIndex ) == MORIS_UINT_MAX, "Geometry_Engine: two B-spline coefficients share a Greville point." );
            tCoefficientAt( tIndex )      = iCoefficient;
            tLatticeIndex( iCoefficient ) = tIndex;
        }

        // 1D mass and stiffness matrices per dimension
        Vector< Matrix< DDRMat > > tMass( 3 );
        Vector< Matrix< DDRMat > > tStiffness( 3 );
        for ( uint iDimension = 0; iDimension < 3; iDimension++ )
        {
            if ( iDimension < tDimensions )
            {
                bspline_mass_stiffness_1d( tSize[ iDimension ], aOrder, tSpacing[ iDimension ], tFirst[ iDimension ], tMass( iDimension ), tStiffness( iDimension ) );
            }
            else
            {
                tMass( iDimension ).set_size( 1, 1, 1.0 );
                tStiffness( iDimension ).set_size( 1, 1, 0.0 );
            }
        }

        // tensor-product M and A = M + r^2 K (K = sum over dimensions of K_d times the other masses)
        Matrix< DDRMat > tSystem( tNumLattice, tNumLattice, 0.0 );
        Matrix< DDRMat > tRightHandSide( tNumLattice, tNumLattice, 0.0 );
        real             tRadiusSquared = aRadius * aRadius;
        for ( uint iRow = 0; iRow < tNumLattice; iRow++ )
        {
            uint tRowIndex[ 3 ] = { iRow % tSize[ 0 ], ( iRow / tSize[ 0 ] ) % tSize[ 1 ], iRow / ( tSize[ 0 ] * tSize[ 1 ] ) };
            for ( uint iColumn = 0; iColumn < tNumLattice; iColumn++ )
            {
                uint tColumnIndex[ 3 ] = { iColumn % tSize[ 0 ], ( iColumn / tSize[ 0 ] ) % tSize[ 1 ], iColumn / ( tSize[ 0 ] * tSize[ 1 ] ) };
                real tMassValue        = 1.0;
                real tStiffnessValue   = 0.0;
                for ( uint iDimension = 0; iDimension < 3; iDimension++ )
                {
                    real tOtherMasses = 1.0;
                    for ( uint iOther = 0; iOther < 3; iOther++ )
                    {
                        if ( iOther != iDimension )
                        {
                            tOtherMasses *= tMass( iOther )( tRowIndex[ iOther ], tColumnIndex[ iOther ] );
                        }
                    }
                    tStiffnessValue += tStiffness( iDimension )( tRowIndex[ iDimension ], tColumnIndex[ iDimension ] ) * tOtherMasses;
                }
                for ( uint iDimension = 0; iDimension < 3; iDimension++ )
                {
                    tMassValue *= tMass( iDimension )( tRowIndex[ iDimension ], tColumnIndex[ iDimension ] );
                }
                tRightHandSide( iRow, iColumn ) = tMassValue;
                tSystem( iRow, iColumn )        = tMassValue + tRadiusSquared * tStiffnessValue;
            }
        }

        // F = A^-1 M (dense)
        Matrix< DDRMat > tFilter = solve( tSystem, tRightHandSide );

        // rows of the coefficients with ADVs; entries below 1e-12 of the row maximum are dropped, the row renormalized
        uint tNumEntries = 0;
        for ( uint iCoefficient = 0; iCoefficient < tNumCoefficients; iCoefficient++ )
        {
            ADV_Position_Map::const_iterator tRowPosition = aPositionOfId.find( aADVIds( iCoefficient ) );
            if ( tRowPosition == aPositionOfId.end() )
            {
                continue;
            }
            uint tRow    = tLatticeIndex( iCoefficient );
            real tRowMax = 0.0;
            for ( uint iColumn = 0; iColumn < tNumLattice; iColumn++ )
            {
                tRowMax = std::max( tRowMax, std::abs( tFilter( tRow, iColumn ) ) );
            }

            ADV_Filter_Row tFilterRow;
            tFilterRow.mPosition = tRowPosition->second;
            real tWeightSum      = 0.0;
            for ( uint iColumn = 0; iColumn < tNumLattice; iColumn++ )
            {
                real                             tWeight         = tFilter( tRow, iColumn );
                ADV_Position_Map::const_iterator tColumnPosition = aPositionOfId.find( aADVIds( tCoefficientAt( iColumn ) ) );
                if ( std::abs( tWeight ) > 1e-12 * tRowMax and tColumnPosition != aPositionOfId.end() )
                {
                    tFilterRow.mColumns.push_back( tColumnPosition->second );
                    tFilterRow.mWeights.push_back( tWeight );
                    tWeightSum += tWeight;
                }
            }
            for ( uint iColumn = 0; iColumn < tFilterRow.mWeights.size(); iColumn++ )
            {
                tFilterRow.mWeights( iColumn ) /= tWeightSum;
            }
            tNumEntries += tFilterRow.mColumns.size();
            mADVFilterRows.push_back( tFilterRow );
        }
        return tNumEntries;
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::set_phase_function(
            PHASE_FUNCTION             aPhaseFunction,
            uint                       aNumPhases,
            const Vector< std::string >& aPhaseNames )
    {
        mPhaseTable.set_phase_function( aPhaseFunction, aNumPhases, aPhaseNames );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::set_dQIdp(
            const Vector< moris::Matrix< DDRMat >* >& adQIdp,
            moris::Matrix< moris::DDSMat >*                aMap )
    {
        mPDVHostManager.set_dQIdp( adQIdp, aMap );
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< IdMat >&
    Geometry_Engine::get_IjklIDs()
    {
        return mFullijklIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< real >& Geometry_Engine::get_lower_bounds()
    {
        return mADVManager.mLowerBounds;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< real >& Geometry_Engine::get_upper_bounds()
    {
        return mADVManager.mUpperBounds;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< std::string >& Geometry_Engine::get_adv_names() const
    {
        return mADVManager.get_names();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::communicate_requested_IQIs()
    {
        mPDVHostManager.set_requested_IQIs( mRequestedIQIs );
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat >
    Geometry_Engine::get_dcriteria_dadv()
    {
        Matrix< DDRMat > tSensitivities = mPDVHostManager.compute_diqi_dadv( mFullADVIds );

        // ADV filter: dQ/dpsi = F^T dQ/dcoefficients, one criterion (row) at a time
        if ( this->has_adv_filter() and tSensitivities.n_cols() == mFullADVIds.size() )
        {
            Vector< real > tRow( tSensitivities.n_cols() );
            for ( uint iCriterion = 0; iCriterion < tSensitivities.n_rows(); iCriterion++ )
            {
                for ( uint iADV = 0; iADV < tSensitivities.n_cols(); iADV++ )
                {
                    tRow( iADV ) = tSensitivities( iCriterion, iADV );
                }
                Vector< real > tFilteredRow = this->apply_adv_filter_transpose( tRow );
                for ( uint iADV = 0; iADV < tSensitivities.n_cols(); iADV++ )
                {
                    tSensitivities( iCriterion, iADV ) = tFilteredRow( iADV );
                }
            }
        }
        return tSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    MSI::Design_Variable_Interface*
    Geometry_Engine::get_design_variable_interface()
    {
        return &mPDVHostManager;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::is_intersected(
            uint                      aGeometryIndex,
            const Matrix< IndexMat >& aNodeIndices,
            const Matrix< DDRMat >&   aNodeCoordinates )
    {
        // Create node coordinates
        Vector< std::shared_ptr< Matrix< DDRMat > > > tNodeCoordinates( aNodeIndices.max() + 1 );

        // Fill node coordinates
        for ( uint iNodeInEntityIndex = 0; iNodeInEntityIndex < aNodeIndices.length(); iNodeInEntityIndex++ )
        {
            tNodeCoordinates( aNodeIndices( iNodeInEntityIndex ) ) = std::make_shared< Matrix< DDRMat > >( aNodeCoordinates.get_row( iNodeInEntityIndex ) );
        }

        // Return result
        return is_intersected( aGeometryIndex, aNodeIndices, &tNodeCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::is_intersected(
            uint                                                              aGeometryIndex,
            const Matrix< IndexMat >&                                         aNodeIndices,
            Vector< std::shared_ptr< moris::Matrix< moris::DDRMat > > >* aNodeCoordinates )
    {
        // Get first geometric region
        Geometric_Region tFirstNodeGeometricRegion = this->get_geometry_or_crease( aGeometryIndex ).get_geometric_region( aNodeIndices( 0 ), *( *aNodeCoordinates )( aNodeIndices( 0 ) ) );

        // Test nodes for other geometric regions
        for ( uint iNodeInEntityIndex = 0; iNodeInEntityIndex < aNodeIndices.length(); iNodeInEntityIndex++ )
        {
            // Get test geometric region
            Geometric_Region tTestGeometricRegion = this->get_geometry_or_crease( aGeometryIndex ).get_geometric_region( aNodeIndices( iNodeInEntityIndex ), *( *aNodeCoordinates )( aNodeIndices( iNodeInEntityIndex ) ) );

            // Test if it is different from the first region. If so, the entity is intersected
            if ( tTestGeometricRegion != tFirstNodeGeometricRegion )
            {
                return true;
            }
        }

        // If no differences were found, this entity is not intersected
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::can_change_region_inside_cell( uint aGeometryIndex )
    {
        return this->get_geometry_or_crease( aGeometryIndex ).can_change_region_inside_cell();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::can_change_region_at_derived_nodes( uint aGeometryIndex )
    {
        return this->get_geometry_or_crease( aGeometryIndex ).can_change_region_at_derived_nodes();
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_feature_refinement_samples( uint aGeometryIndex )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        return tLevelSet ? tLevelSet->get_feature_refinement_samples() : 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::can_detect_cell_features( uint aGeometryIndex )
    {
        if ( aGeometryIndex >= mGeometries.size() )
        {
            return false;    // a crease
        }
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        return tLevelSet and tLevelSet->can_change_region_inside_cell();
    }

    //--------------------------------------------------------------------------------------------------------------

    sint
    Geometry_Engine::get_feature_refinement_redetect_edges( uint aGeometryIndex )
    {
        auto tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        return tLevelSet ? tLevelSet->get_feature_refinement_redetect_edges() : -1;
    }

    //--------------------------------------------------------------------------------------------------------------

    Cell_Feature_Report
    Geometry_Engine::detect_cell_features(
            uint                    aGeometryIndex,
            const Matrix< DDRMat >& aCorners,
            uint                    aLagrangeOrder,
            uint                    aSamples )
    {
        if ( not this->can_detect_cell_features( aGeometryIndex ) )
        {
            return {};
        }
        return std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) )->detect_cell_features( aCorners, aLagrangeOrder, aSamples );
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_num_feature_query_points( uint aGeometryIndex )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        return tLevelSet ? tLevelSet->get_feature_query_points().size() : 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    const Feature_Query_Point&
    Geometry_Engine::get_feature_query_point( uint aGeometryIndex, uint aPointIndex )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        MORIS_ERROR( tLevelSet, "Geometry_Engine::get_feature_query_point() - geometry %u is not a level set.", aGeometryIndex );
        return tLevelSet->get_feature_query_points()( aPointIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_feature_query_check( uint aGeometryIndex )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        return tLevelSet ? tLevelSet->get_feature_query_check() : 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::get_feature_query_refine( uint aGeometryIndex )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        return tLevelSet and tLevelSet->get_feature_query_refine();
    }

    //--------------------------------------------------------------------------------------------------------------

    sint
    Geometry_Engine::get_feature_query_expected_region( uint aGeometryIndex, uint aPointIndex )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        MORIS_ERROR( tLevelSet, "Geometry_Engine::get_feature_query_expected_region() - geometry %u is not a level set.", aGeometryIndex );
        return tLevelSet->get_feature_query_expected_region( aPointIndex );
    }

    //--------------------------------------------------------------------------------------------------------------

    sint
    Geometry_Engine::get_feature_query_represented_region(
            uint                    aGeometryIndex,
            uint                    aPointIndex,
            const Matrix< DDRMat >& aCorners )
    {
        std::shared_ptr< Level_Set_Geometry > tLevelSet = std::dynamic_pointer_cast< Level_Set_Geometry >( mGeometries( aGeometryIndex ) );
        MORIS_ERROR( tLevelSet and tLevelSet->can_change_region_inside_cell(),
                "Geometry_Engine::get_feature_query_represented_region() - geometry %u is not an analytic level set.",
                aGeometryIndex );
        return tLevelSet->get_feature_query_represented_region( aPointIndex, aCorners );
    }

    //--------------------------------------------------------------------------------------------------------------

    sint
    Geometry_Engine::get_cell_geometric_region( uint aGeometryIndex, const mtk::Cell& aCell )
    {
        Vector< mtk::Vertex* > tVertices = aCell.get_vertex_pointers();
        for ( mtk::Vertex* iVertex : tVertices )
        {
            Geometric_Region tRegion = mGeometries( aGeometryIndex )->get_geometric_region( iVertex->get_index(), iVertex->get_coords() );
            if ( tRegion == Geometric_Region::NEGATIVE )
            {
                return -1;
            }
            if ( tRegion == Geometric_Region::POSITIVE )
            {
                return 1;
            }
        }
        return 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::is_intersected(
            uint                                                         aGeometryIndex,
            const Matrix< IndexMat >&                                    aNodeIndices,
            Vector< std::shared_ptr< moris::Matrix< moris::DDRMat > > >* aNodeCoordinates,
            const Vector< Matrix< DDRMat > >&                            aInteriorPoints )
    {
        // The nodes alone already show an intersection
        if ( this->is_intersected( aGeometryIndex, aNodeIndices, aNodeCoordinates ) )
        {
            return true;
        }

        // Interpolated fields are bounded by the node values: nothing to find inside (MB-031)
        if ( aInteriorPoints.size() == 0 or not this->get_geometry_or_crease( aGeometryIndex ).can_change_region_inside_cell() )
        {
            return false;
        }

        // All nodes share the region of the first node; compare the interior points against it
        Geometric_Region tNodeGeometricRegion = this->get_geometry_or_crease( aGeometryIndex ).get_geometric_region( aNodeIndices( 0 ), *( *aNodeCoordinates )( aNodeIndices( 0 ) ) );
        for ( const Matrix< DDRMat >& iPoint : aInteriorPoints )
        {
            if ( this->get_geometry_or_crease( aGeometryIndex ).get_geometric_region_at_point( iPoint ) != tNodeGeometricRegion )
            {
                return true;
            }
        }

        // Uniform region at the nodes and the interior points
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::queue_intersection(
            uint                     aEdgeFirstNodeIndex,
            uint                     aEdgeSecondNodeIndex,
            const Matrix< DDRMat >&  aEdgeFirstNodeParametricCoordinates,
            const Matrix< DDRMat >&  aEdgeSecondNodeParametricCoordinates,
            const Matrix< DDUMat >&  aBackgroundElementNodeIndices,
            mtk::Geometry_Type       aBackgroundGeometryType,
            mtk::Interpolation_Order aBackgroundInterpolationOrder )
    {
        // If previous intersection node was not admitted, this will delete it
        delete mQueuedIntersectionNode;

        // Get background nodes
        Vector< Background_Node* > tBackgroundNodes( aBackgroundElementNodeIndices.length() );
        for ( uint iNode = 0; iNode < tBackgroundNodes.size(); iNode++ )
        {
            tBackgroundNodes( iNode ) = &( mNodeManager.get_background_node( aBackgroundElementNodeIndices( iNode ) ) );
        }

        // Create parent nodes
        Parent_Node tFirstParentNode( mNodeManager.get_node( aEdgeFirstNodeIndex ), aEdgeFirstNodeParametricCoordinates );
        Parent_Node tSecondParentNode( mNodeManager.get_node( aEdgeSecondNodeIndex ), aEdgeSecondNodeParametricCoordinates );

        // Have the active geometry create a new intersection node
        mQueuedIntersectionNode = this->get_geometry_or_crease( this->get_active_geometry_index() ).create_intersection_node( mNodeManager.get_total_number_of_nodes(), tBackgroundNodes, tFirstParentNode, tSecondParentNode, aBackgroundGeometryType, aBackgroundInterpolationOrder );

        // Return if queued intersected node is on the parent edge
        return mQueuedIntersectionNode->parent_edge_is_intersected();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::queued_intersection_first_parent_on_interface()
    {
        return mQueuedIntersectionNode->is_first_parent_on_interface();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::queued_intersection_second_parent_on_interface()
    {
        return mQueuedIntersectionNode->is_second_parent_on_interface();
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Geometry_Engine::get_queued_intersection_local_coordinate()
    {
        return mQueuedIntersectionNode->get_local_coordinate();
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat >
    Geometry_Engine::get_queued_intersection_global_coordinates()
    {
        return mQueuedIntersectionNode->get_global_coordinates();
    }

    //--------------------------------------------------------------------------------------------------------------

    void Geometry_Engine::admit_queued_intersection()
    {
        // Add new derived node to the node manager
        mNodeManager.add_derived_node( mQueuedIntersectionNode );

        // Set to nullptr to let the geometry engine know it was admitted
        mQueuedIntersectionNode = nullptr;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Geometry_Engine::move_node_with_queued_intersection(
            uint        aNodeIndex,
            moris_id    aNodeId,
            moris_index aNodeOwner )
    {
        auto* tLevelSet = dynamic_cast< Level_Set_Geometry* >( &this->get_geometry_or_crease( this->get_active_geometry_index() ) );
        if ( tLevelSet == nullptr or not mQueuedIntersectionNode->depends_on_advs() )
        {
            return;
        }

        // Get both ends of the edge
        const Vector< Basis_Node >& tEnds     = mQueuedIntersectionNode->get_locator_nodes();
        const Basis_Node&           tNode     = tEnds( 0 ).get_index() == aNodeIndex ? tEnds( 0 ) : tEnds( 1 );
        const Basis_Node&           tOtherEnd = tEnds( 0 ).get_index() == aNodeIndex ? tEnds( 1 ) : tEnds( 0 );

        // The surface has to cross the edge and not only touch it
        real tSlope = tLevelSet->get_slope_along_edge( tNode, tOtherEnd );
        if ( tSlope == 0.0 )
        {
            return;
        }

        // Count the sides of the mesh and the interfaces cut before that the node moves off if it moves along this edge
        uint tNumMovedOff = mNodeManager.count_sides_moved_off( tNode.get_global_coordinates(), tOtherEnd.get_global_coordinates() );
        for ( uint iStep = 0; iStep < mActiveDecompositionStep; iStep++ )
        {
            Geometry& tGeometry = this->get_geometry_or_crease( mDecompositionOrder( iStep ) );
            if ( tGeometry.get_geometric_region( tNode.get_index(), tNode.get_global_coordinates() ) == Geometric_Region::INTERFACE
                    and tGeometry.get_geometric_region( tOtherEnd.get_index(), tOtherEnd.get_global_coordinates() ) != Geometric_Region::INTERFACE )
            {
                // The node already moves with the surface of this shape. A crease only guides the cuts and can be left.
                if ( mDecompositionOrder( iStep ) < mGeometries.size() and tGeometry.depends_on_advs() )
                {
                    return;
                }
                tNumMovedOff++;
            }
        }

        // Of all edges at the node, use one that moves off the fewest, and of these the one with the largest slope of the field
        std::pair< uint, real > tCost       = { tNumMovedOff, -tSlope };
        auto                    tQueuedNode = mQueuedSurfaceNodes.find( aNodeIndex );
        if ( tQueuedNode == mQueuedSurfaceNodes.end() or tCost < tQueuedNode->second.first )
        {
            mQueuedIntersectionNode->take_place_of( mNodeManager.get_node( aNodeIndex ) );
            mQueuedIntersectionNode->set_id( aNodeId );
            mQueuedIntersectionNode->set_owner( aNodeOwner );
            mQueuedSurfaceNodes[ aNodeIndex ] = { tCost, std::unique_ptr< Intersection_Node >( mQueuedIntersectionNode ) };
            mQueuedIntersectionNode           = nullptr;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::update_intersection_node(
            uint        aNodeIndex,
            moris_id    aNodeId,
            moris_index aNodeOwner )
    {
        mNodeManager.update_derived_node( aNodeIndex, aNodeId, aNodeOwner );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::create_new_derived_nodes(
            Vector< mtk::Cell* >&                                aNewNodeParentCell,
            const Vector< std::shared_ptr< Matrix< DDRMat > > >& aParametricCoordinates )
    {
        // This function can't be traced; Right now XTK does not always call it from all processors.

        // Get number of new nodes
        uint tNumberOfNewDerivedNodes = aNewNodeParentCell.size();

        // Get vertex indices from parent cell and change parametric coordinate type
        Vector< Matrix< IndexMat > > tVertexIndices( tNumberOfNewDerivedNodes );
        Vector< Matrix< DDRMat > >   tParametricCoordinates( tNumberOfNewDerivedNodes );
        for ( uint iCellIndex = 0; iCellIndex < tNumberOfNewDerivedNodes; iCellIndex++ )
        {
            tVertexIndices( iCellIndex )         = aNewNodeParentCell( iCellIndex )->get_vertex_inds();
            tParametricCoordinates( iCellIndex ) = *aParametricCoordinates( iCellIndex );
        }

        // Call overloaded function
        if ( tNumberOfNewDerivedNodes > 0 )
        {
            this->create_new_derived_nodes(
                    tVertexIndices,
                    tParametricCoordinates,
                    aNewNodeParentCell( 0 )->get_geometry_type(),
                    aNewNodeParentCell( 0 )->get_interpolation_order() );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::create_new_derived_nodes(
            const Vector< Matrix< IndexMat > >& aVertexIndices,
            const Vector< Matrix< DDRMat > >&   aParametricCoordinates,
            mtk::Geometry_Type                aBackgroundGeometryType,
            mtk::Interpolation_Order          aBackgroundInterpolationOrder )
    {
        // This function can't be traced; Right now XTK does not always call it from all processors.

        // Loop over nodes
        for ( uint iNode = 0; iNode < aVertexIndices.size(); iNode++ )
        {
            // Create basis nodes
            Vector< Background_Node* > tBackgroundNodes( aVertexIndices( iNode ).length() );
            for ( uint iBaseNode = 0; iBaseNode < aVertexIndices( iNode ).length(); iBaseNode++ )
            {
                tBackgroundNodes( iBaseNode ) = &( mNodeManager.get_background_node( aVertexIndices( iNode )( iBaseNode ) ) );
            }

            // Create new derived node
            mNodeManager.create_derived_node(
                    tBackgroundNodes,
                    aParametricCoordinates( iNode ),
                    aBackgroundGeometryType,
                    aBackgroundInterpolationOrder );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    size_t
    Geometry_Engine::get_num_phases()
    {
        return mPhaseTable.get_num_phases();
    }

    //--------------------------------------------------------------------------------------------------------------

    size_t
    Geometry_Engine::get_phase_index(
            moris_index             aNodeIndex,
            const Matrix< DDRMat >& aNodeCoordinates )
    {
        // Initialize bitset of geometry signs
        Geometry_Bitset tGeometrySigns( 0 );

        // Flip bits as needed
        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            Geometric_Region tGeometricRegion = mGeometries( iGeometryIndex )->get_geometric_region( aNodeIndex, aNodeCoordinates );
            tGeometrySigns.set( iGeometryIndex, tGeometricRegion == Geometric_Region::POSITIVE );
        }

        return mPhaseTable.get_phase_index( tGeometrySigns );
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Geometry_Engine::get_geometric_region(
            uint                    aGeometryIndex,
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aNodeCoordinates )
    {
        return mGeometries( aGeometryIndex )->get_geometric_region( aNodeIndex, aNodeCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_index Geometry_Engine::get_element_phase_index( const mtk::Cell& aCell )
    {
        // Get the vertices that are a part of this cell
        Vector< mtk::Vertex* > tVertices = aCell.get_vertex_pointers();

        // Start geometry bitset
        Geometry_Bitset tGeometrySigns( 0 );

        // Loop over all geometries
        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            // Loop over vertices on the cell
            for ( auto iVertex : tVertices )
            {
                // Get geometric region
                Geometric_Region tGeometricRegion = mGeometries( iGeometryIndex )->get_geometric_region(
                        iVertex->get_index(),
                        iVertex->get_coords() );

                // If we can determine the region already, do so
                if ( tGeometricRegion == Geometric_Region::NEGATIVE )
                {
                    tGeometrySigns.set( iGeometryIndex, false );
                    goto region_determined;
                }
                else if ( tGeometricRegion == Geometric_Region::POSITIVE )
                {
                    tGeometrySigns.set( iGeometryIndex, true );
                    goto region_determined;
                }
            }

            // All vertices are (somehow) on the interface; return that this is a problem
            return MORIS_INDEX_MAX;

        region_determined:;
        }

        return mPhaseTable.get_phase_index( tGeometrySigns );
    }

    //--------------------------------------------------------------------------------------------------------------

    size_t
    Geometry_Engine::get_number_of_geometries()
    {
        return mGeometries.size();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::reset_decomposition_order()
    {
        // Any nodes on creases must have been deleted before
        mCreases.clear();
        mActiveDecompositionStep = 0;

        // Tell each geometry its position in the decomposition order
        mDecompositionOrder.resize( mGeometries.size() );
        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            mDecompositionOrder( iGeometryIndex ) = iGeometryIndex;
            mGeometries( iGeometryIndex )->set_decomposition_index( iGeometryIndex );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometry&
    Geometry_Engine::get_geometry_or_crease( uint aGeometryIndex ) const
    {
        return aGeometryIndex < mGeometries.size() ? *mGeometries( aGeometryIndex ) : *mCreases( aGeometryIndex - mGeometries.size() );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::has_crisp_edges() const
    {
        for ( const auto& iGeometry : mGeometries )
        {
            if ( iGeometry->has_crisp_edges() )
            {
                return true;
            }
        }
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::has_crisp_edges( uint aGeometryIndex ) const
    {
        return mGeometries( aGeometryIndex )->has_crisp_edges();
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::string >
    Geometry_Engine::get_face_names( uint aGeometryIndex ) const
    {
        return mGeometries( aGeometryIndex )->get_face_names();
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_face_at_point(
            uint                    aGeometryIndex,
            const Matrix< DDRMat >& aCoordinates )
    {
        return mGeometries( aGeometryIndex )->get_face_at_point( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_num_creases( uint aGeometryIndex )
    {
        return mGeometries( aGeometryIndex )->get_num_creases();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool
    Geometry_Engine::find_creases(
            uint                    aGeometryIndex,
            const Matrix< DDRMat >& aCorners,
            bool                    aIsIntersected,
            Vector< real >&         aSlopeRatios )
    {
        return mGeometries( aGeometryIndex )->find_creases( aCorners, aIsIntersected, aSlopeRatios );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::create_creases(
            const Vector< Vector< real > >& aSlopeRatios,
            real                            aTolerance )
    {
        this->reset_decomposition_order();
        mDecompositionOrder.clear();

        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            // Creases come before their geometry
            for ( uint iCreaseIndex = 0; iCreaseIndex < aSlopeRatios( iGeometryIndex ).size(); iCreaseIndex++ )
            {
                if ( aSlopeRatios( iGeometryIndex )( iCreaseIndex ) > 0.0 )
                {
                    auto tCrease = mGeometries( iGeometryIndex )->create_crease_geometry( iCreaseIndex, aSlopeRatios( iGeometryIndex )( iCreaseIndex ), aTolerance, mNodeManager );
                    tCrease->set_node_manager( mNodeManager );
                    tCrease->set_decomposition_index( mDecompositionOrder.size() );
                    mDecompositionOrder.push_back( mGeometries.size() + mCreases.size() );
                    mCreases.push_back( tCrease );
                }
            }

            // Geometry itself
            mGeometries( iGeometryIndex )->set_decomposition_index( mDecompositionOrder.size() );
            mDecompositionOrder.push_back( iGeometryIndex );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_num_decomposition_steps() const
    {
        return mDecompositionOrder.size();
    }

    //--------------------------------------------------------------------------------------------------------------

    size_t
    Geometry_Engine::get_num_bulk_phase()
    {
        return mPhaseTable.get_num_phases();
    }

    //--------------------------------------------------------------------------------------------------------------

    size_t
    Geometry_Engine::get_active_geometry_index()
    {
        return mDecompositionOrder( mActiveDecompositionStep );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::advance_geometry_index()
    {
        MORIS_ASSERT( mActiveDecompositionStep < mDecompositionOrder.size(),
                "Trying to advance past the number of geometries in the geometry engine" );
        mActiveDecompositionStep += 1;

        // All edges were checked: the nodes on this interface can move with it
        for ( auto& [ iNodeIndex, iSurfaceNode ] : mQueuedSurfaceNodes )
        {
            mNodeManager.add_surface_node( iSurfaceNode.second.release() );
        }
        mQueuedSurfaceNodes.clear();
    }

    //--------------------------------------------------------------------------------------------------------------

    uint
    Geometry_Engine::get_num_refinement_fields()
    {
        return mGeometries.size();
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< uint >&
    Geometry_Engine::get_num_refinements( uint aFieldIndex )
    {
        return mGeometries( aFieldIndex )->get_num_refinements();
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< uint >&
    Geometry_Engine::get_refinement_mesh_indices( uint aFieldIndex )
    {
        return mGeometries( aFieldIndex )->get_refinement_mesh_indices();
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::shared_ptr< mtk::Field > >
    Geometry_Engine::get_mtk_fields()
    {
        // Initialize vector of mtk fields
        Vector< std::shared_ptr< mtk::Field > > tMTKFields;

        // Loop over geometries
        for ( const auto& iGeometry : mGeometries )
        {
            // Add MTK fields
            tMTKFields.append( iGeometry->get_mtk_fields() );
        }

        // Loop over properties
        for ( const auto& iProperty : mProperties )
        {
            // Add MTK field, if it exists
            auto tMTKField = iProperty->get_mtk_field();
            if ( tMTKField )
            {
                tMTKFields.push_back( tMTKField );
            }
        }

        // Return final list
        return tMTKFields;
    }

    //--------------------------------------------------------------------------------------------------------------

    sint
    Geometry_Engine::get_refinement_function_index(
            uint aFieldIndex,
            uint aRefinementIndex )
    {
        return mGeometries( aFieldIndex )->get_refinement_function_index();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::create_pdvs( const mtk::Mesh_Pair& aMeshPair )
    {
        // Tracer
        Tracer tTracer( "GEN", "Create PDVs" );

        // Get meshes using first mesh on mesh manager: Lagrange mesh with numbered aura (default)
        mtk::Integration_Mesh*   tIntegrationMesh   = aMeshPair.get_integration_mesh();
        mtk::Interpolation_Mesh* tInterpolationMesh = aMeshPair.get_interpolation_mesh();

        // Initialize PDV type groups and mesh set info from integration mesh
        Vector< Vector< Vector< PDV_Type > > > tPDVTypes( tIntegrationMesh->get_num_sets() );
        Vector< PDV_Type >                 tPDVTypeGroup( 1 );

        // Loop over properties to create PDVs
        for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
        {
            // Get PDV type from property
            tPDVTypeGroup( 0 ) = mProperties( tPropertyIndex )->get_pdv_type();

            // Get mesh set indices and names
            Vector< uint > tMeshSetIndices = mProperties( tPropertyIndex )->get_pdv_mesh_set_indices( tIntegrationMesh );

            // Assign PDV types to each mesh set
            for ( uint tSetIndexPosition = 0; tSetIndexPosition < tMeshSetIndices.size(); tSetIndexPosition++ )
            {
                uint tMeshSetIndex = tMeshSetIndices( tSetIndexPosition );
                tPDVTypes( tMeshSetIndex ).push_back( tPDVTypeGroup );
            }
        }

        // Set interpolation PDV types in host manager
        mPDVHostManager.set_interpolation_pdv_types( tPDVTypes );

        // Get and save communication map from IP mesh
        Matrix< IdMat > tCommTable = tInterpolationMesh->get_communication_table();
        mPDVHostManager.set_communication_table( tCommTable );

        // Get and save global to local vertex maps from IP and IG meshes
        std::unordered_map< moris_id, moris_index > tIPVertexGlobaToLocalMap =
                tInterpolationMesh->get_vertex_glb_id_to_loc_vertex_ind_map();
        std::unordered_map< moris_id, moris_index > tIGVertexGlobaToLocalMap =
                tIntegrationMesh->get_vertex_glb_id_to_loc_vertex_ind_map();
        mPDVHostManager.set_vertex_global_to_local_maps(
                tIPVertexGlobaToLocalMap,
                tIGVertexGlobaToLocalMap );

        // Create PDV hosts
        this->create_interpolation_pdvs(
                tInterpolationMesh,
                tIntegrationMesh,
                tPDVTypes );

        // Set integration PDV types
        if ( mShapeSensitivities )
        {
            // Set integration PDV types
            this->set_integration_pdv_types( tIntegrationMesh );
        }

        // Create PDV IDs
        mPDVHostManager.create_pdv_ids();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::print_gen_vertices(
            const std::string& aFile,
            mtk::Mesh*         aMesh )
    {
        std::ostringstream tStringStream;
        tStringStream.clear();
        tStringStream.str( "" );

        tStringStream << "Vert_Id,";
        tStringStream << "Vert Ind,";
        tStringStream << "Owner,";
        tStringStream << "Prank,";
        for ( moris::uint iHeader = 0; iHeader < aMesh->get_spatial_dim(); iHeader++ )
        {
            tStringStream << "Coords_" + std::to_string( iHeader ) << ",";
        }

        for ( moris::uint iHeader = 0; iHeader < this->get_number_of_geometries(); iHeader++ )
        {
            tStringStream << "gval_" + std::to_string( iHeader ) << ",";
        }
        for ( moris::uint iHeader = 0; iHeader < this->get_number_of_geometries(); iHeader++ )
        {
            tStringStream << "gprox_" + std::to_string( iHeader );
            if ( iHeader != this->get_number_of_geometries() - 1 )
            {
                tStringStream << ",";
            }
        }
        tStringStream << '\n';
        // iterate through vertices
        for ( moris::uint iV = 0; iV < aMesh->get_num_nodes(); iV++ )
        {
            mtk::Vertex& tVertex = aMesh->get_mtk_vertex( (moris_index)iV );
            tStringStream << tVertex.get_id() << ",";
            tStringStream << tVertex.get_index() << ",";
            tStringStream << tVertex.get_owner() << ",";
            tStringStream << par_rank() << ",";
            moris::Matrix< moris::DDRMat > tCoords = tVertex.get_coords();

            for ( moris::uint iSp = 0; iSp < aMesh->get_spatial_dim(); iSp++ )
            {
                tStringStream << std::scientific << tCoords( iSp ) << ",";
            }
            for ( moris::uint iGeom = 0; iGeom < this->get_number_of_geometries(); iGeom++ )
            {
                // BRENDAN is this okay?
                Vector< real > tGeometryInfo;
                mGeometries( iGeom )->get_design_info( tVertex.get_index(), tCoords, tGeometryInfo );

                for ( uint iGeomFields = 0; iGeomFields < mGeometries( iGeom )->get_num_fields(); iGeomFields++ )
                {
                    tStringStream << tGeometryInfo( iGeomFields ) << ",";
                }
            }
            for ( moris::uint iGeom = 0; iGeom < this->get_number_of_geometries(); iGeom++ )
            {
                // Get geometric region
                Geometric_Region tGeometricRegion = mGeometries( iGeom )->get_geometric_region( tVertex.get_index(), tVertex.get_coords() );

                // Add to string stream based on region
                if ( tGeometricRegion == Geometric_Region::NEGATIVE )
                {
                    tStringStream << "-";
                }
                else if ( tGeometricRegion == Geometric_Region::INTERFACE )
                {
                    tStringStream << "=";
                }
                else
                {
                    tStringStream << "+";
                }
                if ( iGeom != this->get_number_of_geometries() - 1 )
                {
                    tStringStream << ",";
                }
            }
            tStringStream << '\n';
        }
        if ( not aFile.empty() )
        {
            std::ofstream tOutputFile( aFile );
            tOutputFile << tStringStream.str() << '\n';
            tOutputFile.close();
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::setup_diagnostics(
            bool                aDiagnostics,
            std::string const & aDiagnosticPath,
            std::string const & aDiagnosticLabel )
    {
        mDiagnostics = aDiagnostics;

        if ( mDiagnostics )
        {
            mDiagnosticPath = aDiagnosticPath;
            mDiagnosticId   = aDiagnosticLabel;

            MORIS_ERROR( !mDiagnosticPath.empty(), "If diagnostics are turned on, a diagnostics path must be specified" );
            if ( mDiagnosticId.empty() )
            {
                mDiagnosticId = "no_spec";
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string
    Geometry_Engine::get_diagnostic_file_name( std::string const & aLabel ) const
    {
        MORIS_ASSERT( mDiagnostics, "Only callable with diagnostics on" );
        return mDiagnosticPath + "/id_" + mDiagnosticId + "_p_" + std::to_string( moris::par_rank() ) + "_" + aLabel + ".diag";
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::initialize_pdv_type_list()
    {
        // Reserve of temporary pdv type list
        Vector< enum PDV_Type > tTemporaryPDVTypeList;

        tTemporaryPDVTypeList.reserve( static_cast< int >( PDV_Type::UNDEFINED ) + 1 );

        Matrix< DDUMat > tListToCheckIfEnumExist( ( static_cast< int >( PDV_Type::UNDEFINED ) + 1 ), 1, 0 );

        // PDV type map
        map< std::string, PDV_Type > tPDVTypeMap = get_pdv_type_map();

        // Loop over properties to build parallel consistent pdv list
        for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
        {
            // PDV type and mesh set names/indices from parameter list
            PDV_Type tPDVType = mProperties( tPropertyIndex )->get_pdv_type();

            if ( tListToCheckIfEnumExist( static_cast< int >( tPDVType ), 0 ) == 0 )
            {
                // Set 1 at position of the enum value
                tListToCheckIfEnumExist( static_cast< int >( tPDVType ), 0 ) = 1;

                tTemporaryPDVTypeList.push_back( tPDVType );
            }
        }

        // Shrink pdv type list to fit
        tTemporaryPDVTypeList.shrink_to_fit();

        // Communicate dof types so that all processors have the same unique list
        mPDVHostManager.communicate_dof_types( tTemporaryPDVTypeList );

        // Create a map
        mPDVHostManager.create_dv_type_map();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::distribute_advs(
            mtk::Mesh_Pair                                 aMeshPair,
            const Vector< std::shared_ptr< mtk::Field > >& aFields,
            mtk::EntityRank                                aADVEntityRank )
    {
        // Tracer
        Tracer tTracer( "GEN", "Distribute ADVs" );

        // Gather all designs
        Vector< std::shared_ptr< Design > > tDesigns( mGeometries.size() + mProperties.size() );
        std::copy( mGeometries.begin(), mGeometries.end(), tDesigns.begin() );
        std::copy( mProperties.begin(), mProperties.end(), tDesigns.begin() + mGeometries.size() );

        // Get interpolation mesh
        mtk::Interpolation_Mesh* tMesh = aMeshPair.get_interpolation_mesh();

        //------------------------------------//
        // Determine owned and shared ADV IDs //
        //------------------------------------//
        clock_t tStart_Owned_Shared_ADVs = clock();

        // Set primitive IDs
        Vector< sint > tPrimitiveADVIds( mInitialPrimitiveADVs.size() );
        for ( uint iADVIndex = 0; iADVIndex < mInitialPrimitiveADVs.size(); iADVIndex++ )
        {
            tPrimitiveADVIds( iADVIndex ) = iADVIndex;
        }

        // Start with primitive IDs for owned IDs on processor 0
        Vector< sint > tOwnedADVIds( 0, 0 );
        if ( par_rank() == 0 )
        {
            tOwnedADVIds = tPrimitiveADVIds;
        }

        // this is done to initialize primitive adv positions with gNoID
        Matrix< IdMat > tOwnedijklIDs( tPrimitiveADVIds.size(), 1, gNoID );

        // Owned and shared ADVs per field
        Vector< Vector< sint > > tSharedADVIds( tDesigns.size() );
        Vector< uint > tAllOffsetIDs( tDesigns.size() );
        Vector< uint > tNumCoeff( tDesigns.size() );

        // Loop over all geometries to get number of new ADVs
        sint tOffsetID = tPrimitiveADVIds.size();
        for ( uint iDesignIndex = 0; iDesignIndex < tDesigns.size(); iDesignIndex++ )
        {
            // Determine if level set will be created
            if ( tDesigns( iDesignIndex )->intended_discretization() )
            {
                // Get discretization mesh index
                uint tDiscretizationMeshIndex = tDesigns( iDesignIndex )->get_discretization_mesh_index();

                uint tMaxNumberOfCoefficients = tMesh->get_max_num_coeffs_on_proc( tDiscretizationMeshIndex );

                Matrix< IdMat >    tAllCoefIds( tMaxNumberOfCoefficients, 1, gNoID );
                Matrix< IndexMat > tAllCoefIndices( tMaxNumberOfCoefficients, 1, gNoIndex );
                Matrix< IdMat >    tAllCoefOwners( tMaxNumberOfCoefficients, 1, gNoID );
                Matrix< IdMat >    tAllCoefijklIDs( tMaxNumberOfCoefficients, 1, gNoID );

                for ( uint iNodeIndex = 0; iNodeIndex < tMesh->get_num_nodes(); iNodeIndex++ )
                {
                    // check whether node has an underlying discretization on this processor
                    bool tNodeHasDiscretization =
                            tMesh->get_mtk_vertex( iNodeIndex ).has_interpolation( tDiscretizationMeshIndex );

                    // process only nodes that have discretization
                    if ( tNodeHasDiscretization )
                    {
                        // get indices and IDs from mtk mesh - FIXME: should return const &
                        const Matrix< IndexMat > tCoefIndices = tMesh->get_coefficient_indices_of_node(
                                iNodeIndex,
                                tDiscretizationMeshIndex );

                        const Matrix< IdMat > tCoefIds = tMesh->get_coefficient_IDs_of_node(
                                iNodeIndex,
                                tDiscretizationMeshIndex );

                        const Matrix< IdMat > tCoefOwners = tMesh->get_coefficient_owners_of_node(
                                iNodeIndex,
                                tDiscretizationMeshIndex );

                        Matrix< IdMat > tCoeffijklIDs;

                        if ( mtk::MeshType::HMR == tMesh->get_mesh_type() )
                        {
                            tCoeffijklIDs = tMesh->get_coefficient_ijkl_IDs_of_node(
                                    iNodeIndex,
                                    tDiscretizationMeshIndex );
                        }

                        // check that number of indices and ids are the same
                        MORIS_ASSERT( tCoefIds.numel() == tCoefIndices.numel(),
                                "distribute_advs - numbers of coefficients and ids do not match.\n" );

                        // get number of coefficients for current node
                        uint tNumCoefOfNode = tCoefIds.numel();

                        for ( uint tCoefIndex = 0; tCoefIndex < tNumCoefOfNode; ++tCoefIndex )
                        {
                            // get coefficient index
                            moris_index tCurrentIndex = tCoefIndices( tCoefIndex );

                            // check whether mesh coefficient has already been set
                            if ( tAllCoefIds( tCurrentIndex ) == -1 )
                            {
                                // increase field coefficient count
                                tNumCoeff( iDesignIndex )++;

                                // populate mesh index to mesh coefficient id map
                                tAllCoefIds( tCurrentIndex ) = tCoefIds( tCoefIndex );

                                tAllCoefOwners( tCurrentIndex ) = tCoefOwners( tCoefIndex );

                                if ( tMesh->get_mesh_type() == mtk::MeshType::HMR )
                                {
                                    tAllCoefijklIDs( tCurrentIndex ) = tCoeffijklIDs( tCoefIndex );
                                }
                            }
                            else
                            {
                                // check for consistency
                                MORIS_ASSERT( tAllCoefIds( tCurrentIndex ) == tCoefIds( tCoefIndex ),
                                        "distribute_advs - inconsistent index and ids.\n" );
                            }
                        }
                    }
                }

                if ( par_size() > 1 )
                {
                    Geometry_Engine::communicate_missing_owned_coefficients(
                            aMeshPair,
                            tAllCoefIds,
                            tAllCoefOwners,
                            tAllCoefijklIDs,
                            tNumCoeff,
                            iDesignIndex,
                            tDiscretizationMeshIndex,
                            tMesh->get_mesh_type() );
                }

                // Count number of owned coefficients
                uint tOwnedCounter = 0;
                for ( uint iCoefficientIndex = 0; iCoefficientIndex < tAllCoefIds.numel(); iCoefficientIndex++ )
                {
                    if ( tAllCoefIds( iCoefficientIndex ) != gNoID && tAllCoefOwners( iCoefficientIndex ) == par_rank() )
                    {
                        tOwnedCounter++;
                    }
                }

                // Create vectors of owned coefficients
                Matrix< DDUMat > tOwnedCoefficients( tOwnedCounter, 1 );

                // Set owned coefficients
                tOwnedCounter = 0;
                for ( uint Ik = 0; Ik < tAllCoefIds.numel(); Ik++ )
                {
                    if ( tAllCoefIds( Ik ) != gNoID && tAllCoefOwners( Ik ) == par_rank() )
                    {
                        tOwnedCoefficients( tOwnedCounter++ ) = Ik;
                    }
                }

                // Sizes of ID vectors
                uint tNumOwnedADVs         = tOwnedADVIds.size();
                uint tNumOwnedCoefficients = tOwnedCoefficients.numel();

                // Resize ID lists and bounds
                tOwnedADVIds.resize( tNumOwnedADVs + tNumOwnedCoefficients );
                mADVManager.mLowerBounds.resize( tNumOwnedADVs + tNumOwnedCoefficients );
                mADVManager.mUpperBounds.resize( tNumOwnedADVs + tNumOwnedCoefficients );
                tOwnedijklIDs.resize( tNumOwnedADVs + tNumOwnedCoefficients, 1 );
                tSharedADVIds( iDesignIndex ).resize( tAllCoefIds.length() );

                // Add owned coefficients to lists
                for ( uint iOwnedCoefficient = 0; iOwnedCoefficient < tNumOwnedCoefficients; iOwnedCoefficient++ )
                {
                    // Set the ADV ID as the offset plus the entity ID
                    sint tADVId = tOffsetID
                                + tMesh->get_glb_entity_id_from_entity_loc_index(
                                        tOwnedCoefficients( iOwnedCoefficient ),
                                        aADVEntityRank,
                                        tDiscretizationMeshIndex );

                    MORIS_ASSERT( tADVId - tOffsetID == tAllCoefIds( tOwnedCoefficients( iOwnedCoefficient ) ), "check if this is a problem" );

                    tOwnedADVIds( tNumOwnedADVs + iOwnedCoefficient ) = tADVId;
                    mADVManager.mLowerBounds( tNumOwnedADVs + iOwnedCoefficient ) = tDesigns( iDesignIndex )->get_discretization_lower_bound();
                    mADVManager.mUpperBounds( tNumOwnedADVs + iOwnedCoefficient ) = tDesigns( iDesignIndex )->get_discretization_upper_bound();

                    if ( tMesh->get_mesh_type() == mtk::MeshType::HMR )
                    {
                        tOwnedijklIDs( tNumOwnedADVs + iOwnedCoefficient ) = tAllCoefijklIDs( tOwnedCoefficients( iOwnedCoefficient ) );
                    }
                }

                // Add shared coefficients to field-specific list
                for ( uint iSharedCoefficientIndex = 0; iSharedCoefficientIndex < tAllCoefIds.length(); iSharedCoefficientIndex++ )
                {
                    // Set the ADV ID as the offset plus the entity ID
                    tSharedADVIds( iDesignIndex )( iSharedCoefficientIndex ) = tOffsetID + tAllCoefIds( iSharedCoefficientIndex );
                }

                // Update offset based on maximum ID
                tAllOffsetIDs( iDesignIndex ) = tOffsetID;
                tOffsetID += tMesh->get_max_entity_id( aADVEntityRank, tDiscretizationMeshIndex );
            }
        }

        // Set owned ADV IDs
        mPDVHostManager.set_owned_adv_ids( tOwnedADVIds );

        MORIS_LOG_INFO( "Time to collect owned and shared ADVs: %f sec", ( moris::real )( clock() - tStart_Owned_Shared_ADVs ) / CLOCKS_PER_SEC );

        //----------------------------------------//
        // Create owned ADV vector                //
        //----------------------------------------//
        clock_t tStart_Create_Owned_ADVs = clock();

        // Create factory for distributed ADV vector
        sol::Matrix_Vector_Factory tDistributedFactory;

        // Create owned ADV vector
        sol::Dist_Map* tOwnedADVMap = tDistributedFactory.create_map( tOwnedADVIds );
        sol::Dist_Vector* tNewOwnedADVs = tDistributedFactory.create_vector( tOwnedADVMap, 1, false, true );

        // Determine if primitive ADVs have been created already
        if ( mPrimitiveADVs )
        {
            // Assign old primitive ADVs to initial vector
            for ( uint iADVIndex = 0; iADVIndex < mInitialPrimitiveADVs.size(); iADVIndex++ )
            {
                mInitialPrimitiveADVs( iADVIndex ) = mPrimitiveADVs->operator()( iADVIndex );
            }
        }
        else
        {
            // Create primitive ADV vector
            sol::Dist_Map* tPrimitiveADVMap = tDistributedFactory.create_map( tPrimitiveADVIds );
            mPrimitiveADVs = tDistributedFactory.create_vector( tPrimitiveADVMap, 1, false, true );
        }

        // Assign primitive ADVs to the owned vector
        if ( par_rank() == 0 )
        {
            tNewOwnedADVs->replace_global_values( tPrimitiveADVIds, mInitialPrimitiveADVs );
        }

        // Global assembly
        tNewOwnedADVs->vector_global_assembly();

        // Get primitive ADVs from owned vector
        mPrimitiveADVs->import_local_to_global( *tNewOwnedADVs );

        // Set field ADVs using distributed vector
        if ( mInitialPrimitiveADVs.size() > 0 )
        {
            for ( uint tDesignIndex = 0; tDesignIndex < tDesigns.size(); tDesignIndex++ )
            {
                tDesigns( tDesignIndex )->set_advs( mPrimitiveADVs );
            }
        }

        MORIS_LOG_INFO( "Time to create owned ADVs: %f sec", ( moris::real )( clock() - tStart_Create_Owned_ADVs ) / CLOCKS_PER_SEC );

        //----------------------------------------//
        // Convert to B-spline fields             //
        //----------------------------------------//
        clock_t tStart_Convert_to_Bspline_Fields = clock();

        // Loop to discretize geometries when requested
        for ( uint iGeometryIndex = 0; iGeometryIndex < mGeometries.size(); iGeometryIndex++ )
        {
            // Loop over MTK fields to find a match
            bool tUseMTKField = false;
            for ( const auto& iMTKField : aFields )
            {
                if ( mGeometries( iGeometryIndex )->get_name() == iMTKField->get_label() )
                {
                    mGeometries( iGeometryIndex )->discretize( iMTKField, aMeshPair, tNewOwnedADVs, tSharedADVIds( iGeometryIndex ), tAllOffsetIDs( iGeometryIndex ) );
                    tUseMTKField = true;
                    break;
                }
            }

            // Otherwise discretize with original field
            if ( not tUseMTKField )
            {
                mGeometries( iGeometryIndex )->discretize( aMeshPair, tNewOwnedADVs, tSharedADVIds( iGeometryIndex ), tAllOffsetIDs( iGeometryIndex ) );
            }

            // Shape sensitivities logic}
            mShapeSensitivities = ( mShapeSensitivities or mGeometries( iGeometryIndex )->depends_on_advs() );
        }

        // Loop to discretize properties when requested
        for ( uint iPropertyIndex = 0; iPropertyIndex < mProperties.size(); iPropertyIndex++ )
        {
            if ( mProperties( iPropertyIndex )->intended_discretization() )    // BRENDAN this if statement was added, remove if geometries are not being discretized properly
            {
                // Loop over MTK fields to find a match
                bool tUseMTKField = false;
                for ( const auto& iMTKField : aFields )
                {
                    if ( mProperties( iPropertyIndex )->get_name() == iMTKField->get_label() )
                    {
                        mProperties( iPropertyIndex )->discretize( iMTKField, aMeshPair, tNewOwnedADVs, tSharedADVIds( mGeometries.size() + iPropertyIndex ), tAllOffsetIDs( mGeometries.size() + iPropertyIndex ) );
                        tUseMTKField = true;
                        break;
                    }
                }

                // Otherwise discretize with original field
                if ( not tUseMTKField )
                {
                    mProperties( iPropertyIndex )->discretize( aMeshPair, tNewOwnedADVs, tSharedADVIds( mGeometries.size() + iPropertyIndex ), tAllOffsetIDs( mGeometries.size() + iPropertyIndex ) );
                }
            }
        }

        // Register node manager with each geometry/property TODO figure out a better way to do this; have node manager automatically copy over when discretizing?
        for ( const auto& iGeometry : mGeometries )
        {
            iGeometry->set_node_manager( mNodeManager );
        }
        for ( const auto& iProperty : mProperties )
        {
            iProperty->set_node_manager( mNodeManager );
        }

        // Update dependencies
        if ( tDesigns.size() > 0 )
        {
            std::copy( mGeometries.begin(), mGeometries.end(), tDesigns.begin() );
            std::copy( mProperties.begin(), mProperties.end(), tDesigns.begin() + mGeometries.size() );
            for ( const auto& iGeometry : mGeometries )
            {
                iGeometry->update_dependencies( tDesigns );
            }
            for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
            {
                mProperties( tPropertyIndex )->update_dependencies( tDesigns );
            }
        }

        // Delete old owned ADVs and save ADVs
        delete mOwnedADVs;
        mOwnedADVs = tNewOwnedADVs;

        MORIS_LOG_INFO( "Time to convert to Bspline fields: %f sec", ( moris::real )( clock() - tStart_Convert_to_Bspline_Fields ) / CLOCKS_PER_SEC );

        //----------------------------------------//
        // Communicate all ADV IDs to processor 0 //
        //----------------------------------------//

        clock_t tStart_Communicate_ADV_IDs = clock();

        // Sending mats
        Vector< Vector< sint > > tSendingIDs( 0 );
        Vector< Vector< real > > tSendingLowerBounds( 0 );
        Vector< Vector< real > > tSendingUpperBounds( 0 );
        Vector< Matrix< DDSMat > > tSendingijklIDs( 0 );

        // Receiving mats
        Vector< Vector< sint > > tReceivingIDs( 0 );
        Vector< Vector< real > > tReceivingLowerBounds( 0 );
        Vector< Vector< real > > tReceivingUpperBounds( 0 );
        Vector< Matrix< DDSMat > > tReceivingjklIDs( 0 );

        // Set up communication list for communicating ADV IDs
        Vector< sint > tCommunicationList( 1, 0 );
        Matrix< IdMat > tCommunicationListMat( 1, 1, 0 );
        if ( par_rank() == 0 )
        {
            // Resize communication list and sending mats
            tCommunicationList.resize( par_size() - 1 );
            tCommunicationListMat.resize( par_size() - 1, 1 );
            tSendingIDs.resize( par_size() - 1 );
            tSendingLowerBounds.resize( par_size() - 1 );
            tSendingUpperBounds.resize( par_size() - 1 );
            tSendingijklIDs.resize( par_size() - 1 );

            // Assign communication list
            for ( uint tProcessorIndex = 1; tProcessorIndex < (uint)par_size(); tProcessorIndex++ )
            {
                tCommunicationList( tProcessorIndex - 1 ) = tProcessorIndex;
                tCommunicationListMat( tProcessorIndex - 1 ) = tProcessorIndex;
            }
        }
        else
        {
            tSendingIDs         = { tOwnedADVIds };
            tSendingLowerBounds = { mADVManager.mLowerBounds };
            tSendingUpperBounds = { mADVManager.mUpperBounds };
            tSendingijklIDs     = { tOwnedijklIDs };
        }

        // Communicate mats
        communicate_vectors( tCommunicationList, tSendingIDs, tReceivingIDs );
        communicate_vectors( tCommunicationList, tSendingLowerBounds, tReceivingLowerBounds );
        communicate_vectors( tCommunicationList, tSendingUpperBounds, tReceivingUpperBounds );
        if ( tMesh->get_mesh_type() == mtk::MeshType::HMR )
        {
            communicate_mats( tCommunicationListMat, tSendingijklIDs, tReceivingjklIDs );
        }

        MORIS_LOG_INFO( "Time to communicate ADV IDs: %f sec", ( moris::real )( clock() - tStart_Communicate_ADV_IDs ) / CLOCKS_PER_SEC );

        // Assemble full ADVs/bounds
        clock_t tStart_ADV_Bounds = clock();

        if ( par_rank() == 0 )
        {
            // Start full IDs with owned IDs on processor 0
            mFullADVIds = tOwnedADVIds;
            if ( tMesh->get_mesh_type() == mtk::MeshType::HMR )
            {
                mFullijklIDs = tOwnedijklIDs;
            }
            else
            {
                mFullijklIDs.set_size( 0, 0 );
            }

            // Assemble additional IDs/bounds from other processors
            for ( uint tProcessorIndex = 1; tProcessorIndex < (uint)par_size(); tProcessorIndex++ )
            {
                // Get number of received ADVs
                uint tFullADVsFilled    = mFullADVIds.size();
                uint tFullijklIDsFilled = mFullijklIDs.length();
                uint tNumReceivedADVs   = tReceivingIDs( tProcessorIndex - 1 ).size();

                // Resize full ADV IDs and bounds
                mFullADVIds.resize( tFullADVsFilled + tNumReceivedADVs );
                mADVManager.mLowerBounds.resize( tFullADVsFilled + tNumReceivedADVs );
                mADVManager.mUpperBounds.resize( tFullADVsFilled + tNumReceivedADVs );
                if ( tMesh->get_mesh_type() == mtk::MeshType::HMR )
                {
                    mFullijklIDs.resize( tFullijklIDsFilled + tNumReceivedADVs, 1 );
                }

                // Assign received ADV IDs
                for ( uint tADVIndex = 0; tADVIndex < tNumReceivedADVs; tADVIndex++ )
                {
                    mFullADVIds( tFullADVsFilled + tADVIndex ) = tReceivingIDs( tProcessorIndex - 1 )( tADVIndex );
                    mADVManager.mLowerBounds( tFullADVsFilled + tADVIndex ) =
                            tReceivingLowerBounds( tProcessorIndex - 1 )( tADVIndex );
                    mADVManager.mUpperBounds( tFullADVsFilled + tADVIndex ) =
                            tReceivingUpperBounds( tProcessorIndex - 1 )( tADVIndex );

                    if ( tMesh->get_mesh_type() == mtk::MeshType::HMR )
                    {
                        mFullijklIDs( tFullijklIDsFilled + tADVIndex ) =
                                tReceivingjklIDs( tProcessorIndex - 1 )( tADVIndex );
                    }
                }
            }
        }
        else
        {
            mADVManager.mLowerBounds.clear();
            mADVManager.mUpperBounds.clear();
            mFullijklIDs.set_size( 0, 0 );
        }

        MORIS_LOG_INFO( "Time to assemble ADVs and bounds on Proc 0: %f sec", ( moris::real )( clock() - tStart_ADV_Bounds ) / CLOCKS_PER_SEC );

        // Reset mesh information
        clock_t tStart_Reset_Mesh_Info = clock();
        this->reset_mesh_information( tMesh );

        MORIS_LOG_INFO( "Time to reset mesh information: %f sec", ( moris::real )( clock() - tStart_Reset_Mesh_Info ) / CLOCKS_PER_SEC );

        // ADV filter (adv_filter_radius): rebuilt for the new discretization
        this->build_adv_filter();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::reset_mesh_information( mtk::Interpolation_Mesh* aMesh )
    {
        // Register spatial dimension
        mNumSpatialDimensions = aMesh->get_spatial_dim();

        // Set GEN nodes
        mNodeManager.reset_background_nodes( aMesh );

        // Reset PDV host manager
        mPDVHostManager.reset();

        // Reset info related to the mesh
        this->reset_decomposition_order();
        for ( uint tGeometryIndex = 0; tGeometryIndex < mGeometries.size(); tGeometryIndex++ )
        {
            mGeometries( tGeometryIndex )->reset_nodal_data( aMesh );
        }
        for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
        {
            mProperties( tPropertyIndex )->reset_nodal_data( aMesh );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Geometry_Engine::communicate_missing_owned_coefficients(
            mtk::Mesh_Pair&  aMeshPair,
            Matrix< IdMat >& aAllCoefIds,
            Matrix< IdMat >& aAllCoefOwners,
            Matrix< IdMat >& aAllCoefijklIds,
            Vector< uint >&    aNumCoeff,
            uint             aFieldIndex,
            uint             aDiscretizationMeshIndex,
            mtk::MeshType    aMeshType )
    {

        Matrix< IdMat > tCommTable = aMeshPair.get_interpolation_mesh()->get_communication_table();

        // Build communication table map to determine the right position for each processor rank. +1 because c++ is 0 based
        Matrix< DDSMat > tCommTableMap( tCommTable.max() + 1, 1, -1 );

        moris::uint tNumCommProcs = tCommTable.numel();

        // Loop over communication table to fill the communication table map
        for ( moris::uint Ik = 0; Ik < tNumCommProcs; Ik++ )
        {
            tCommTableMap( tCommTable( Ik ) ) = Ik;
        }

        Vector< Matrix< IdMat > > tSharedCoeffsPosGlobal( tNumCommProcs );
        Vector< Matrix< IdMat > > tSharedCoeffsijklIdGlobal( tNumCommProcs );

        // Set Mat to store number of shared coeffs per processor
        Matrix< DDUMat > tNumSharedCoeffsPerProc( tNumCommProcs, 1, 0 );

        // Count number of coeffs per proc which have to be communicated
        for ( moris::uint Ib = 0; Ib < aAllCoefIds.numel(); Ib++ )
        {
            // Check if coeffs at this position is not NULL
            if ( aAllCoefIds( Ib ) != gNoID && aAllCoefOwners( Ib ) != par_rank() )
            {

                // get owning processor
                moris::moris_id tProcID = aAllCoefOwners( Ib );

                moris::sint tProcIdPos = tCommTableMap( tProcID );

                MORIS_ASSERT( tProcIdPos != gNoID,
                        "communicate_missing_owned_coefficients: Map returns proc rank -1. Check communication table" );

                // Add +1 to the processor number of shared coeffs per processor
                tNumSharedCoeffsPerProc( tProcIdPos )++;
            }
        }

        // Set size of the moris::Mats in the Cell
        for ( moris::uint Ik = 0; Ik < tNumCommProcs; Ik++ )
        {
            if ( tNumSharedCoeffsPerProc( Ik ) != 0 )
            {
                tSharedCoeffsPosGlobal( Ik ).set_size( tNumSharedCoeffsPerProc( Ik ), 1 );
                tSharedCoeffsijklIdGlobal( Ik ).set_size( tNumSharedCoeffsPerProc( Ik ), 1 );
            }
        }

        // Temporary Mat to add external coeffs ids at the next spot in the matrix which will be communicated
        Matrix< DDUMat > tShredCoeffPosPerProc( tNumCommProcs, 1, 0 );

        // Loop over coeffs per type
        for ( moris::uint Ia = 0; Ia < aAllCoefIds.numel(); Ia++ )
        {
            // Check if coeffs at this position is not NULL
            if ( aAllCoefIds( Ia ) != gNoID && aAllCoefOwners( Ia ) != par_rank() )
            {
                // Get owning processor
                moris::uint tProcID = aAllCoefOwners( Ia );

                moris::sint tProcIdPos = tCommTableMap( tProcID );

                // Add owning processor id to moris::Mat
                tSharedCoeffsPosGlobal( tProcIdPos )( tShredCoeffPosPerProc( tProcIdPos ) ) =
                        aAllCoefIds( Ia );

                if ( aMeshType == mtk::MeshType::HMR )
                {
                    tSharedCoeffsijklIdGlobal( tProcIdPos )( tShredCoeffPosPerProc( tProcIdPos ) ) =
                            aAllCoefijklIds( Ia );
                }

                tShredCoeffPosPerProc( tProcIdPos )++;
            }
        }

        // receiving list
        Vector< Matrix< IdMat > > tMatsToReceive;
        Vector< Matrix< IdMat > > tMatsToReceiveijklID;

        barrier();

        // Communicate position of shared adofs to the owning processor
        communicate_mats(
                tCommTable,
                tSharedCoeffsPosGlobal,
                tMatsToReceive );

        barrier();

        if ( aMeshType == mtk::MeshType::HMR )
        {
            communicate_mats(
                    tCommTable,
                    tSharedCoeffsijklIdGlobal,
                    tMatsToReceiveijklID );

            MORIS_ASSERT( tMatsToReceiveijklID.size() == tMatsToReceive.size(), "size must be the same" );
        }

        map< moris_id, moris_index > tCoeffGlobalToLocalMap;
        aMeshPair.get_interpolation_mesh()->get_adof_map(
                aDiscretizationMeshIndex,
                tCoeffGlobalToLocalMap );

        // Loop over all Mats set dummy owned coeffs
        for ( moris::uint Ik = 0; Ik < tMatsToReceive.size(); Ik++ )
        {
            for ( moris::uint Ii = 0; Ii < tMatsToReceive( Ik ).numel(); Ii++ )
            {
                // Get owned coeff Index
                moris_id    tID            = tMatsToReceive( Ik )( Ii );
                moris_index tLocalCoeffInd = tCoeffGlobalToLocalMap.find( tID );

                if ( aAllCoefIds( tLocalCoeffInd ) == gNoID )
                {
                    aAllCoefIds( tLocalCoeffInd )    = tID;
                    aAllCoefOwners( tLocalCoeffInd ) = par_rank();

                    if ( aMeshType == mtk::MeshType::HMR )
                    {
                        aAllCoefijklIds( tLocalCoeffInd ) = tMatsToReceiveijklID( Ik )( Ii );
                    }

                    aNumCoeff( aFieldIndex )++;
                }

                MORIS_ASSERT( aAllCoefIds( tLocalCoeffInd ) == tID,
                        "communicate_missing_owned_coefficients( ), coefficient IDs are not parallel consistent" );

                if ( aMeshType == mtk::MeshType::HMR )
                {
                    MORIS_ASSERT( aAllCoefijklIds( tLocalCoeffInd ) == tMatsToReceiveijklID( Ik )( Ii ),
                            "communicate_missing_owned_coefficients( ), coefficient ijkl IDs are not parallel consistent" );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::output_fields( mtk::Mesh* aMesh )
    {
        // Tracer
        Tracer tTracer( "GEN", "Output fields" );

        this->output_fields_on_mesh( aMesh, mOutputMeshFile );
        this->write_geometry_fields( aMesh, mGeometryFieldFile );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::output_fields_on_mesh(
            mtk::Mesh*  aMesh,
            std::string aExodusFileName )
    {
        // time shift
        real tTimeShift = 0.0;

        if ( not aExodusFileName.empty() )
        {
            if ( mTimeOffset > 0 )
            {
                // get optimization iteration
                uint tOptIter = gLogger.get_opt_iteration();

                // set name
                std::string tOptIterStrg = std::to_string( tOptIter );
                aExodusFileName += ".e-s." + std::string( 4 - tOptIterStrg.length(), '0' ) + tOptIterStrg;

                // determine time shift
                tTimeShift = tOptIter * mTimeOffset;
            }

            // Write mesh
            mtk::Writer_Exodus tWriter( aMesh );
            tWriter.write_mesh( "./", aExodusFileName, "./", "gen_temp.exo" );

            // Setup field names
            uint tNumGeometryFields = 0;
            uint tNumPropertyFields = 0;
            for ( uint iGeom = 0; iGeom < mGeometries.size(); iGeom++ )
            {
                tNumGeometryFields += mGeometries( iGeom )->get_num_fields();
            }
            for ( uint iProperty = 0; iProperty < mProperties.size(); iProperty++ )
            {
                tNumPropertyFields += mProperties( iProperty )->get_num_fields();
            }
            Vector< std::string > tFieldNames( tNumGeometryFields + tNumPropertyFields );

            // Geometry field names
            uint iFieldIndex = 0;
            for ( uint tGeometryIndex = 0; tGeometryIndex < mGeometries.size(); tGeometryIndex++ )
            {
                for ( uint iGeometryFieldIndex = 0; iGeometryFieldIndex < mGeometries( tGeometryIndex )->get_num_fields(); iGeometryFieldIndex++ )
                {
                    tFieldNames( iFieldIndex ) = mGeometries( tGeometryIndex )->get_name();
                    if ( tFieldNames( tGeometryIndex ).empty() )
                    {
                        tFieldNames( tGeometryIndex ) = "Geometry " + std::to_string( tGeometryIndex ) + "Field " + std::to_string( iGeometryFieldIndex );
                    }
                    iFieldIndex++;
                }
            }

            MORIS_ASSERT( iFieldIndex == tNumGeometryFields, "GEN - Geometry_Engine::output_fields_on_mesh() Number of output fields does not equal total number of geometry fields." );

            // Property field names
            for ( uint tPropertyIndex = 0; tPropertyIndex < tNumPropertyFields; tPropertyIndex++ )
            {
                for ( uint iPropertyFieldIndex = 0; iPropertyFieldIndex < mProperties( tPropertyIndex )->get_num_fields(); iPropertyFieldIndex++ )
                {
                    tFieldNames( tNumGeometryFields + tPropertyIndex ) = mProperties( tPropertyIndex )->get_name();
                    if ( tFieldNames( tNumGeometryFields + tPropertyIndex ).empty() )
                    {
                        tFieldNames( tNumGeometryFields + tPropertyIndex ) = "Property " + std::to_string( tPropertyIndex ) + "Field " + std::to_string( iPropertyFieldIndex );
                    }
                }
            }

            // write time to file
            tWriter.set_time( tTimeShift );

            // Set nodal fields based on field names
            tWriter.set_nodal_fields( tFieldNames );

            // Get all node coordinates
            Vector< Matrix< DDRMat > > tNodeCoordinates( aMesh->get_num_nodes() );
            for ( uint tNodeIndex = 0; tNodeIndex < aMesh->get_num_nodes(); tNodeIndex++ )
            {
                tNodeCoordinates( tNodeIndex ) = aMesh->get_node_coordinate( tNodeIndex );
            }

            // Loop over geometries
            for ( uint tGeometryIndex = 0; tGeometryIndex < mGeometries.size(); tGeometryIndex++ )
            {
                for ( uint iGeometryFieldIndex = 0; iGeometryFieldIndex < mGeometries( tGeometryIndex )->get_num_fields(); iGeometryFieldIndex++ )
                {
                    // Create field vector
                    Matrix< DDRMat > tFieldData( aMesh->get_num_nodes(), 1 );

                    for ( uint tNodeIndex = 0; tNodeIndex < aMesh->get_num_nodes(); tNodeIndex++ )
                    {
                        // Get design info from the geometry
                        Vector< real > tGeometryInfo;
                        mGeometries( tGeometryIndex )->get_design_info( tNodeIndex, tNodeCoordinates( tNodeIndex ), tGeometryInfo );

                        // Assign field to vector
                        tFieldData( tNodeIndex ) = tGeometryInfo( iGeometryFieldIndex );
                    }

                    // Create field on mesh
                    tWriter.write_nodal_field( tFieldNames( tGeometryIndex ), tFieldData );
                }
            }

            // Loop over properties
            for ( uint tPropertyIndex = 0; tPropertyIndex < mProperties.size(); tPropertyIndex++ )
            {
                for ( uint iPropertyFieldIndex = 0; iPropertyFieldIndex < mProperties( tPropertyIndex )->get_num_fields(); iPropertyFieldIndex++ )
                {
                    // Create field vector
                    Matrix< DDRMat > tFieldData( aMesh->get_num_nodes(), 1 );

                    // Loop over all nodes on the mesh
                    for ( uint tNodeIndex = 0; tNodeIndex < aMesh->get_num_nodes(); tNodeIndex++ )
                    {
                        // Get design info from the property
                        Vector< real > tPropertyInfo;
                        mProperties( tPropertyIndex )->get_design_info( tNodeIndex, tNodeCoordinates( tNodeIndex ), tPropertyInfo );

                        // Assign field to vector
                        tFieldData( tNodeIndex ) = tPropertyInfo( iPropertyFieldIndex );
                    }

                    // Create field on mesh
                    tWriter.write_nodal_field( tFieldNames( tNumGeometryFields + tPropertyIndex ), tFieldData );
                }
            }

            // Finalize
            tWriter.close_file( true );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::write_geometry_fields(
            mtk::Mesh*         aMesh,
            const std::string& aBaseFileName )
    {
        if ( not aBaseFileName.empty() )
        {
            // Get all node coordinates
            Vector< Matrix< DDRMat > > tNodeCoordinates( aMesh->get_num_nodes() );
            for ( uint tNodeIndex = 0; tNodeIndex < aMesh->get_num_nodes(); tNodeIndex++ )
            {
                tNodeCoordinates( tNodeIndex ) = aMesh->get_node_coordinate( tNodeIndex );
            }

            // Loop over geometries
            for ( uint tGeometryIndex = 0; tGeometryIndex < mGeometries.size(); tGeometryIndex++ )
            {
                // Loop over fields for this geometry
                Vector< std::ofstream > tOutFiles( mGeometries( tGeometryIndex )->get_num_fields() );
                for ( uint iGeometryFieldIndex = 0; iGeometryFieldIndex < mGeometries( tGeometryIndex )->get_num_fields(); iGeometryFieldIndex++ )
                {
                    // Create file
                    tOutFiles( iGeometryFieldIndex ).open( aBaseFileName + "_" + std::to_string( tGeometryIndex ) + "field_" + std::to_string( iGeometryFieldIndex ) + ".txt" );
                }

                // Write to file
                for ( uint tNodeIndex = 0; tNodeIndex < aMesh->get_num_nodes(); tNodeIndex++ )
                {
                    Vector< real > tGeometryInfo;
                    mGeometries( tGeometryIndex )->get_design_info( tNodeIndex, tNodeCoordinates( tNodeIndex ), tGeometryInfo );

                    for ( uint iGeometryFieldIndex = 0; iGeometryFieldIndex < mGeometries( tGeometryIndex )->get_num_fields(); iGeometryFieldIndex++ )
                    {
                        // Coordinates
                        for ( uint tDimension = 0; tDimension < mNumSpatialDimensions; tDimension++ )
                        {
                            tOutFiles( iGeometryFieldIndex ) << tNodeCoordinates( tNodeIndex )( tDimension ) << ", ";
                        }

                        // Fill unused dimensions with zeros
                        for ( uint tDimension = mNumSpatialDimensions; tDimension < 3; tDimension++ )
                        {
                            tOutFiles( iGeometryFieldIndex ) << 0.0 << ", ";
                        }

                        // Level-set field
                        tOutFiles( iGeometryFieldIndex ) << tGeometryInfo( iGeometryFieldIndex ) << '\n';
                    }
                }

                // Close files
                for ( uint iOutFile = 0; iOutFile < tOutFiles.size(); iOutFile++ )
                {
                    tOutFiles( iOutFile ).close();
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------
    // PRIVATE
    //--------------------------------------------------------------------------------------------------------------
    void
    Geometry_Engine::create_interpolation_pdvs(
            mtk::Interpolation_Mesh*         aInterpolationMesh,
            mtk::Integration_Mesh*           aIntegrationMesh,
            Vector< Vector< Vector< PDV_Type > > > aPDVTypes )
    {
        // Tracer
        Tracer tTracer( "GEN", "Create interpolation PDV hosts" );

        // Get information from integration mesh
        uint tNumSets = aPDVTypes.size();

        // Size node information cells
        Vector< Vector< uint > >     tNodeIndicesPerSet( tNumSets );
        Vector< Vector< sint > >     tNodeIdsPerSet( tNumSets );
        Vector< Vector< uint > >     tNodeOwnersPerSet( tNumSets );
        Vector< Matrix< DDRMat > > tNodeCoordinatesPerSet( tNumSets );

        // Get communication table and map
        Matrix< IdMat >  tCommTable             = aInterpolationMesh->get_communication_table();
        Vector< moris_id > tCommunicationTableMap = build_communication_table_map( tCommTable );

        // TODO change over to just use a cell to begin with
        Vector< moris_index > tCommunicationTable( tCommTable.length() );
        for ( uint iCommTableIndex = 0; iCommTableIndex < tCommunicationTable.size(); iCommTableIndex++ )
        {
            tCommunicationTable( iCommTableIndex ) = tCommTable( iCommTableIndex );
        }

        // Loop through sets in integration mesh
        for ( uint iMeshSetIndex = 0; iMeshSetIndex < tNumSets; iMeshSetIndex++ )
        {
            // Determine number of nodes if there are PDVs on this set
            if ( aPDVTypes( iMeshSetIndex ).size() > 0 )
            {
                // Get set pointer
                mtk::Set* tSet = aIntegrationMesh->get_set_by_index( iMeshSetIndex );

                // Select sides of interpolation cells to get info from
                Vector< mtk::Leader_Follower > tSetSides = mtk::get_leader_follower( tSet->get_set_type() );

                // Get number of clusters on set
                uint tNumberOfClusters = tSet->get_num_clusters_on_set();

                // Number of nodes on this set
                uint tNumberOfNodesInSet = 0;

                // Number of shared nodes on this set per proc
                Vector< uint > tNumSharedNodesPerProc( tCommunicationTable.size() );

                // Loop over clusters on this set to count nodes
                for ( uint tClusterIndex = 0; tClusterIndex < tNumberOfClusters; tClusterIndex++ )
                {
                    // get pointer to cluster
                    const mtk::Cluster* tCluster = tSet->get_clusters_by_index( tClusterIndex );

                    // Loop over leader/follower
                    for ( mtk::Leader_Follower iLeaderFollower : tSetSides )
                    {
                        // Get node indices in cluster
                        mtk::Cell const *  tBaseCell            = tCluster->get_interpolation_cell( iLeaderFollower ).get_base_cell();
                        Matrix< IndexMat > tNodeOwnersInCluster = tBaseCell->get_vertex_owners();

                        // Add to the number of base nodes on this set
                        tNumberOfNodesInSet += tNodeOwnersInCluster.length();

                        // Determine if we need to check for shared nodes
                        if ( par_size() > 1 )
                        {
                            // Get number of shared nodes with each proc
                            for ( uint iNodeInCluster = 0; iNodeInCluster < tNodeOwnersInCluster.length(); iNodeInCluster++ )
                            {
                                // Determine if this proc is not node owner
                                moris_index tNodeOwner = tNodeOwnersInCluster( iNodeInCluster );
                                if ( tNodeOwner not_eq par_rank() )
                                {
                                    // Count up number of shared nodes with that proc
                                    tNumSharedNodesPerProc( tCommunicationTableMap( tNodeOwner ) )++;
                                }
                            }
                        }
                    }
                }

                // Communicate to owning proc about shared nodes
                Vector< uint > tNumOwnedNodesPerProc( tCommunicationTable.size() );
                communicate_scalars( tCommunicationTable, tNumSharedNodesPerProc, tNumOwnedNodesPerProc );

                // Add number of nodes this proc owns that it may not know is on the set
                tNumberOfNodesInSet += std::accumulate( tNumOwnedNodesPerProc.begin(), tNumOwnedNodesPerProc.end(), 0 );

                // Resize node indices, IDs, owners, and coordinates for this set
                tNodeIndicesPerSet( iMeshSetIndex ).resize( tNumberOfNodesInSet, 0 );
                tNodeIdsPerSet( iMeshSetIndex ).resize( tNumberOfNodesInSet, -1 );
                tNodeOwnersPerSet( iMeshSetIndex ).resize( tNumberOfNodesInSet, 0 );
                tNodeCoordinatesPerSet( iMeshSetIndex ).resize( tNumberOfNodesInSet, mNumSpatialDimensions );

                // Loop over clusters on this set
                uint tCurrentNode = 0;
                for ( uint iClusterIndex = 0; iClusterIndex < tNumberOfClusters; iClusterIndex++ )
                {
                    // get pointer to cluster
                    const mtk::Cluster* tCluster = tSet->get_clusters_by_index( iClusterIndex );

                    // Loop over leader/follower
                    for ( mtk::Leader_Follower iLeaderFollower : tSetSides )
                    {
                        // Get base interpolation cell
                        mtk::Cell const * tBaseCell = tCluster->get_interpolation_cell( iLeaderFollower ).get_base_cell();

                        // Indices, IDs, and ownership of base cell nodes in cluster
                        Matrix< IndexMat > tNodeIndicesInCluster     = tBaseCell->get_vertex_inds();
                        Matrix< IdMat >    tNodeIdsInCluster         = tBaseCell->get_vertex_ids();
                        Matrix< IndexMat > tNodeOwnersInCluster      = tBaseCell->get_vertex_owners();
                        Matrix< DDRMat >   tNodeCoordinatesInCluster = tBaseCell->get_vertex_coords();

                        // number of base nodes in cluster
                        uint tNumberOfBaseNodes = tNodeIndicesInCluster.length();

                        // check for consistency
                        MORIS_ASSERT( tNodeIdsInCluster.length() == tNumberOfBaseNodes and tNodeOwnersInCluster.length() == tNumberOfBaseNodes,
                                "Geometry_Engine::create_interpolation_pdvs - inconsistent cluster information.\n" );

                        // FIXME This list has duplicate entries. Functionality is working as is, but is slightly slower. Mesh needs to provide unique nodes per set to fix this.
                        for ( uint iNodeInCluster = 0; iNodeInCluster < tNumberOfBaseNodes; iNodeInCluster++ )
                        {
                            // Set node index/ID/owner info
                            tNodeIndicesPerSet( iMeshSetIndex )( tCurrentNode ) = tNodeIndicesInCluster( iNodeInCluster );
                            tNodeIdsPerSet( iMeshSetIndex )( tCurrentNode )     = tNodeIdsInCluster( iNodeInCluster );
                            tNodeOwnersPerSet( iMeshSetIndex )( tCurrentNode )  = tNodeOwnersInCluster( iNodeInCluster );
                            tNodeCoordinatesPerSet( iMeshSetIndex ).get_row( tCurrentNode ) =
                                    tNodeCoordinatesInCluster.get_row( iNodeInCluster );

                            // Increment index in overall lists
                            tCurrentNode++;
                        }
                    }
                }

                // Determine if we need to check for shared nodes
                if ( par_size() > 1 )
                {
                    // Create lists of shared nodes to communicate
                    Vector< Vector< sint > > tSharedNodeIdsOnSet( tCommunicationTable.size() );
                    for ( uint iProcIndex = 0; iProcIndex < tCommunicationTable.size(); iProcIndex++ )
                    {
                        tSharedNodeIdsOnSet( iProcIndex ).resize( tNumSharedNodesPerProc( iProcIndex ) );
                        tNumSharedNodesPerProc( iProcIndex ) = 0;
                    }

                    // Copy over shared node IDs from currently known nodes
                    for ( uint iNodeInSet = 0; iNodeInSet < tCurrentNode; iNodeInSet++ )
                    {
                        // Determine if this proc is not node owner
                        moris_index tNodeOwner = tNodeOwnersPerSet( iMeshSetIndex )( iNodeInSet );
                        if ( tNodeOwner not_eq par_rank() )
                        {
                            // Get mapped proc index
                            uint tCommunicationProcIndex = tCommunicationTableMap( tNodeOwner );

                            // Add node ID to communication list
                            tSharedNodeIdsOnSet( tCommunicationProcIndex )( tNumSharedNodesPerProc( tCommunicationProcIndex )++ ) = tNodeIdsPerSet( iMeshSetIndex )( iNodeInSet );
                        }
                    }

                    // Create owned ID cell
                    Vector< Vector< sint > > tOwnedNodeIdsOnSet( tCommunicationTable.size() );

                    // Communicate IDs of shared nodes to the owning processor
                    communicate_vectors(
                            tCommunicationTable,
                            tSharedNodeIdsOnSet,
                            tOwnedNodeIdsOnSet );

                    // Add new node information to this set
                    for ( uint iProcIndex = 0; iProcIndex < tCommunicationTable.size(); iProcIndex++ )
                    {

                        for ( uint iSharedNodeListIndex = 0; iSharedNodeListIndex < tOwnedNodeIdsOnSet( iProcIndex ).size(); iSharedNodeListIndex++ )
                        {
                            // Get owned node ID
                            moris_id tNodeId = tOwnedNodeIdsOnSet( iProcIndex )( iSharedNodeListIndex );

                            // Get index on this proc
                            moris_index tNodeIndex = aInterpolationMesh->get_background_mesh().get_loc_entity_ind_from_entity_glb_id( tNodeId, mtk::EntityRank::NODE );

                            // Get coordinates
                            Matrix< DDRMat > tNodeCoordinates = aInterpolationMesh->get_node_coordinate( tNodeIndex );

                            // Set node index/ID/owner/coordinates
                            tNodeIndicesPerSet( iMeshSetIndex )( tCurrentNode ) = tNodeIndex;
                            tNodeIdsPerSet( iMeshSetIndex )( tCurrentNode )     = tNodeId;
                            tNodeOwnersPerSet( iMeshSetIndex )( tCurrentNode )  = par_rank();
                            tNodeCoordinatesPerSet( iMeshSetIndex ).set_row( tCurrentNode, tNodeCoordinates );

                            // Increment index in overall lists
                            tCurrentNode++;
                        }
                    }
                }
            }
        }

        // Create hosts of nodes of non-unzipped interpolation nodes
        mPDVHostManager.create_interpolation_pdv_hosts(
                tNodeIndicesPerSet,
                tNodeIdsPerSet,
                tNodeOwnersPerSet,
                tNodeCoordinatesPerSet );

        // Loop over properties to assign PDVs on this set
        for ( const auto& iProperty : mProperties )
        {
            // Check if this is an interpolation PDV
            MORIS_ERROR( iProperty->is_interpolation_pdv(),
                    "Assignment of PDVs is only supported with an interpolation mesh right now." );

            // Get PDV type and all mesh set indices for this property
            PDV_Type     tPDVType        = iProperty->get_pdv_type();
            Vector< uint > tMeshSetIndices = iProperty->get_pdv_mesh_set_indices( aIntegrationMesh );

            // Loop through nodes in these sets
            for ( uint iMeshSetIndex : tMeshSetIndices )
            {
                for ( uint iNodeInSet = 0; iNodeInSet < tNodeIndicesPerSet( iMeshSetIndex ).size(); iNodeInSet++ )
                {
                    // Create interpolation PDV
                    mPDVHostManager.create_interpolation_pdv( tNodeIndicesPerSet( iMeshSetIndex )( iNodeInSet ), tPDVType, iProperty );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Geometry_Engine::set_integration_pdv_types( mtk::Integration_Mesh* aIntegrationMesh )
    {
        // Tracer
        Tracer tTracer( "GEN", "Set integration PDV types" );

        // Get information from integration mesh
        uint tNumSets = aIntegrationMesh->get_num_sets();

        // Cell of IG PDV_Type types
        Vector< PDV_Type > tCoordinatePDVs( mNumSpatialDimensions );

        switch ( mNumSpatialDimensions )
        {
            case 2:
            {
                tCoordinatePDVs( 0 ) = PDV_Type::X_COORDINATE;
                tCoordinatePDVs( 1 ) = PDV_Type::Y_COORDINATE;
                break;
            }
            case 3:
            {
                tCoordinatePDVs( 0 ) = PDV_Type::X_COORDINATE;
                tCoordinatePDVs( 1 ) = PDV_Type::Y_COORDINATE;
                tCoordinatePDVs( 2 ) = PDV_Type::Z_COORDINATE;
                break;
            }
            default:
            {
                MORIS_ERROR( false, "Geometry Engine only works for 2D and 3D models." );
            }
        }

        // Loop through sets
        Vector< Vector< Vector< PDV_Type > > > tPDVTypes( tNumSets );
        for ( uint tMeshSetIndex = 0; tMeshSetIndex < tNumSets; tMeshSetIndex++ )
        {
            // PDV_Type types per set
            tPDVTypes( tMeshSetIndex ).resize( 1 );
            tPDVTypes( tMeshSetIndex )( 0 ) = tCoordinatePDVs;
        }

        // Set PDV types
        mPDVHostManager.set_integration_pdv_types( tPDVTypes );
        mPDVHostManager.set_requested_integration_pdv_types( tCoordinatePDVs );
    }

    //--------------------------------------------------------------------------------------------------------------

    Phase_Table
    Geometry_Engine::create_phase_table(
            const Module_Parameter_Lists& aParameterLists,
            const std::shared_ptr< Library_IO >& aLibrary )
    {
        // Get number of geometries
        uint tNumGeometries = aParameterLists( 1 ).size();

        // Recreate phase table via different methods if needed
        std::string tPhaseFunctionName = aParameterLists( 0 )( 0 ).get< std::string >( "phase_function_name" );
        if ( not tPhaseFunctionName.empty() )
        {
            // User-defined phase function
            return { aLibrary->load_function< PHASE_FUNCTION >( tPhaseFunctionName ),
                    static_cast< uint >( aParameterLists( 0 )( 0 ).get< sint >( "number_of_phases" ) ) };
        }
        else if ( not aParameterLists( 0 )( 0 ).get< std::string >( "phase_table" ).empty() )
        {
            // User-defined bulk phases
            return { tNumGeometries, string_to_matrix< DDUMat >( aParameterLists( 0 )( 0 ).get< std::string >( "phase_table" ) ) };
        }
        else
        {
            // Unique phase per geometry combination
            return { tNumGeometries };
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Phase_Table
    Geometry_Engine::create_phase_table(
            uint                    aNumGeometries,
            const Matrix< DDUMat >& aBulkPhases,
            PHASE_FUNCTION          aPhaseFunction,
            uint                    aNumPhases )
    {
        // Tracer
        Tracer tTracer( "GEN", "Create phase table" );

        if ( aPhaseFunction )
        {
            return { aPhaseFunction, aNumPhases };
        }
        else if ( aBulkPhases.length() > 0 )
        {
            return { aNumGeometries, aBulkPhases };
        }
        else
        {
            return { aNumGeometries };
        }
    }

    //--------------------------------------------------------------------------------------------------------------

}
