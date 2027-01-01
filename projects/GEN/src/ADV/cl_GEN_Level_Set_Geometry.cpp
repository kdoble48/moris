/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Level_Set_Geometry.cpp
 *
 */

#include "cl_GEN_Level_Set_Geometry.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <utility>
#include "cl_GEN_Intersection_Node_Linear.hpp"
#include "cl_GEN_Intersection_Node_Bilinear.hpp"
#include "cl_GEN_Intersection_Node_Analytic.hpp"
#include "cl_GEN_Derived_Node.hpp"
#include "cl_GEN_Parent_Node.hpp"
#include "cl_GEN_Basis_Node.hpp"
#include "cl_GEN_Interpolation.hpp"
#include "cl_GEN_Crease_Field.hpp"
#include "cl_GEN_Field_Evaluation_Log.hpp"
#include "cl_MTK_Interpolation_Function_Base.hpp"
#include "cl_MTK_Interpolation_Function_Factory.hpp"
#include "fn_det.hpp"
#include "fn_dot.hpp"
#include "fn_inv.hpp"
#include "fn_norm.hpp"
#include "fn_stringify_matrix.hpp"
#include "cl_Logger.hpp"

namespace moris::gen
{

    //--------------------------------------------------------------------------------------------------------------

    Level_Set_Parameters::Level_Set_Parameters( const Parameter_List& aParameterList )
            : Field_Parameters( aParameterList )
            , Design_Parameters( aParameterList )
            , mIsocontourThreshold( aParameterList.get< real >( "isocontour_threshold" ) )
            , mIsocontourTolerance( aParameterList.get< real >( "isocontour_tolerance" ) )
            , mIntersectionTolerance( aParameterList.get< real >( "intersection_tolerance" ) )
            , mUseAnalyticIntersection( aParameterList.exists( "use_analytic_intersection" ) and aParameterList.get< bool >( "use_analytic_intersection" ) )
            , mAnalyticIntersectionMaxIterations( aParameterList.exists( "analytic_intersection_max_iterations" ) ? aParameterList.get< uint >( "analytic_intersection_max_iterations" ) : 200 )
            , mCrispEdges( aParameterList.exists( "crisp_edges" ) and aParameterList.get< bool >( "crisp_edges" ) )
            , mFeatureRefinementSamples( aParameterList.exists( "feature_refinement_samples" ) ? aParameterList.get< uint >( "feature_refinement_samples" ) : 0 )
            , mFeatureRefinementLipschitz( aParameterList.exists( "feature_refinement_lipschitz" ) ? aParameterList.get< real >( "feature_refinement_lipschitz" ) : 0.0 )
            , mFeatureRefinementDepthTolerance( aParameterList.exists( "feature_refinement_depth_tolerance" ) ? aParameterList.get< real >( "feature_refinement_depth_tolerance" ) : 0.02 )
            , mFeatureQueryPoints( aParameterList.exists( "feature_query_points" ) ? parse_feature_query_points( aParameterList.get< std::string >( "feature_query_points" ) ) : Vector< Feature_Query_Point >() )
            , mFeatureQueryFunctionName( aParameterList.exists( "feature_query_function" ) ? aParameterList.get< std::string >( "feature_query_function" ) : "" )
            , mFeatureQueryCheck( aParameterList.exists( "feature_query_check" ) ? aParameterList.get< uint >( "feature_query_check" ) : 1 )
            , mFeatureQueryRefine( aParameterList.exists( "feature_query_refine" ) and aParameterList.get< bool >( "feature_query_refine" ) )
            , mLogFieldEvaluations( aParameterList.exists( "log_field_evaluations" ) ? aParameterList.get< std::string >( "log_field_evaluations" ) : "" )
            , mLogFieldEvaluationsBox( aParameterList.exists( "log_field_evaluations_box" ) ? aParameterList.get< std::string >( "log_field_evaluations_box" ) : "" )
            , mFeatureRefinementRedetectEdges( aParameterList.exists( "feature_refinement_redetect_edges" ) ? aParameterList.get< sint >( "feature_refinement_redetect_edges" ) : -1 )
    {
        MORIS_ERROR( mFeatureQueryCheck <= 2, "Level_Set_Parameters: feature_query_check must be 0 (off), 1 (log) or 2 (error)." );
    }

    //--------------------------------------------------------------------------------------------------------------

    Level_Set_Geometry::Level_Set_Geometry(
            std::shared_ptr< Field >    aField,
            const Level_Set_Parameters& aParameters,
            Node_Manager&               aNodeManager )
            : Geometry( aParameters )
            , Design_Field( std::move( aField ), aParameters, aNodeManager )
            , mParameters( aParameters )
    {
        // Edges are only sharp if the surface is cut where the field itself is zero
        MORIS_ERROR( not mParameters.mCrispEdges or ( mParameters.mDiscretizationIndex < -1 and mField->has_exact_derived_node_values() and not this->use_multilinear_interpolation() ),
                "Level_Set_Geometry: crisp_edges needs an analytic field that is not discretized (discretization_mesh_index < -1), and "
                "excludes use_multilinear_interpolation / use_cell_order_intersection. A free shape on B-splines has no sharp edges of its "
                "own. Where it meets a geometry with crisp_edges, give both as separate geometries." );
        mParameters.mUseAnalyticIntersection = mParameters.mUseAnalyticIntersection or mParameters.mCrispEdges;

        MORIS_ERROR( not mParameters.mUseAnalyticIntersection or ( mField->has_exact_derived_node_values() and not this->use_multilinear_interpolation() ),
                "Level_Set_Geometry: use_analytic_intersection needs an analytic field (exact derived-node values) and "
                "excludes use_multilinear_interpolation / use_cell_order_intersection." );
        MORIS_ERROR( mParameters.mFeatureRefinementSamples == 0 or this->can_change_region_inside_cell(),
                "Level_Set_Geometry: feature_refinement_samples needs an analytic field (exact values at any point) without "
                "use_multilinear_interpolation; interpolated fields cannot hide features inside a Lagrange cell." );
        MORIS_ERROR( not mParameters.mFeatureQueryRefine or mParameters.mFeatureRefinementSamples > 0,
                "Level_Set_Geometry: feature_query_refine works inside the GEN feature-refinement passes; set "
                "feature_refinement_samples > 0 (and number_of_refinements, refinement_mesh_index)." );
    }

    //--------------------------------------------------------------------------------------------------------------

    const Vector< Feature_Query_Point >& Level_Set_Geometry::get_feature_query_points() const
    {
        return mParameters.mFeatureQueryPoints;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::add_feature_query_points( const Vector< Feature_Query_Point >& aPoints )
    {
        for ( const Feature_Query_Point& iPoint : aPoints )
        {
            mParameters.mFeatureQueryPoints.push_back( iPoint );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    const std::string& Level_Set_Geometry::get_feature_query_function_name() const
    {
        return mParameters.mFeatureQueryFunctionName;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Level_Set_Geometry::get_feature_query_check() const
    {
        return mParameters.mFeatureQueryPoints.size() > 0 ? mParameters.mFeatureQueryCheck : 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::get_feature_query_refine() const
    {
        return mParameters.mFeatureQueryRefine and mParameters.mFeatureQueryPoints.size() > 0;
    }

    //--------------------------------------------------------------------------------------------------------------

    sint Level_Set_Geometry::get_feature_query_expected_region( uint aPointIndex ) const
    {
        const Feature_Query_Point& tPoint = mParameters.mFeatureQueryPoints( aPointIndex );
        if ( tPoint.mPhase != 0 )
        {
            return tPoint.mPhase;
        }
        MORIS_ERROR( this->can_change_region_inside_cell(),
                "Level_Set_Geometry: query point %u has phase 0 (sign of the exact field), which needs an analytic field; "
                "give its phase (+1 / -1) explicitly.",
                aPointIndex );
        Evaluation_Purpose tPurpose( "query_expected_sign" );
        real tValue = mField->get_field_value_at_point( tPoint.mCoordinates ) - mParameters.mIsocontourThreshold;
        if ( std::abs( tValue ) <= mParameters.mIsocontourTolerance )
        {
            return 0;
        }
        return tValue < 0.0 ? -1 : 1;
    }

    //--------------------------------------------------------------------------------------------------------------

    sint Level_Set_Geometry::get_feature_query_represented_region(
            uint                    aPointIndex,
            const Matrix< DDRMat >& aCorners ) const
    {
        MORIS_ASSERT( this->can_change_region_inside_cell(),
                "Level_Set_Geometry::get_feature_query_represented_region() - only for fields evaluated exactly at any point." );

        // every evaluation of the predictor (lattice and edge roots of the cell holding the point) is tagged as such
        Evaluation_Purpose   tPurpose( "query_predictor" );
        Evaluation_Operation tOperation( "query_predictor" );
        real                 tThreshold = mParameters.mIsocontourThreshold;
        Point_Field_Function tPhi       = [ this, tThreshold ]( const Matrix< DDRMat >& aPoint ) -> real {
            return mField->get_field_value_at_point( aPoint ) - tThreshold;
        };
        return represented_region_at_point(
                tPhi,
                aCorners,
                mParameters.mIsocontourTolerance,
                mParameters.mFeatureQueryPoints( aPointIndex ).mCoordinates,
                mParameters.mUseAnalyticIntersection );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::use_analytic_intersection() const
    {
        return mParameters.mUseAnalyticIntersection;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Level_Set_Geometry::get_feature_refinement_samples() const
    {
        return mParameters.mFeatureRefinementSamples;
    }

    //--------------------------------------------------------------------------------------------------------------

    sint Level_Set_Geometry::get_feature_refinement_redetect_edges() const
    {
        return mParameters.mFeatureRefinementSamples > 0 ? mParameters.mFeatureRefinementRedetectEdges : -1;
    }

    //--------------------------------------------------------------------------------------------------------------

    Cell_Feature_Report Level_Set_Geometry::detect_cell_features(
            const Matrix< DDRMat >& aCorners,
            uint                    aLagrangeOrder,
            uint                    aSamples ) const
    {
        MORIS_ASSERT( this->can_change_region_inside_cell(),
                "Level_Set_Geometry::detect_cell_features() - only for fields evaluated exactly at any point." );

        // lattice samples of the sub-cell feature detector (a caller such as the XTK resolution check can name them)
        Evaluation_Purpose    tPurpose( "detector_lattice", false );
        Evaluation_Operation  tOperation( "feature_detector" );
        Cell_Feature_Settings tSettings;
        tSettings.mSamples        = aSamples;
        tSettings.mLagrangeOrder  = aLagrangeOrder;
        tSettings.mLipschitz      = mParameters.mFeatureRefinementLipschitz;
        tSettings.mDepthTolerance = mParameters.mFeatureRefinementDepthTolerance;

        real                 tThreshold = mParameters.mIsocontourThreshold;
        Point_Field_Function tPhi       = [ this, tThreshold ]( const Matrix< DDRMat >& aPoint ) -> real {
            return mField->get_field_value_at_point( aPoint ) - tThreshold;
        };

        return gen::detect_cell_features( tPhi, aCorners, mParameters.mIsocontourTolerance, tSettings );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::get_field_value_at_point_exact( const Matrix< DDRMat >& aCoordinates ) const
    {
        Evaluation_Purpose tPurpose( "point_exact", false );
        return mField->get_field_value_at_point( aCoordinates );
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Level_Set_Geometry::get_dfield_dadvs_at_point( const Matrix< DDRMat >& aCoordinates ) const
    {
        // Only the active face, as in get_dfield_dcoordinates_at_point. Round-off can put a vertex on an edge a little outside of two
        // faces, where the field is the distance to the edge and its own derivatives mix both faces.
        Matrix< DDRMat > tSensitivities( 1, 0 );
        mField->append_face_dfield_dadvs( mField->get_active_face( aCoordinates ), aCoordinates, 1.0, tSensitivities );
        return tSensitivities;
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< sint > Level_Set_Geometry::get_determining_adv_ids_at_point( const Matrix< DDRMat >& aCoordinates ) const
    {
        Vector< sint > tIDs;
        mField->append_face_adv_ids( mField->get_active_face( aCoordinates ), aCoordinates, tIDs );
        return tIDs;
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Level_Set_Geometry::get_dfield_dcoordinates_at_point( const Matrix< DDRMat >& aCoordinates, real aStep ) const
    {
        Evaluation_Purpose   tPurpose( "sensitivity_fd_gradient" );
        Evaluation_Operation tOperation( "sensitivity" );

        // On a sharp edge, two faces are active and a difference across the edge would mix their gradients. The gradient has to be
        // taken from the same face as the derivatives with respect to the ADVs.
        return this->get_face_gradient( mField->get_active_face( aCoordinates ), aCoordinates, aStep );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::leaves_face_of_sharp_edge(
            const Basis_Node& aPoint,
            const Basis_Node& aOtherPoint,
            real              aLength )
    {
        if ( not this->can_change_region_inside_cell() )
        {
            return false;
        }
        const Matrix< DDRMat >& tPoint      = aPoint.get_global_coordinates();
        const Matrix< DDRMat >& tOtherPoint = aOtherPoint.get_global_coordinates();
        Vector< uint >          tFaces      = this->get_surface_faces_at_point( tPoint, aLength );
        return tFaces.size() > 1 and std::any_of( tFaces.begin(), tFaces.end(), [ & ]( uint aFace ) {
            const real tChange = mField->get_face_value( aFace, tOtherPoint ) - mField->get_face_value( aFace, tPoint );
            return std::abs( tChange ) > 1e-8 * aLength * norm( this->get_face_gradient( aFace, tPoint, 1e-5 * aLength ) );
        } );
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< Matrix< DDRMat > > Level_Set_Geometry::get_surface_gradients_at_point(
            const Matrix< DDRMat >& aCoordinates,
            real                    aLength ) const
    {
        Vector< Matrix< DDRMat > > tGradients;
        for ( uint iFace : this->get_surface_faces_at_point( aCoordinates, aLength ) )
        {
            tGradients.push_back( this->get_face_gradient( iFace, aCoordinates, 1e-5 * aLength ) );
        }
        return tGradients;
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Level_Set_Geometry::get_face_gradient(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            real                    aStep ) const
    {
        uint             tNumDims = aCoordinates.numel();
        Matrix< DDRMat > tGradient( 1, tNumDims, 0.0 );
        for ( uint iDim = 0; iDim < tNumDims; ++iDim )
        {
            Matrix< DDRMat > tPlus  = aCoordinates;
            Matrix< DDRMat > tMinus = aCoordinates;
            tPlus( iDim ) += aStep;
            tMinus( iDim ) -= aStep;
            tGradient( iDim ) = ( mField->get_face_value( aFace, tPlus ) - mField->get_face_value( aFace, tMinus ) ) / ( 2.0 * aStep );
        }
        return tGradient;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_face_dfield_dadvs(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            Matrix< DDRMat >&       aSensitivities ) const
    {
        mField->append_face_dfield_dadvs( aFace, aCoordinates, 1.0, aSensitivities );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_face_adv_ids(
            uint                    aFace,
            const Matrix< DDRMat >& aCoordinates,
            Vector< sint >&         aIDs ) const
    {
        mField->append_face_adv_ids( aFace, aCoordinates, aIDs );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the cross product of two rows with three numbers.
     */
    static Matrix< DDRMat >
    get_cross_product(
            const Matrix< DDRMat >& aFirst,
            const Matrix< DDRMat >& aSecond )
    {
        return { { aFirst( 1 ) * aSecond( 2 ) - aFirst( 2 ) * aSecond( 1 ),
                aFirst( 2 ) * aSecond( 0 ) - aFirst( 0 ) * aSecond( 2 ),
                aFirst( 0 ) * aSecond( 1 ) - aFirst( 1 ) * aSecond( 0 ) } };
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< uint > Level_Set_Geometry::get_surface_faces_at_point(
            const Matrix< DDRMat >& aCoordinates,
            real                    aLength ) const
    {
        const real tIsocontour = mParameters.mIsocontourThreshold;
        const real tStep       = 1e-5 * aLength;
        const real tFarSlope   = norm( this->get_dfield_dcoordinates_at_point( aCoordinates, tStep ) );

        // Get all faces that pass through the point
        Vector< uint >             tFaces;
        Vector< Matrix< DDRMat > > tNormals;
        Vector< real >             tSlopes;
        for ( uint iFace : mField->get_active_faces( aCoordinates, 1e-4 * aLength * tFarSlope ) )
        {
            Matrix< DDRMat > tGradient = this->get_face_gradient( iFace, aCoordinates, tStep );
            const real       tSlope    = norm( tGradient );
            if ( std::abs( mField->get_face_value( iFace, aCoordinates ) - tIsocontour ) < 1e-11 * aLength * tSlope )
            {
                tFaces.push_back( iFace );
                tNormals.push_back( tGradient / tSlope );
                tSlopes.push_back( tSlope );
            }
        }
        if ( tFaces.size() < 2 )
        {
            return tFaces;
        }

        // The other faces divide each face into sectors around the point. The surface follows the face if, in the middle of one of them,
        // it is the active one on both sides of the surface.
        auto tIsFollowed = [ & ]( uint aFaceIndex, const Matrix< DDRMat >& aDirection ) {
            const uint              tFace   = tFaces( aFaceIndex );
            const Matrix< DDRMat >& tNormal = tNormals( aFaceIndex );
            Matrix< DDRMat >        tPoint  = aCoordinates + 1e-3 * aLength * aDirection;
            tPoint                          = tPoint - ( mField->get_face_value( tFace, tPoint ) - tIsocontour ) / tSlopes( aFaceIndex ) * tNormal;
            Matrix< DDRMat > tOutside       = tPoint + 1e-6 * aLength * tNormal;
            Matrix< DDRMat > tInside        = tPoint - 1e-6 * aLength * tNormal;
            return mField->get_active_face( tOutside ) == tFace and mField->get_active_face( tInside ) == tFace
               and mField->get_field_value_at_point( tOutside ) > tIsocontour and mField->get_field_value_at_point( tInside ) < tIsocontour;
        };
        Vector< uint > tSurfaceFaces;
        for ( uint iFace = 0; iFace < tFaces.size(); iFace++ )
        {
            const Matrix< DDRMat >&    tNormal = tNormals( iFace );
            Vector< Matrix< DDRMat > > tDirections;
            if ( aCoordinates.numel() == 2 )
            {
                tDirections = { { { -tNormal( 1 ), tNormal( 0 ) } }, { { tNormal( 1 ), -tNormal( 0 ) } } };
            }
            else
            {
                // Two directions in the face, and the angles from the first one to the lines where it meets other faces
                const uint       tSmallest = std::abs( tNormal( 0 ) ) < 0.6 ? 0 : 1;
                Matrix< DDRMat > tFirst    = -tNormal( tSmallest ) * tNormal;
                tFirst( tSmallest ) += 1.0;
                tFirst                     = tFirst / norm( tFirst );
                Matrix< DDRMat > tSecond   = get_cross_product( tNormal, tFirst );
                Vector< real >   tAngles;
                for ( const Matrix< DDRMat >& iOtherNormal : tNormals )
                {
                    Matrix< DDRMat > tLine = get_cross_product( tNormal, iOtherNormal );
                    if ( norm( tLine ) > 1e-6 )
                    {
                        const real tAngle = std::atan2( dot( tLine, tSecond ), dot( tLine, tFirst ) );
                        tAngles.push_back( tAngle );
                        tAngles.push_back( tAngle > 0.0 ? tAngle - M_PI : tAngle + M_PI );
                    }
                }
                std::sort( tAngles.begin(), tAngles.end() );
                tAngles.push_back( tAngles.size() > 0 ? tAngles( 0 ) + 2.0 * M_PI : 0.0 );
                for ( uint iAngle = 0; iAngle + 1 < std::max< uint >( tAngles.size(), 2 ); iAngle++ )
                {
                    const real tMiddle = tAngles.size() > 1 ? 0.5 * ( tAngles( iAngle ) + tAngles( iAngle + 1 ) ) : 0.0;
                    tDirections.push_back( std::cos( tMiddle ) * tFirst + std::sin( tMiddle ) * tSecond );
                }
            }
            if ( std::any_of( tDirections.begin(), tDirections.end(), [ & ]( const Matrix< DDRMat >& aDirection ) {
                     return tIsFollowed( iFace, aDirection );
                 } ) )
            {
                tSurfaceFaces.push_back( tFaces( iFace ) );
            }
        }
        return tSurfaceFaces;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::get_slope_along_edge(
            const Basis_Node& aNode,
            const Basis_Node& aOtherEnd )
    {
        Matrix< DDRMat > tEdge   = aOtherEnd.get_global_coordinates() - aNode.get_global_coordinates();
        real             tLength = norm( tEdge );
        real             tSlope  = ( this->get_field_value( aOtherEnd.get_index(), aOtherEnd.get_global_coordinates() ) - this->get_field_value( aNode.get_index(), aNode.get_global_coordinates() ) ) / tLength;
        if ( mField->has_exact_derived_node_values() )
        {
            real tFaceSlope = dot( this->get_dfield_dcoordinates_at_point( aNode.get_global_coordinates(), 1e-6 * tLength ), tEdge ) / tLength;
            return tFaceSlope / tSlope > 0.1 ? std::min( std::abs( tSlope ), std::abs( tFaceSlope ) ) : 0.0;
        }
        return std::abs( tSlope );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::set_node_manager( Node_Manager& aNodeManager )
    {
        mNodeManager = &aNodeManager;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::start_field_evaluation_log( uint aGeometryIndex )
    {
        if ( mParameters.mLogFieldEvaluations.empty() )
        {
            return;
        }
        if ( not mField->supports_evaluation_log() )
        {
            MORIS_LOG_WARNING(
                    "log_field_evaluations on %s: the field is not analytic (only analytic fields record their "
                    "evaluations); nothing is logged.",
                    this->get_name().c_str() );
            return;
        }
        mField->set_evaluation_log( std::make_shared< Field_Evaluation_Log >(
                mParameters.mLogFieldEvaluations,
                mParameters.mLogFieldEvaluationsBox,
                aGeometryIndex,
                this->get_name() ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Level_Set_Geometry::get_isocontour_threshold() const
    {
        return mParameters.mIsocontourThreshold;
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::depends_on_advs() const
    {
        return mField->has_advs();
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Level_Set_Geometry::get_geometric_region(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aNodeCoordinates )
    {
        Evaluation_Operation tOperation( "region", false );
        // If it's a background node, can get geometric region from field value
        if ( mNodeManager->is_background_node( aNodeIndex ) )
        {
            return this->determine_geometric_region( this->get_field_value( aNodeIndex, aNodeCoordinates ) );
        }
        else
        {
            // Get derived node
            const Node_Manager& tNodeManager = *mNodeManager;
            const Derived_Node& tDerivedNode = tNodeManager.get_derived_node( aNodeIndex );

            // If derived node knows it is on this interface, can return interface
            if ( tDerivedNode.is_on_interface( *this ) )
            {
                return Geometric_Region::INTERFACE;
            }
            else
            {
                // Get locators
                const Vector< Basis_Node >& tLocators = tDerivedNode.get_locator_nodes();

                // With 2 locators the region can follow from the locators' regions (MB-040). The node hierarchy cuts
                // edges by the field values, so the region must agree with the value where this geometry is still to be
                // cut, and with the locators where this geometry's cut is already final:
                // - if this geometry was decomposed before the geometry whose intersection created the node, its cells are
                //   final and lie on one side of this interface: use the locators;
                // - otherwise use the value. An exact (analytic) or multilinear field can have the other sign than the
                //   locators, and an interpolated field can be zero up to rounding where two geometries share a surface;
                // - a node that no geometry created, such as a midside node, lies between its locators if the field is
                //   interpolated.
                bool tValueInterpolatesLocators = not this->use_multilinear_interpolation() and mField->interpolates_derived_node_values();

                bool                     tDecomposedBeforeNode = false;
                const Intersection_Node* tIntersectionNode     = dynamic_cast< const Intersection_Node* >( &tDerivedNode );
                if ( tIntersectionNode != nullptr )
                {
                    tDecomposedBeforeNode = this->get_decomposition_index() < tIntersectionNode->get_interface_decomposition_index();
                }

                if ( tLocators.size() == 2 and ( tDecomposedBeforeNode or ( tIntersectionNode == nullptr and tValueInterpolatesLocators ) ) )
                {
                    Geometric_Region tFirstRegion  = this->get_geometric_region( tLocators( 0 ).get_index(), tLocators( 0 ).get_global_coordinates() );
                    Geometric_Region tSecondRegion = this->get_geometric_region( tLocators( 1 ).get_index(), tLocators( 1 ).get_global_coordinates() );

                    if ( tFirstRegion == Geometric_Region::INTERFACE )
                    {
                        // Take geometric region of second node
                        return tSecondRegion;
                    }
                    else if ( tSecondRegion == Geometric_Region::INTERFACE )
                    {
                        // Take geometric region of first node
                        return tFirstRegion;
                    }
                    else if ( tDecomposedBeforeNode and tFirstRegion == tSecondRegion )
                    {
                        // Both locators on the same side of a final cut: the node is on that side as well
                        return tFirstRegion;
                    }
                    else
                    {
                        // Resort to field value
                        return this->determine_geometric_region( this->get_field_value( aNodeIndex, aNodeCoordinates ) );
                    }
                }
                else
                {
                    // Must use field value for more than 2 locators
                    return this->determine_geometric_region( this->get_field_value( aNodeIndex, aNodeCoordinates ) );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::can_change_region_inside_cell() const
    {
        return not this->use_multilinear_interpolation() and mField->has_exact_derived_node_values();
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::can_change_region_at_derived_nodes() const
    {
        return not this->use_multilinear_interpolation() and not mField->interpolates_derived_node_values();
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Level_Set_Geometry::get_geometric_region_at_point( const Matrix< DDRMat >& aCoordinates )
    {
        MORIS_ASSERT( this->can_change_region_inside_cell(),
                "Level_Set_Geometry::get_geometric_region_at_point() - only for fields evaluated exactly at derived nodes." );
        Evaluation_Purpose   tPurpose( "region_at_point", false );
        Evaluation_Operation tOperation( "region_at_point", false );
        return this->determine_geometric_region( mField->get_field_value_at_point( aCoordinates ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    Intersection_Node* Level_Set_Geometry::create_intersection_node(
            uint                              aNodeIndex,
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&                aFirstParentNode,
            const Parent_Node&                aSecondParentNode,
            mtk::Geometry_Type                aBackgroundGeometryType,
            mtk::Interpolation_Order          aBackgroundInterpolationOrder )
    {
        if ( mParameters.mUseAnalyticIntersection )
        {
            // Create intersection node on the analytic field itself
            return new Intersection_Node_Analytic(
                    aNodeIndex,
                    aBackgroundNodes,
                    aFirstParentNode,
                    aSecondParentNode,
                    aBackgroundGeometryType,
                    aBackgroundInterpolationOrder,
                    *this );
        }
        else if ( this->use_multilinear_interpolation() )
        {
            // Create multilinear intersection node
            return new Intersection_Node_Bilinear(
                    aNodeIndex,
                    aBackgroundNodes,
                    aFirstParentNode,
                    aSecondParentNode,
                    aBackgroundGeometryType,
                    aBackgroundInterpolationOrder,
                    *this );
        }
        else
        {
            // Create linear intersection node
            return new Intersection_Node_Linear(
                    aNodeIndex,
                    aBackgroundNodes,
                    aFirstParentNode,
                    aSecondParentNode,
                    aBackgroundGeometryType,
                    aBackgroundInterpolationOrder,
                    *this );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::compute_intersection_local_coordinate(
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&                aFirstParentNode,
            const Parent_Node&                aSecondParentNode )
    {
        if ( mParameters.mUseAnalyticIntersection )
        {
            return this->compute_intersection_local_coordinate_analytic( aFirstParentNode, aSecondParentNode );
        }
        else if ( this->use_cell_order_intersection() )
        {
            return this->compute_intersection_local_coordinate_cell_order( aBackgroundNodes, aFirstParentNode, aSecondParentNode );
        }
        else if ( this->use_multilinear_interpolation() )
        {
            Evaluation_Operation tOperation( "multilinear_root" );
            // get isocontour threshold from geometry
            real tIsocontourThreshold = this->get_isocontour_threshold();

            // spatial dimension
            uint tNumDims = aFirstParentNode.get_global_coordinates().length();

            // number of nodes to be used for interpolation
            uint tNumBases = 0;

            // build interpolator
            mtk::Interpolation_Function_Factory tFactory;
            mtk::Interpolation_Function_Base*   tInterpolation;

            // create interpolation function based on spatial dimension of problem
            switch ( tNumDims )
            {
                case 2:
                {
                    tInterpolation = tFactory.create_interpolation_function(
                            mtk::Geometry_Type::QUAD,
                            mtk::Interpolation_Type::LAGRANGE,
                            mtk::Interpolation_Order::LINEAR );

                    tNumBases = 4;
                    break;
                }
                case 3:
                {
                    tInterpolation = tFactory.create_interpolation_function(
                            mtk::Geometry_Type::HEX,
                            mtk::Interpolation_Type::LAGRANGE,
                            mtk::Interpolation_Order::LINEAR );

                    tNumBases = 8;
                    break;
                }
                default:
                {
                    MORIS_ERROR( false,
                            "Intersection_Node_Bilinear::compute_intersection - Interpolation type not implemented." );
                }
            }

            // allocate matrix for level set values at background cell nodes
            Matrix< DDRMat > tPhiBCNodes( tNumBases, 1 );

            // get level set values of corner nodes
            for ( uint iBackgroundNode = 0; iBackgroundNode < tNumBases; ++iBackgroundNode )
            {
                tPhiBCNodes( iBackgroundNode ) = this->get_field_value(
                        aBackgroundNodes( iBackgroundNode )->get_index(),
                        aBackgroundNodes( iBackgroundNode )->get_global_coordinates() );
            }

            // Scale element level set field such that norm equals 1.0. If every corner value is zero, the multilinear
            // field vanishes on the whole cell (all corners on a zero isocontour, e.g. an order-2 field whose nonzero
            // values sit only at mid-side and interior nodes): 1/0 would turn every scaled value into NaN (MB-020), so
            // leave the values unscaled; the checks below then classify the edge (no sign change / coincident parents).
            real tPhiNorm    = norm( tPhiBCNodes );
            real tPhiScaling = tPhiNorm > MORIS_REAL_MIN ? 1.0 / tPhiNorm : 1.0;
            tPhiBCNodes      = tPhiScaling * tPhiBCNodes;
            tIsocontourThreshold *= tPhiScaling;

            // Get scaled parent level set values
            real tFirstParentPhi  = tPhiScaling * this->get_field_value( aFirstParentNode.get_index(), aFirstParentNode.get_global_coordinates() );
            real tSecondParentPhi = tPhiScaling * this->get_field_value( aSecondParentNode.get_index(), aSecondParentNode.get_global_coordinates() );

            // check that line is intersected
            if ( ( tFirstParentPhi - tIsocontourThreshold ) * ( tSecondParentPhi - tIsocontourThreshold ) > 0 )
            {
                delete tInterpolation;

                return MORIS_REAL_MAX;
            }

            // check that difference between first and second parent is not smaller than MORIS_REAL_EPS
            if ( std::abs( tFirstParentPhi - tSecondParentPhi ) < MORIS_REAL_EPS )
            {
                delete tInterpolation;

                // return that intersection node is at center of edge
                return 0.0;
            }

            // set Newton parameters
            const uint tNewMaxIter  = 20;    // maximum number of iterations in Newton
            const uint tCurvMaxIter = 10;    // maximum number of iterations using curvature information

            const real tNewRelax  = 1.0;      // relaxation factor for solution update
            const real tNewRelEps = 1e-8;     // required relative residual drop
            const real tNewAbsEps = 1e-12;    // required absolute residual drop
            const real tCurvMin   = 1e-8;     // threshold for curvature magnitude above which curvature is used

            // allocate matrices used within Newton loop
            Matrix< DDRMat > tCellCoordinate( tNumDims, 1 );
            Matrix< DDRMat > tBasis;
            Matrix< DDRMat > tDBasisDxi;
            Matrix< DDRMat > tDBasisDxi2;
            Matrix< DDRMat > tD2PhiDxi2;

            // vector from first to second parent in parametric coordinates
            Matrix< DDRMat > tSecondToFirstParent = aSecondParentNode.get_parametric_coordinates() - aFirstParentNode.get_parametric_coordinates();

            // initialized reference residual
            real tReferenceResidual = 0.0;
            real tResidual          = 0.0;

            // compute initial guess: location of intersection point along edge in edge CS
            real tEdgeCoordinate = ( 2.0 * tIsocontourThreshold - tFirstParentPhi - tSecondParentPhi )
                                 / ( tSecondParentPhi - tFirstParentPhi );
            Matrix< DDRMat > tInitialGuess = { { std::min( 1.0, std::max( tEdgeCoordinate, -1.0 ) ), -1.0, 1.0 } };

            // loop over initial guess trials
            for ( uint iGuess = 0; iGuess < tInitialGuess.numel(); iGuess++ )
            {
                // set initial guess
                tEdgeCoordinate = tInitialGuess( iGuess );

                // perform iterations
                for ( uint iNew = 0; iNew < tNewMaxIter; ++iNew )
                {
                    // compute local coordinate in background cell CS
                    tCellCoordinate = 0.5 * ( 1.0 - tEdgeCoordinate ) * aFirstParentNode.get_parametric_coordinates()
                                    + 0.5 * ( 1.0 + tEdgeCoordinate ) * aSecondParentNode.get_parametric_coordinates();

                    // compute basis function
                    tInterpolation->eval_N( tCellCoordinate, tBasis );

                    // compute residual
                    tResidual = dot( tBasis, tPhiBCNodes ) - tIsocontourThreshold;

                    // check convergence against absolute residual
                    if ( std::abs( tResidual ) < tNewAbsEps )
                    {
                        delete tInterpolation;

                        return tEdgeCoordinate;
                    }

                    // store reference residual
                    if ( iNew == 0 )
                    {
                        tReferenceResidual = std::abs( tResidual );
                    }

                    // check convergence against relative residual
                    if ( std::abs( tResidual ) < tNewRelEps * tReferenceResidual )
                    {
                        delete tInterpolation;

                        return tEdgeCoordinate;
                    }

                    // compute Jacobian
                    tInterpolation->eval_dNdXi( tCellCoordinate, tDBasisDxi );

                    // compute first order gradient of residual with respect to edge coordinate
                    real tGradRes = 0.5 * dot( tSecondToFirstParent, tDBasisDxi * tPhiBCNodes );

                    // initialize solution increment
                    real tSolIncrement;

                    // initialize curvature variable
                    real tSqrt2   = -1.0;
                    real tCurvRes = 0.0;

                    // compute second order derivatives
                    if ( iNew < tCurvMaxIter )
                    {
                        // compute Hessian
                        tInterpolation->eval_d2NdXi2( tCellCoordinate, tDBasisDxi2 );

                        tD2PhiDxi2 = tDBasisDxi2 * tPhiBCNodes;

                        // compute second order derivative of residual with respect to edge coordinate
                        if ( tNumDims == 2 )
                        {
                            tCurvRes =                                                                                   //
                                    0.125 * tD2PhiDxi2( 0 ) * tSecondToFirstParent( 0 ) * tSecondToFirstParent( 0 ) +    //
                                    0.125 * tD2PhiDxi2( 1 ) * tSecondToFirstParent( 1 ) * tSecondToFirstParent( 1 ) +    //
                                    0.250 * tD2PhiDxi2( 2 ) * tSecondToFirstParent( 0 ) * tSecondToFirstParent( 1 );
                        }
                        else
                        {
                            tCurvRes =                                                                                   //
                                    0.125 * tD2PhiDxi2( 0 ) * tSecondToFirstParent( 0 ) * tSecondToFirstParent( 0 ) +    //
                                    0.125 * tD2PhiDxi2( 1 ) * tSecondToFirstParent( 1 ) * tSecondToFirstParent( 1 ) +    //
                                    0.125 * tD2PhiDxi2( 2 ) * tSecondToFirstParent( 2 ) * tSecondToFirstParent( 2 ) +    //
                                    0.250 * tD2PhiDxi2( 3 ) * tSecondToFirstParent( 1 ) * tSecondToFirstParent( 2 ) +    //
                                    0.250 * tD2PhiDxi2( 4 ) * tSecondToFirstParent( 0 ) * tSecondToFirstParent( 2 ) +    //
                                    0.250 * tD2PhiDxi2( 5 ) * tSecondToFirstParent( 0 ) * tSecondToFirstParent( 1 );
                        }

                        // compute square of sqrt term in root finding formula for quadratic equations
                        tSqrt2 = tGradRes * tGradRes - 4.0 * tCurvRes * tResidual;
                    }

                    // update solution depending on curvature
                    if ( iNew < tCurvMaxIter && std::abs( tCurvRes ) > tCurvMin && tSqrt2 >= 0.0 )
                    {
                        // add roots of quadratic function to current edge coordinate
                        real tSqrt = std::sqrt( tSqrt2 );

                        real tRootMin = ( -1.0 * tGradRes - tSqrt ) / ( 2.0 * tCurvRes );
                        real tRootMax = ( -1.0 * tGradRes + tSqrt ) / ( 2.0 * tCurvRes );

                        // check with root is in [-1,1] interval
                        bool tRootMinIsValid = std::abs( tEdgeCoordinate + tRootMin ) <= 1.0;
                        bool tRootMaxIsValid = std::abs( tEdgeCoordinate + tRootMax ) <= 1.0;

                        // compute increment
                        if ( tRootMinIsValid && tRootMaxIsValid )
                        {
                            tSolIncrement = std::abs( tRootMin ) < std::abs( tRootMax ) ? tRootMin : tRootMax;
                        }
                        else if ( tRootMinIsValid )
                        {
                            tSolIncrement = tRootMin;
                        }
                        else if ( tRootMaxIsValid )
                        {
                            tSolIncrement = tRootMax;
                        }
                        else
                        {
                            tSolIncrement = -1.0 * tResidual / ( tGradRes + MORIS_REAL_EPS );
                        }
                    }
                    else
                    {
                        // compute increment
                        tSolIncrement = -1.0 * tResidual / ( tGradRes + MORIS_REAL_EPS );
                    }

                    // update solution
                    tEdgeCoordinate += tNewRelax * tSolIncrement;

                    // trim solution
                    tEdgeCoordinate = std::min( 1.0, std::max( tEdgeCoordinate, -1.0 ) );
                }
            }

            // print debug information
            // for ( uint in = 0; in < tNumBases; ++in )
            // {
            //     std::string tStrg = "Anchestor_Node_" + std::to_string( aAncestorNodeIndices( in ) );
            //     print( aAncestorNodeCoordinates( in ), tStrg );
            // }

            // print( tPhiBCNodes, "tPhiBCNodes" );

            // fprintf( stderr, "tFirstParentPhi =%e   tSecondParentPhi = %e\n", tFirstParentPhi, tSecondParentPhi );

            // print( aFirstParentNodeLocalCoordinates, "aFirstParentNodeLocalCoordinates" );
            // print( aSecondParentNodeLocalCoordinates, "aSecondParentNodeLocalCoordinates" );

            MORIS_ERROR( false,
                    "Intersection_Node_Bilinear::compute_intersection - Newton did not converge: %s %e %s %e %s %e",
                    "Reference residual",
                    tReferenceResidual,
                    "Current residual",
                    std::abs( tResidual ),
                    "Edge coordinate",
                    tEdgeCoordinate );

            delete tInterpolation;

            return tEdgeCoordinate;
        }
        else
        {
            return this->compute_intersection_local_coordinate_linear( aFirstParentNode, aSecondParentNode );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::compute_intersection_local_coordinate_linear(
            const Parent_Node& aFirstParentNode,
            const Parent_Node& aSecondParentNode )
    {
        Evaluation_Operation tOperation( "linear_crossing" );
        // Interface geometry values
        Matrix< DDRMat > tInterfaceGeometryValues = { { this->get_field_value( aFirstParentNode.get_index(), aFirstParentNode.get_global_coordinates() ) },
            { this->get_field_value( aSecondParentNode.get_index(), aSecondParentNode.get_global_coordinates() ) } };

        // Get isocontour threshold
        real tIsocontourThreshold = this->get_isocontour_threshold();

        // Interpolate
        Matrix< DDRMat > tLocalCoordinates = Interpolation::linear_interpolation_value( tInterfaceGeometryValues, tIsocontourThreshold );

        return tLocalCoordinates( 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::compute_intersection_local_coordinate_analytic(
            const Parent_Node& aFirstParentNode,
            const Parent_Node& aSecondParentNode )
    {
        Evaluation_Operation    tOperation( "analytic_root" );
        const Matrix< DDRMat >& tFirstX    = aFirstParentNode.get_global_coordinates();
        const Matrix< DDRMat >& tSecondX   = aSecondParentNode.get_global_coordinates();
        real                    tThreshold = this->get_isocontour_threshold();

        // residuals at the parents (exact analytic values, as used for the geometric regions)
        real tFirstResidual  = this->get_field_value( aFirstParentNode.get_index(), tFirstX ) - tThreshold;
        real tSecondResidual = this->get_field_value( aSecondParentNode.get_index(), tSecondX ) - tThreshold;

        // reset the fallback flag; Intersection_Node_Analytic reads it right after its local coordinate is computed
        mLastAnalyticIntersectionFellBack = false;

        // no strict sign change (an end on the isocontour, or no crossing): the linear path decides, so the result is
        // the one without the key (-1 / +1 for an end on the isocontour, outside [-1, 1] for no crossing)
        if ( not( tFirstResidual * tSecondResidual < 0.0 ) )
        {
            return this->compute_intersection_local_coordinate_linear( aFirstParentNode, aSecondParentNode );
        }

        mNumAnalyticIntersections++;

        // Illinois (modified regula falsi) on the sign-change bracket [-1, 1] in the edge coordinate xi,
        // x( xi ) = 0.5 ( 1 - xi ) x_1 + 0.5 ( 1 + xi ) x_2; the iterate stays inside the bracket (bisection otherwise)
        real tLower         = -1.0;
        real tUpper         = 1.0;
        real tLowerResidual = tFirstResidual;
        real tUpperResidual = tSecondResidual;
        int  tLastSide      = 0;
        real tXi            = ( tFirstResidual + tSecondResidual ) / ( tFirstResidual - tSecondResidual );
        if ( not( tXi > tLower and tXi < tUpper ) )
        {
            tXi = 0.0;
        }

        Evaluation_Purpose tPurpose( "root_iterate" );
        const uint tMaxIterations     = mParameters.mAnalyticIntersectionMaxIterations;    // default 200; bisection alone reaches the bracket tolerance in 45 steps
        const real tResidualTolerance = 1e-14;    // on the field value
        const real tBracketTolerance  = 1e-13;    // on the edge coordinate

        for ( uint iIteration = 0; iIteration < tMaxIterations; ++iIteration )
        {
            Matrix< DDRMat > tX        = 0.5 * ( 1.0 - tXi ) * tFirstX + 0.5 * ( 1.0 + tXi ) * tSecondX;
            real             tResidual = mField->get_field_value_at_point( tX ) - tThreshold;

            // a field that is not finite inside the edge cannot be bracketed: use the linear crossing
            if ( not std::isfinite( tResidual ) )
            {
                return this->fall_back_to_linear_intersection( aFirstParentNode, aSecondParentNode, "non-finite field value inside the edge" );
            }

            if ( std::abs( tResidual ) < tResidualTolerance or tUpper - tLower < tBracketTolerance )
            {
                return tXi;
            }

            if ( ( tResidual > 0.0 ) == ( tUpperResidual > 0.0 ) )
            {
                // upper end replaced; the lower end is kept, halve its residual if it was kept last time as well
                tUpper         = tXi;
                tUpperResidual = tResidual;
                if ( tLastSide == -1 )
                {
                    tLowerResidual *= 0.5;
                }
                tLastSide = -1;
            }
            else
            {
                // lower end replaced
                tLower         = tXi;
                tLowerResidual = tResidual;
                if ( tLastSide == 1 )
                {
                    tUpperResidual *= 0.5;
                }
                tLastSide = 1;
            }

            // Bisection after 50 steps: regula falsi needs too many where the field is almost flat on one side of the root
            tXi = ( tLower * tUpperResidual - tUpper * tLowerResidual ) / ( tUpperResidual - tLowerResidual );
            if ( iIteration >= 50 or not( tXi > tLower and tXi < tUpper ) )
            {
                tXi = 0.5 * ( tLower + tUpper );
            }
        }

        // not converged within the iteration limit: use the linear crossing
        return this->fall_back_to_linear_intersection( aFirstParentNode, aSecondParentNode, "root not converged within the iteration limit" );
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::fall_back_to_linear_intersection(
            const Parent_Node& aFirstParentNode,
            const Parent_Node& aSecondParentNode,
            const char*        aReason )
    {
        mNumAnalyticIntersectionFallbacks++;
        mLastAnalyticIntersectionFellBack = true;

        // warn for the first few, then count only (the count is returned by get_number_of_analytic_intersection_fallbacks)
        const uint tMaxWarnings = 10;
        if ( mNumAnalyticIntersectionFallbacks <= tMaxWarnings )
        {
            MORIS_LOG_WARNING( "use_analytic_intersection on %s: %s, edge %s - %s uses the linear crossing (fallback %u of %u analytic intersections)%s",
                    this->get_name().c_str(),
                    aReason,
                    ios::stringify_log( aFirstParentNode.get_global_coordinates() ).c_str(),
                    ios::stringify_log( aSecondParentNode.get_global_coordinates() ).c_str(),
                    mNumAnalyticIntersectionFallbacks,
                    mNumAnalyticIntersections,
                    mNumAnalyticIntersectionFallbacks == tMaxWarnings ? "; further fallbacks are counted without a warning" : "" );
        }

        return this->compute_intersection_local_coordinate_linear( aFirstParentNode, aSecondParentNode );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::last_analytic_intersection_fell_back() const
    {
        return mLastAnalyticIntersectionFellBack;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Level_Set_Geometry::get_number_of_analytic_intersections() const
    {
        return mNumAnalyticIntersections;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Level_Set_Geometry::get_number_of_analytic_intersection_fallbacks() const
    {
        return mNumAnalyticIntersectionFallbacks;
    }

    //--------------------------------------------------------------------------------------------------------------
    real Level_Set_Geometry::compute_intersection_local_coordinate_cell_order(
            const Vector< Background_Node* >& aBackgroundNodes,
            const Parent_Node&                aFirstParentNode,
            const Parent_Node&                aSecondParentNode )
    {
        Evaluation_Operation tOperation( "cell_order_root" );
        MORIS_ERROR( not Derived_Node::get_override_linear_interpolation(),
                "Level_Set_Geometry: use_cell_order_intersection needs derived nodes with the cell's own-order basis, but "
                "another geometry forces linear interpolation (use_multilinear_interpolation without cell order)." );

        // spatial dimension and number of background cell nodes
        uint tNumDims  = aFirstParentNode.get_global_coordinates().length();
        uint tNumBases = aBackgroundNodes.size();

        // interpolation function of the background cell (QUAD4/9/16, HEX8/27/64)
        mtk::Interpolation_Function_Base* tInterpolation = Intersection_Node_Bilinear::create_cell_interpolation( tNumDims, tNumBases );

        // level set values at all background cell nodes
        Matrix< DDRMat > tPhiCellNodes( tNumBases, 1 );
        for ( uint iNode = 0; iNode < tNumBases; ++iNode )
        {
            tPhiCellNodes( iNode ) = this->get_field_value(
                    aBackgroundNodes( iNode )->get_index(),
                    aBackgroundNodes( iNode )->get_global_coordinates() );
        }

        // scale so that the nodal values have unit norm (guard an all-zero cell, cf. MB-020)
        real tPhiNorm             = norm( tPhiCellNodes );
        real tPhiScaling          = tPhiNorm > MORIS_REAL_MIN ? 1.0 / tPhiNorm : 1.0;
        tPhiCellNodes             = tPhiScaling * tPhiCellNodes;
        real tIsocontourThreshold = tPhiScaling * this->get_isocontour_threshold();

        // residuals at the parents: the parents are cell nodes or derived nodes of this cell, whose values are the
        // same cell interpolant, so these bracket the root of the residual below
        real tFirstResidual  = tPhiScaling * this->get_field_value( aFirstParentNode.get_index(), aFirstParentNode.get_global_coordinates() ) - tIsocontourThreshold;
        real tSecondResidual = tPhiScaling * this->get_field_value( aSecondParentNode.get_index(), aSecondParentNode.get_global_coordinates() ) - tIsocontourThreshold;

        // edge not intersected
        if ( tFirstResidual * tSecondResidual > 0.0 )
        {
            delete tInterpolation;
            return MORIS_REAL_MAX;
        }

        // parents with (numerically) equal values: intersection at the edge center, as in the multilinear path
        if ( std::abs( tFirstResidual - tSecondResidual ) < MORIS_REAL_EPS )
        {
            delete tInterpolation;
            return 0.0;
        }

        // parent on the isocontour
        if ( tFirstResidual == 0.0 )
        {
            delete tInterpolation;
            return -1.0;
        }
        if ( tSecondResidual == 0.0 )
        {
            delete tInterpolation;
            return 1.0;
        }

        // vector from first to second parent in parametric coordinates of the background cell
        const Matrix< DDRMat >& tFirstParentXi  = aFirstParentNode.get_parametric_coordinates();
        const Matrix< DDRMat >& tSecondParentXi = aSecondParentNode.get_parametric_coordinates();
        Matrix< DDRMat >        tParentVector   = tSecondParentXi - tFirstParentXi;

        // sign-change bracket in the edge coordinate
        real tLowerCoordinate = -1.0;
        real tUpperCoordinate = 1.0;
        real tLowerResidual   = tFirstResidual;

        // initial guess: linear interpolation of the parent values
        real tEdgeCoordinate = ( tFirstResidual + tSecondResidual ) / ( tFirstResidual - tSecondResidual );
        tEdgeCoordinate      = std::min( 1.0 - MORIS_REAL_EPS, std::max( tEdgeCoordinate, -1.0 + MORIS_REAL_EPS ) );

        const uint tMaxIterations     = 100;      // bisection alone halves the bracket 100 times
        const real tResidualTolerance = 1e-13;    // on the unit-norm scaled field
        const real tBracketTolerance  = 1e-14;    // on the edge coordinate

        Matrix< DDRMat > tCellCoordinate( 1, tNumDims );
        Matrix< DDRMat > tBasis;
        Matrix< DDRMat > tDBasisDxi;

        for ( uint iIteration = 0; iIteration < tMaxIterations; ++iIteration )
        {
            // residual at the current edge coordinate
            tCellCoordinate = 0.5 * ( 1.0 - tEdgeCoordinate ) * tFirstParentXi + 0.5 * ( 1.0 + tEdgeCoordinate ) * tSecondParentXi;
            tInterpolation->eval_N( tCellCoordinate, tBasis );
            real tResidual = dot( tBasis, tPhiCellNodes ) - tIsocontourThreshold;

            if ( std::abs( tResidual ) < tResidualTolerance )
            {
                break;
            }

            // shrink the bracket
            if ( ( tResidual < 0.0 ) == ( tLowerResidual < 0.0 ) )
            {
                tLowerCoordinate = tEdgeCoordinate;
                tLowerResidual   = tResidual;
            }
            else
            {
                tUpperCoordinate = tEdgeCoordinate;
            }

            if ( tUpperCoordinate - tLowerCoordinate < tBracketTolerance )
            {
                break;
            }

            // Newton step on d(residual)/d(edge coordinate), bisection if it leaves the bracket
            tInterpolation->eval_dNdXi( tCellCoordinate, tDBasisDxi );
            Matrix< DDRMat > tGradient = 0.5 * tParentVector * tDBasisDxi * tPhiCellNodes;

            real tNewCoordinate = 0.5 * ( tLowerCoordinate + tUpperCoordinate );
            if ( std::abs( tGradient( 0 ) ) > MORIS_REAL_MIN )
            {
                real tNewtonCoordinate = tEdgeCoordinate - tResidual / tGradient( 0 );
                if ( tNewtonCoordinate > tLowerCoordinate and tNewtonCoordinate < tUpperCoordinate )
                {
                    tNewCoordinate = tNewtonCoordinate;
                }
            }
            tEdgeCoordinate = tNewCoordinate;
        }

        delete tInterpolation;

        return tEdgeCoordinate;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::get_dfield_dcoordinates(
            const Basis_Node& aParentNode,
            Matrix< DDRMat >& aSensitivities ) const
    {
        if ( this->use_multilinear_interpolation() )
        {
            // TODO
            MORIS_ERROR( false, "Multilinear interpolation was detected for an intersection on another intersection. This needs to be implemented." );
        }
        else
        {
            Evaluation_Operation tOperation( "sensitivity" );
            aSensitivities.fill( 0.0 );
            for ( const auto& [ iField, iWeight ] : this->get_contributing_fields( aParentNode ) )
            {
                if ( iField->has_exact_derived_node_values() )
                {
                    // Central differences, with a step relative to the edge on which the node was created
                    const Vector< Basis_Node >& tLocators = aParentNode.get_locator_nodes();
                    real                        tStep     = 1.0e-6 * norm( tLocators( 1 ).get_global_coordinates() - tLocators( 0 ).get_global_coordinates() );
                    for ( uint iDimension = 0; iDimension < aSensitivities.numel(); iDimension++ )
                    {
                        Matrix< DDRMat > tPlus  = aParentNode.get_global_coordinates();
                        Matrix< DDRMat > tMinus = aParentNode.get_global_coordinates();
                        tPlus( iDimension ) += tStep;
                        tMinus( iDimension ) -= tStep;
                        aSensitivities( iDimension ) += iWeight * ( iField->get_field_value_at_point( tPlus ) - iField->get_field_value_at_point( tMinus ) ) / ( 2.0 * tStep );
                    }
                }
                else
                {
                    aSensitivities += iWeight * this->get_interpolated_dfield_dcoordinates( *iField, aParentNode );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::pair< Field*, real > > Level_Set_Geometry::get_contributing_fields( const Basis_Node& aNode ) const
    {
        const Node_Manager&                 tNodeManager = *mNodeManager;
        Vector< std::pair< Field*, real > > tContributions;
        mField->append_contributing_fields( tNodeManager.get_derived_node( aNode.get_index() ), tNodeManager, 1.0, tContributions );
        return tContributions;
    }

    //--------------------------------------------------------------------------------------------------------------

    Matrix< DDRMat > Level_Set_Geometry::get_interpolated_dfield_dcoordinates(
            Field&            aField,
            const Basis_Node& aNode ) const
    {
        Evaluation_Operation tOperation( "sensitivity" );

        // Get values at the locators
        const Node_Manager&         tNodeManager = *mNodeManager;
        const Vector< Basis_Node >& tLocators    = aNode.get_locator_nodes();
        real                        tValues[ 2 ];
        for ( uint iLocator = 0; iLocator < 2; iLocator++ )
        {
            uint tIndex         = tLocators( iLocator ).get_index();
            tValues[ iLocator ] = tNodeManager.is_background_node( tIndex )
                                        ? aField.get_field_value( tIndex, tLocators( iLocator ).get_global_coordinates() )
                                        : aField.get_field_value( tNodeManager.get_derived_node( tIndex ), tNodeManager );
        }

        // The value only changes along the line between the locators
        Matrix< DDRMat > tParentVector = tLocators( 1 ).get_global_coordinates() - tLocators( 0 ).get_global_coordinates();
        return ( tValues[ 1 ] - tValues[ 0 ] ) / ( dot( tParentVector, tParentVector ) + MORIS_REAL_EPS ) * tParentVector;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_locator_dcoordinate_dadv(
            const Basis_Node&       aParentNode,
            Matrix< DDRMat >&       aCoordinateSensitivities,
            const Matrix< DDRMat >& aSensitivityFactor ) const
    {
        if ( aParentNode.depends_on_advs() )
        {
            for ( const auto& [ iField, iWeight ] : this->get_contributing_fields( aParentNode ) )
            {
                if ( not iField->has_exact_derived_node_values() )
                {
                    this->append_locator_dcoordinate_dadv( *iField, aParentNode, aCoordinateSensitivities, iWeight * aSensitivityFactor );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_locator_dcoordinate_dadv(
            Field&                  aField,
            const Basis_Node&       aNode,
            Matrix< DDRMat >&       aCoordinateSensitivities,
            const Matrix< DDRMat >& aSensitivityFactor ) const
    {
        // The value phi = sum_i N_i phi_i follows the node with its gradient g along the edge. If locator i moves by dx_i, then
        // the node is at a different place on the edge, which adds -N_i g dx_i. The value phi_i at a locator which is a derived
        // node itself follows with its own gradient g_i, which adds N_i g_i dx_i, and with its own locators.
        Matrix< DDRMat > tGradient = this->get_interpolated_dfield_dcoordinates( aField, aNode );
        for ( const Basis_Node& iLocator : aNode.get_locator_nodes() )
        {
            if ( iLocator.depends_on_advs() )
            {
                Matrix< DDRMat > tFactor          = iLocator.get_basis() * aSensitivityFactor;
                Matrix< DDRMat > tLocatorGradient = this->get_interpolated_dfield_dcoordinates( aField, iLocator );
                iLocator.append_dcoordinate_dadv( aCoordinateSensitivities, tFactor * ( tLocatorGradient - tGradient ) );
                this->append_locator_dcoordinate_dadv( aField, iLocator, aCoordinateSensitivities, tFactor );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_locator_adv_ids(
            const Basis_Node& aParentNode,
            Vector< sint >&   aDeterminingADVIDs ) const
    {
        if ( aParentNode.depends_on_advs() )
        {
            for ( const auto& iContribution : this->get_contributing_fields( aParentNode ) )
            {
                if ( not iContribution.first->has_exact_derived_node_values() )
                {
                    append_locator_adv_ids_of_node( aParentNode, aDeterminingADVIDs );
                }
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_locator_adv_ids_of_node(
            const Basis_Node& aNode,
            Vector< sint >&   aDeterminingADVIDs )
    {
        for ( const Basis_Node& iLocator : aNode.get_locator_nodes() )
        {
            if ( iLocator.depends_on_advs() )
            {
                aDeterminingADVIDs.append( iLocator.get_coordinate_determining_adv_ids() );
                append_locator_adv_ids_of_node( iLocator, aDeterminingADVIDs );
            }
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Vector< std::shared_ptr< mtk::Field > > Level_Set_Geometry::get_mtk_fields()
    {
        // Get MTK field
        std::shared_ptr< mtk::Field > tMTKField = this->get_mtk_field();

        // Add to cell if it exists
        if ( tMTKField )
        {
            return { this->get_mtk_field() };
        }
        else
        {
            return {};
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    Geometric_Region Level_Set_Geometry::determine_geometric_region( real aLevelSetValue ) const
    {
        // Determine if value indicates that this point is on the interface
        if ( std::abs( aLevelSetValue - mParameters.mIsocontourThreshold ) <= mParameters.mIsocontourTolerance )
        {
            return Geometric_Region::INTERFACE;
        }

        // Otherwise, give the region relative to the isocontour threshold
        else if ( aLevelSetValue - mParameters.mIsocontourThreshold < 0 )
        {
            return Geometric_Region::NEGATIVE;
        }
        else
        {
            return Geometric_Region::POSITIVE;
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    std::string
    Level_Set_Geometry::get_name()
    {
        return Design_Field::get_name();
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Level_Set_Geometry::import_advs( sol::Dist_Vector* aOwnedADVs )
    {
        return Design_Field::import_advs( aOwnedADVs );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Level_Set_Geometry::reset_nodal_data( mtk::Interpolation_Mesh* aInterpolationMesh )
    {
        Design_Field::reset_nodal_data( aInterpolationMesh );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Level_Set_Geometry::discretize(
            mtk::Mesh_Pair        aMeshPair,
            sol::Dist_Vector*     aOwnedADVs,
            const Vector< sint >& aSharedADVIds,
            uint                  aADVOffsetID )
    {
        Design_Field::discretize( aMeshPair, aOwnedADVs, aSharedADVIds, aADVOffsetID );
    }

    //--------------------------------------------------------------------------------------------------------------

    void
    Level_Set_Geometry::discretize(
            std::shared_ptr< mtk::Field > aMTKField,
            mtk::Mesh_Pair                aMeshPair,
            sol::Dist_Vector*             aOwnedADVs,
            const Vector< sint >&         aSharedADVIds,
            uint                          aADVOffsetID )
    {
        Design_Field::discretize( aMTKField, aMeshPair, aOwnedADVs, aSharedADVIds, aADVOffsetID );
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::get_design_info(
            uint                    aNodeIndex,
            const Matrix< DDRMat >& aCoordinates,
            Vector< real >&         aOutputDesignInfo )
    {
        aOutputDesignInfo.resize( 1 );
        aOutputDesignInfo( 0 ) = Design_Field::get_field_value( aNodeIndex, aCoordinates );
    }

    bool Level_Set_Geometry::intended_discretization()
    {
        return ( mParameters.mDiscretizationIndex >= 0 );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::uses_additive_discretization() const
    {
        return mParameters.uses_additive_discretization();
    }

    //--------------------------------------------------------------------------------------------------------------

    moris_index
    Level_Set_Geometry::get_discretization_mesh_index()
    {
        MORIS_ASSERT( mParameters.mDiscretizationIndex >= 0,
                "A discretization is not intended for this field. Check this with intended_discretization() first." );

        return mParameters.mDiscretizationIndex;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Level_Set_Geometry::get_discretization_lower_bound()
    {
        return mParameters.mDiscretizationLowerBound;
    }

    //--------------------------------------------------------------------------------------------------------------

    // radius of the Kreissl-Maute filter of this level set's ADVs (0 = off)
    real
    Level_Set_Geometry::get_adv_filter_radius()
    {
        return mParameters.mADVFilterRadius;
    }

    //--------------------------------------------------------------------------------------------------------------

    real
    Level_Set_Geometry::get_discretization_upper_bound()
    {
        return mParameters.mDiscretizationUpperBound;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::update_dependencies( const Vector< std::shared_ptr< Design > >& aAllUpdatedDesigns )
    {
        // Get fields from designs
        Vector< std::shared_ptr< Field > > tUpdatedFields( aAllUpdatedDesigns.size() );
        for ( uint iFieldIndex = 0; iFieldIndex < tUpdatedFields.size(); iFieldIndex++ )
        {
            tUpdatedFields( iFieldIndex ) = aAllUpdatedDesigns( iFieldIndex )->get_field();
        }

        // Update fields
        Design_Field::update_dependencies( tUpdatedFields );
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::has_crisp_edges() const
    {
        return mParameters.mCrispEdges;
    }

    //--------------------------------------------------------------------------------------------------------------

    uint Level_Set_Geometry::get_num_creases()
    {
        // Every pair of faces in each creased field
        Vector< std::pair< Field*, real > > tCreasedFields;
        mField->append_creased_fields( tCreasedFields );
        uint tNumCreases = 0;
        for ( const auto& [ iField, iFactor ] : tCreasedFields )
        {
            tNumCreases += iField->get_num_faces() * iField->get_num_faces();
        }
        return tNumCreases;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets a point of a regular lattice inside a cell.
     *
     * @param aCorners Coordinates of the corners of the cell, one per row, numbered counterclockwise
     * @param aNumIntervals Number of intervals of the lattice in each direction
     * @param aPointIndex Index of the point. The first direction changes fastest.
     * @return Coordinates
     */
    static Matrix< DDRMat >
    get_lattice_point(
            const Matrix< DDRMat >& aCorners,
            uint                    aNumIntervals,
            uint                    aPointIndex )
    {
        const uint tNumSamples = aNumIntervals + 1;
        real       tX          = real( aPointIndex % tNumSamples ) / aNumIntervals;
        real       tY          = real( aPointIndex / tNumSamples % tNumSamples ) / aNumIntervals;
        real       tZ          = real( aPointIndex / ( tNumSamples * tNumSamples ) ) / aNumIntervals;

        Matrix< DDRMat > tPoint( 1, aCorners.n_cols(), 0.0 );
        for ( uint iCorner = 0; iCorner < aCorners.n_rows(); iCorner++ )
        {
            real tWeight = ( iCorner % 4 == 1 or iCorner % 4 == 2 ? tX : 1.0 - tX ) * ( iCorner % 4 > 1 ? tY : 1.0 - tY );
            if ( aCorners.n_cols() == 3 )
            {
                tWeight *= iCorner > 3 ? tZ : 1.0 - tZ;
            }
            for ( uint iDimension = 0; iDimension < aCorners.n_cols(); iDimension++ )
            {
                tPoint( iDimension ) += tWeight * aCorners( iCorner, iDimension );
            }
        }
        return tPoint;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the lowest and the highest value of a face at the corners of a cell.
     *
     * @param aField Field with faces
     * @param aFace Face index
     * @param aCorners Coordinates of the corners of the cell, one per row
     * @return Lowest and highest value
     */
    static std::pair< real, real >
    get_face_range(
            Field&                  aField,
            uint                    aFace,
            const Matrix< DDRMat >& aCorners )
    {
        real tLowest  = MORIS_REAL_MAX;
        real tHighest = -MORIS_REAL_MAX;
        for ( uint iCorner = 0; iCorner < aCorners.n_rows(); iCorner++ )
        {
            real tValue = aField.get_face_value( aFace, aCorners.get_row( iCorner ) );
            tLowest     = std::min( tLowest, tValue );
            tHighest    = std::max( tHighest, tValue );
        }
        return { tLowest, tHighest };
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Rounds the ratio of two slopes, so that results for faces with about the same slope do not depend on round-off.
     *
     * @param aRatio Positive number
     * @return Nearest power of two
     */
    static real round_to_power_of_two( real aRatio )
    {
        return std::exp2( std::round( std::log2( aRatio ) ) );
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets how fast the value of a face changes in a cell.
     *
     * @param aField Field with the face
     * @param aFace Face index
     * @param aCorners Coordinates of the corners of the cell, one per row
     * @return Largest length of the gradient at the corners. A single corner can be where a face has no slope, like the axis of a cylinder.
     */
    static real get_face_slope(
            Field&                  aField,
            uint                    aFace,
            const Matrix< DDRMat >& aCorners )
    {
        const real tPerturbation = 1e-4 * norm( aCorners.get_row( 1 ) - aCorners.get_row( 0 ) );
        real       tLargestSlope = 0.0;
        for ( uint iCorner = 0; iCorner < aCorners.n_rows(); iCorner++ )
        {
            Matrix< DDRMat > tPoint = aCorners.get_row( iCorner );
            real             tSlope = 0.0;
            for ( uint iDimension = 0; iDimension < tPoint.numel(); iDimension++ )
            {
                const real tCoordinate = tPoint( iDimension );
                tPoint( iDimension )   = tCoordinate + tPerturbation;
                const real tPlus       = aField.get_face_value( aFace, tPoint );
                tPoint( iDimension )   = tCoordinate - tPerturbation;
                const real tMinus      = aField.get_face_value( aFace, tPoint );
                tPoint( iDimension )   = tCoordinate;
                tSlope                 = std::hypot( tSlope, 0.5 * ( tPlus - tMinus ) / tPerturbation );
            }
            tLargestSlope = std::max( tLargestSlope, tSlope );
        }
        return tLargestSlope;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Compares the slopes of all faces in a cell.
     *
     * @param aFields Fields with faces, and factors from a change of their value to one of the value of the geometry
     * @param aCorners Coordinates of the corners of the cell, one per row
     * @return Smallest slope divided by the largest one, rounded to a power of two and at least 0.001
     */
    static real get_smallest_slope_ratio(
            const Vector< std::pair< Field*, real > >& aFields,
            const Matrix< DDRMat >&                    aCorners )
    {
        real tSmallestSlope = MORIS_REAL_MAX;
        real tLargestSlope  = 0.0;
        for ( const auto& [ iField, iFactor ] : aFields )
        {
            for ( uint iFace = 0; iFace < iField->get_num_faces(); iFace++ )
            {
                const real tSlope = iFactor * get_face_slope( *iField, iFace, aCorners );
                tSmallestSlope    = std::min( tSmallestSlope, tSlope );
                tLargestSlope     = std::max( tLargestSlope, tSlope );
            }
        }
        return tLargestSlope > 0.0 ? round_to_power_of_two( std::max( tSmallestSlope / tLargestSlope, 1e-3 ) ) : 1.0;
    }

    //--------------------------------------------------------------------------------------------------------------

    real Level_Set_Geometry::get_slope_ratio(
            Field&                  aField,
            uint                    aFirstFace,
            uint                    aSecondFace,
            const Matrix< DDRMat >& aCorners )
    {
        // An edge that is not on the isocontour is only where both faces are equal
        if ( &aField != mField.get() )
        {
            return 1.0;
        }

        const real tFirstSlope  = get_face_slope( aField, aFirstFace, aCorners );
        const real tSecondSlope = get_face_slope( aField, aSecondFace, aCorners );
        return tFirstSlope > 0.0 and tSecondSlope > 0.0 ? round_to_power_of_two( tSecondSlope / tFirstSlope ) : 1.0;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Gets the faces that can be on the surface in a part of a cell.
     *
     * @param aField Field with faces
     * @param aIsWholeShape If the surface is an isocontour of this field, and not of one that it is an input of
     * @param aPartCorners Coordinates of the corners of the part, one per row
     * @param aPartPoints Indices of these corners in the lattice of the cell
     * @param aDistances Distance of each lattice point from the surface
     * @param aIsocontour Value on the surface
     * @param aCloseDistance Largest difference between the field and a face that it can follow in a part next to the point
     * @param aPointFaces Faces close to each lattice point, starting with the one that the field follows. Empty ones are filled.
     * @param aSurfaceFaces Faces that are on the surface for sure, to append to
     * @return Face indices
     */
    static Vector< uint >
    get_faces_in_part(
            Field&                    aField,
            bool                      aIsWholeShape,
            const Matrix< DDRMat >&   aPartCorners,
            const Vector< uint >&     aPartPoints,
            const Vector< real >&     aDistances,
            real                      aIsocontour,
            real                      aCloseDistance,
            Vector< Vector< uint > >& aPointFaces,
            Vector< uint >&           aSurfaceFaces )
    {
        Vector< uint > tCornerFaces;
        Vector< uint > tCloseFaces;
        for ( uint iCorner = 0; iCorner < aPartPoints.size(); iCorner++ )
        {
            Vector< uint >& tNearFaces = aPointFaces( aPartPoints( iCorner ) );
            if ( tNearFaces.size() == 0 )
            {
                tNearFaces.push_back( aField.get_active_face( aPartCorners.get_row( iCorner ) ) );
                tNearFaces.append( aField.get_active_faces( aPartCorners.get_row( iCorner ), aCloseDistance ) );
            }
            tCornerFaces.push_back( tNearFaces( 0 ) );
            tCloseFaces.append( tNearFaces );

            // A face is on the surface if the field follows it on both sides
            for ( uint iOtherCorner = 0; iOtherCorner < iCorner; iOtherCorner++ )
            {
                if ( tCornerFaces( iOtherCorner ) == tCornerFaces( iCorner )
                        and ( aDistances( aPartPoints( iOtherCorner ) ) > 0.0 ) != ( aDistances( aPartPoints( iCorner ) ) > 0.0 ) )
                {
                    aSurfaceFaces.push_back( tCornerFaces( iCorner ) );
                }
            }
        }
        unique( tCloseFaces );
        unique( aSurfaceFaces );
        if ( not aIsWholeShape )
        {
            return tCloseFaces;
        }

        // On the surface, the faces have the value of the isocontour. A curved face can go beyond its values at the corners.
        Vector< uint > tFaces;
        for ( uint iFace : tCloseFaces )
        {
            auto [ tLowest, tHighest ] = get_face_range( aField, iFace, aPartCorners );
            if ( std::abs( tLowest + tHighest - 2.0 * aIsocontour ) <= 3.0 * ( tHighest - tLowest ) )
            {
                tFaces.push_back( iFace );
            }
        }
        return tFaces;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_surface_faces_in_cell(
            const Vector< std::pair< Field*, real > >& aCreasedFields,
            const Matrix< DDRMat >&                    aCorners,
            real                                       aShift,
            real                                       aTolerance,
            real                                       aLargestChange,
            Vector< Vector< uint > >&                  aSurfaceFaces )
    {
        const real tIsocontour    = mParameters.mIsocontourThreshold + aShift;
        const uint tNumDimensions = aCorners.n_cols();
        const uint tNumCorners    = aCorners.n_rows();

        // Go over the parts of the cell between the points of a lattice
        const uint     tNumIntervals = tNumDimensions == 2 ? 8 : 4;
        const uint     tNumSamples   = tNumIntervals + 1;
        Vector< real > tDistances( tNumDimensions == 2 ? tNumSamples * tNumSamples : tNumSamples * tNumSamples * tNumSamples );
        for ( uint iPoint = 0; iPoint < tDistances.size(); iPoint++ )
        {
            tDistances( iPoint ) = mField->get_field_value_at_point( get_lattice_point( aCorners, tNumIntervals, iPoint ) ) - tIsocontour;
        }

        // A field can only follow a face between points of the lattice if it is close to that face at one of them
        Vector< real >                     tCloseDistances;
        Vector< Vector< Vector< uint > > > tPointFaces( aCreasedFields.size() );
        for ( const auto& [ iField, iFactor ] : aCreasedFields )
        {
            tCloseDistances.push_back( 0.0 );
            for ( uint iFace = 0; iFace < iField->get_num_faces(); iFace++ )
            {
                auto [ tLowest, tHighest ] = get_face_range( *iField, iFace, aCorners );
                tCloseDistances.back()     = std::max( tCloseDistances.back(), 2.0 * ( tHighest - tLowest ) / tNumIntervals );
            }
            tPointFaces( tCloseDistances.size() - 1 ).resize( tDistances.size() );
        }

        Vector< Matrix< DDRMat > >         tParts;
        Vector< Vector< Vector< uint > > > tPartFaces( aCreasedFields.size() );
        Vector< Vector< uint > >           tCellFaces( aCreasedFields.size() );
        Vector< Vector< uint > >           tSurfaceFaces( aCreasedFields.size() );
        for ( uint iFirstPoint = 0; iFirstPoint < tDistances.size(); iFirstPoint++ )
        {
            if ( iFirstPoint % tNumSamples == tNumIntervals
                    or iFirstPoint / tNumSamples % tNumSamples == tNumIntervals
                    or iFirstPoint / ( tNumSamples * tNumSamples ) == tNumIntervals )
            {
                continue;
            }

            Matrix< DDRMat > tPartCorners( tNumCorners, tNumDimensions );
            Vector< uint >   tPartPoints;
            real             tClosest = MORIS_REAL_MAX;
            for ( uint iCorner = 0; iCorner < tNumCorners; iCorner++ )
            {
                uint tPoint = iFirstPoint + iCorner % 2 + iCorner / 2 % 2 * tNumSamples + iCorner / 4 * tNumSamples * tNumSamples;
                tPartCorners.set_row( iCorner, get_lattice_point( aCorners, tNumIntervals, tPoint ) );
                tPartPoints.push_back( tPoint );
                tClosest = std::min( tClosest, std::abs( tDistances( tPoint ) ) );
            }
            if ( tClosest * tNumIntervals > aLargestChange )
            {
                continue;
            }
            tParts.push_back( tPartCorners );
            for ( uint iField = 0; iField < aCreasedFields.size(); iField++ )
            {
                Vector< uint > tFaces = get_faces_in_part(
                        *aCreasedFields( iField ).first,
                        aCreasedFields( iField ).first == mField.get(),
                        tPartCorners,
                        tPartPoints,
                        tDistances,
                        tIsocontour,
                        tCloseDistances( iField ),
                        tPointFaces( iField ),
                        tSurfaceFaces( iField ) );
                tCellFaces( iField ).append( tFaces );
                unique( tCellFaces( iField ) );
                tPartFaces( iField ).push_back( tFaces );
            }
        }

        // An edge needs two faces
        if ( std::all_of( tCellFaces.begin(), tCellFaces.end(), []( const Vector< uint >& aFaces ) { return aFaces.size() < 2; } ) )
        {
            return;
        }
        for ( uint iField = 0; iField < aCreasedFields.size(); iField++ )
        {
            for ( uint iPart = 0; iPart < tParts.size(); iPart++ )
            {
                this->append_surface_faces(
                        *aCreasedFields( iField ).first,
                        aCreasedFields( iField ).second,
                        tPartFaces( iField )( iPart ),
                        tParts( iPart ),
                        tIsocontour,
                        aTolerance,
                        tSurfaceFaces( iField ) );
            }
        }
        for ( uint iField = 0; iField < aCreasedFields.size(); iField++ )
        {
            aSurfaceFaces( iField ).append( tSurfaceFaces( iField ) );
            unique( aSurfaceFaces( iField ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    bool Level_Set_Geometry::find_creases(
            const Matrix< DDRMat >& aCorners,
            bool                    aIsIntersected,
            Vector< real >&         aSlopeRatios )
    {
        // Get creased fields
        Vector< std::pair< Field*, real > > tCreasedFields;
        mField->append_creased_fields( tCreasedFields );
        if ( tCreasedFields.size() == 0 )
        {
            return aIsIntersected;
        }

        const uint tNumCorners    = aCorners.n_rows();
        real       tLargestChange = 0.0;
        for ( const auto& [ iField, iFactor ] : tCreasedFields )
        {
            for ( uint iFace = 0; iFace < iField->get_num_faces(); iFace++ )
            {
                auto [ tLowest, tHighest ] = get_face_range( *iField, iFace, aCorners );
                tLargestChange             = std::max( tLargestChange, iFactor * ( tHighest - tLowest ) );
            }
        }

        real tLowest  = MORIS_REAL_MAX;
        real tHighest = -MORIS_REAL_MAX;
        for ( uint iCorner = 0; iCorner < tNumCorners; iCorner++ )
        {
            real tDistance = mField->get_field_value_at_point( aCorners.get_row( iCorner ) ) - mParameters.mIsocontourThreshold;
            tLowest        = std::min( tLowest, tDistance );
            tHighest       = std::max( tHighest, tDistance );
        }
        if ( not aIsIntersected and ( tLowest > tLargestChange or tHighest < -tLargestChange ) )
        {
            return false;
        }

        // The tolerance has to be a small distance for the flattest face too
        const real tTolerance = 1e-5 * tLargestChange * get_smallest_slope_ratio( tCreasedFields, aCorners );

        // Look for a surface a little to one side, so that a cell that is only touched does not count. This also works for input
        // functions that are never exactly zero.
        const real               tShift = tHighest > -tLowest ? -tTolerance : tTolerance;
        Vector< Vector< uint > > tSurfaceFaces( tCreasedFields.size() );
        this->append_surface_faces_in_cell( tCreasedFields, aCorners, tShift, tTolerance, tLargestChange, tSurfaceFaces );

        // The shift can move a face that passes through a corner out of the cell. A cut cell needs this face too. If the face lies on
        // the side of a cell, the cells on both sides are cut, or the surface between them has no facets.
        auto tPassesThroughCorner = [ & ]( Field* aField, real aFactor ) {
            const real tIsocontour = aField == mField.get() ? mParameters.mIsocontourThreshold : 0.0;
            for ( uint iFace = 0; iFace < aField->get_num_faces(); iFace++ )
            {
                for ( uint iCorner = 0; iCorner < tNumCorners; iCorner++ )
                {
                    if ( aFactor * std::abs( aField->get_face_value( iFace, aCorners.get_row( iCorner ) ) - tIsocontour ) <= tTolerance )
                    {
                        return true;
                    }
                }
            }
            return false;
        };
        if ( std::any_of( tCreasedFields.begin(), tCreasedFields.end(), [ & ]( const auto& aField ) { return tPassesThroughCorner( aField.first, aField.second ); } ) )
        {
            this->append_surface_faces_in_cell( tCreasedFields, aCorners, -tShift, tTolerance, tLargestChange, tSurfaceFaces );
        }

        // Any two faces on the surface in this cell have to be kept apart, also if their edge is outside of it. Otherwise both can
        // cut the same tetrahedron.
        bool tIsIntersected = aIsIntersected;
        uint tFirstCrease   = 0;
        for ( uint iField = 0; iField < tCreasedFields.size(); iField++ )
        {
            uint tNumFaces = tCreasedFields( iField ).first->get_num_faces();
            tIsIntersected = tIsIntersected or tSurfaceFaces( iField ).size() > 0;
            for ( uint iFace : tSurfaceFaces( iField ) )
            {
                for ( uint iOtherFace : tSurfaceFaces( iField ) )
                {
                    if ( iFace < iOtherFace and tCreasedFields( iField ).first->has_crease( iFace, iOtherFace ) )
                    {
                        aSlopeRatios( tFirstCrease + iFace * tNumFaces + iOtherFace ) = this->get_slope_ratio( *tCreasedFields( iField ).first, iFace, iOtherFace, aCorners );
                    }
                }
            }
            tFirstCrease += tNumFaces * tNumFaces;
        }
        return tIsIntersected;
    }

    //--------------------------------------------------------------------------------------------------------------

    /**
     * Moves a point to where some functions are zero, with Newton's method.
     *
     * @param aFunctions Gets the column of function values at a point
     * @param aDirections Directions in which the point can move, as many as functions
     * @param aPoint Starting point, replaced by the solution
     * @return If there is a solution within half of each direction from the starting point
     */
    static bool
    move_to_root(
            const std::function< Matrix< DDRMat >( const Matrix< DDRMat >& ) >& aFunctions,
            const Vector< Matrix< DDRMat > >&                                   aDirections,
            Matrix< DDRMat >&                                                   aPoint )
    {
        const uint tNumDirections = aDirections.size();
        const uint tMaxIterations = 20;
        const real tPerturbation  = 1e-4;
        const real tTolerance     = 1e-10;

        Matrix< DDRMat > tPosition( tNumDirections, 1, 0.0 );
        for ( uint iIteration = 0; iIteration < tMaxIterations; iIteration++ )
        {
            Matrix< DDRMat > tValues = aFunctions( aPoint );
            Matrix< DDRMat > tJacobian( tNumDirections, tNumDirections );
            for ( uint iDirection = 0; iDirection < tNumDirections; iDirection++ )
            {
                tJacobian.set_column( iDirection, ( aFunctions( aPoint + tPerturbation * aDirections( iDirection ) ) - tValues ) / tPerturbation );
            }
            if ( std::abs( det( tJacobian ) ) <= tTolerance * std::pow( norm( tJacobian ), tNumDirections ) )
            {
                return false;
            }

            Matrix< DDRMat > tStep = inv( tJacobian ) * tValues;
            tPosition              = tPosition - tStep;
            real tFarthest         = 0.0;
            for ( uint iDirection = 0; iDirection < tNumDirections; iDirection++ )
            {
                aPoint    = aPoint - tStep( iDirection ) * aDirections( iDirection );
                tFarthest = std::max( tFarthest, std::abs( tPosition( iDirection ) ) );
            }
            if ( norm( tStep ) < tTolerance )
            {
                return tFarthest <= 0.5 + tTolerance;
            }
            if ( tFarthest > 2.0 )
            {
                return false;
            }
        }
        return false;
    }

    //--------------------------------------------------------------------------------------------------------------

    void Level_Set_Geometry::append_surface_faces(
            Field&                  aField,
            real                    aFactor,
            const Vector< uint >&   aFaces,
            const Matrix< DDRMat >& aBoxCorners,
            real                    aIsocontour,
            real                    aTolerance,
            Vector< uint >&         aSurfaceFaces )
    {
        auto tIsOnSurface = [ &aSurfaceFaces ]( uint aFace ) { return std::find( aSurfaceFaces.begin(), aSurfaceFaces.end(), aFace ) != aSurfaceFaces.end(); };
        if ( std::all_of( aFaces.begin(), aFaces.end(), tIsOnSurface ) )
        {
            return;
        }

        // The part of the surface that follows a flat face is a polygon. Each of its corners is where the surface and as many faces
        // as the dimension of the edge, side or inside of the box meet.
        const uint tNumDimensions = aBoxCorners.n_cols();
        for ( uint iPart = 0; iPart < ( tNumDimensions == 2 ? 9 : 27 ); iPart++ )
        {
            // In each direction, this part of the box is at the start, at the end, or in between
            Matrix< DDRMat >           tCenter = aBoxCorners.get_row( 0 );
            Vector< Matrix< DDRMat > > tDirections;
            for ( uint iDimension = 0, tCode = iPart; iDimension < tNumDimensions; iDimension++, tCode /= 3 )
            {
                Matrix< DDRMat > tEdge = aBoxCorners.get_row( 1u << iDimension ) - aBoxCorners.get_row( 0 );
                tCenter                = tCenter + 0.5 * real( tCode % 3 ) * tEdge;
                if ( tCode % 3 == 1 )
                {
                    tDirections.push_back( tEdge );
                }
            }
            const uint tNumMeeting = tDirections.size();
            if ( tNumMeeting == 0 or tNumMeeting > aFaces.size() )
            {
                continue;
            }

            // Go over all selections of as many faces
            Vector< uint > tIsSelected( aFaces.size(), 0 );
            std::fill( tIsSelected.end() - tNumMeeting, tIsSelected.end(), 1 );
            do
            {
                Vector< uint > tSelectedFaces;
                for ( uint iFace = 0; iFace < aFaces.size(); iFace++ )
                {
                    if ( tIsSelected( iFace ) )
                    {
                        tSelectedFaces.push_back( aFaces( iFace ) );
                    }
                }
                if ( std::all_of( tSelectedFaces.begin(), tSelectedFaces.end(), tIsOnSurface ) )
                {
                    continue;
                }

                // Each face after the first one is equal to another one, with which it has a crease
                Vector< uint > tPartners = { tSelectedFaces( 0 ) };
                for ( uint iFace = 1; iFace < tNumMeeting; iFace++ )
                {
                    for ( uint iPartner : tSelectedFaces )
                    {
                        if ( tPartners.size() == iFace and aField.has_crease( iPartner, tSelectedFaces( iFace ) ) )
                        {
                            tPartners.push_back( iPartner );
                        }
                    }
                }
                if ( tPartners.size() < tNumMeeting )
                {
                    continue;
                }

                auto tFunctions = [ & ]( const Matrix< DDRMat >& aPoint ) {
                    Matrix< DDRMat > tValues( tNumMeeting, 1 );
                    tValues( 0 ) = ( &aField == mField.get() ? aField.get_face_value( tSelectedFaces( 0 ), aPoint ) : mField->get_field_value_at_point( aPoint ) ) - aIsocontour;
                    for ( uint iFace = 1; iFace < tNumMeeting; iFace++ )
                    {
                        tValues( iFace ) = aField.get_crease_value( tPartners( iFace ), tSelectedFaces( iFace ), aPoint );
                    }
                    return tValues;
                };
                Matrix< DDRMat > tPoint = tCenter;
                if ( move_to_root( tFunctions, tDirections, tPoint ) and std::abs( mField->get_field_value_at_point( tPoint ) - aIsocontour ) <= aTolerance )
                {
                    for ( uint iFace : aField.get_active_faces( tPoint, aTolerance / aFactor ) )
                    {
                        if ( not tIsOnSurface( iFace ) )
                        {
                            aSurfaceFaces.push_back( iFace );
                        }
                    }
                }
            } while ( std::next_permutation( tIsSelected.begin(), tIsSelected.end() ) );
        }
    }

    //--------------------------------------------------------------------------------------------------------------

    std::shared_ptr< Geometry > Level_Set_Geometry::create_crease_geometry(
            uint          aCreaseIndex,
            real          aSlopeRatio,
            real          aTolerance,
            Node_Manager& aNodeManager )
    {
        // Find the creased field
        Vector< std::pair< Field*, real > > tCreasedFields;
        mField->append_creased_fields( tCreasedFields );
        uint tFieldIndex = 0;
        uint tNumFaces   = tCreasedFields( 0 ).first->get_num_faces();
        while ( aCreaseIndex >= tNumFaces * tNumFaces )
        {
            aCreaseIndex -= tNumFaces * tNumFaces;
            tNumFaces = tCreasedFields( ++tFieldIndex ).first->get_num_faces();
        }

        // The interface of the new geometry is where the crease is exactly zero
        Level_Set_Parameters tParameters;
        tParameters.mUseAnalyticIntersection = true;
        tParameters.mIsocontourTolerance     = aTolerance;
        auto tCrease                         = std::make_shared< Crease_Field >(
                mField,
                tCreasedFields( tFieldIndex ).first,
                aCreaseIndex / tNumFaces,
                aCreaseIndex % tNumFaces,
                aSlopeRatio,
                mParameters.mIsocontourThreshold,
                this->get_name() + "_crease_" + std::to_string( aCreaseIndex ) );
        return std::make_shared< Level_Set_Geometry >( tCrease, tParameters, aNodeManager );
    }

    //--------------------------------------------------------------------------------------------------------------
}    // namespace moris::gen
