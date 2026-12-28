/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Reinitialize_Performer.hpp
 *
 */

#ifndef SRC_cl_WRK_Reinitialize_Performer
#define SRC_cl_WRK_Reinitialize_Performer

#include <memory>
#include <string>
#include <algorithm>
#include "cl_Parameter_List.hpp"
#include "cl_Matrix.hpp"
#include "cl_Library_IO.hpp"

namespace moris
{
    namespace hmr
    {
        class HMR;
        class Mesh;
    }    // namespace hmr

    namespace mtk
    {
        class Field;
        class Mesh_Manager;
        class Mesh;
        class Interpolation_Mesh;
    }    // namespace mtk

    namespace MSI
    {
        enum class Dof_Type;
    }

    namespace gen
    {
        class Geometry_Engine;
    }

    namespace mdl
    {
        class Model;
    }

    namespace xtk
    {
        class Cut_Integration_Mesh;
    }

    namespace wrk
    {
        /**
         * @brief Mode for SDF reinitialization
         */
        /**
         * Taper of the in-place SDF redistance (sdf_reinit_wean_tol / _patience / sdf_reinit_stop_iter), fed once per
         * ACCEPTED optimizer iterate with the relative design change of that iterate. Pure, so it is unit-tested alone.
         */
        struct SDF_Wean_Monitor
        {
            real        mTol       = 0.0;    ///< relative-change threshold (<= 0: no tolerance test)
            uint        mPatience  = 3;      ///< consecutive accepted iterates below mTol needed
            uint        mStopIter  = 0;      ///< hard cutoff in accepted iterates (0: off)
            uint        mAccepted  = 0;      ///< accepted iterates seen
            uint        mBelow     = 0;      ///< current run of consecutive iterates below mTol
            bool        mWeaned    = false;
            std::string mReason;

            /**
             * record one accepted iterate that is NOT a convergence sample (accepted at the inner-loop cap, where the step
             * was shrunk by a failing conservatism test, not by convergence): counts toward the stop iteration, resets the
             * run of small changes. Returns true once weaned off (sticky).
             */
            bool
            update_capped()
            {
                if ( mWeaned )
                {
                    return true;
                }
                mBelow = 0;
                mAccepted++;
                if ( mStopIter > 0 && mAccepted >= mStopIter )
                {
                    mWeaned = true;
                    mReason = "sdf_reinit_stop_iter reached (" + std::to_string( mAccepted ) + " accepted iterates)";
                }
                return mWeaned;
            }

            /** record one accepted iterate; returns true once weaned off (sticky) */
            bool
            update( real aRelativeChange )
            {
                if ( mWeaned )
                {
                    return true;
                }
                mAccepted++;
                if ( mTol > 0.0 )
                {
                    mBelow = aRelativeChange < mTol ? mBelow + 1 : 0;
                    if ( mBelow >= std::max( mPatience, (uint)1 ) )
                    {
                        mWeaned = true;
                        mReason = "relative design change below sdf_reinit_wean_tol for " + std::to_string( mBelow ) + " accepted iterates";
                    }
                }
                if ( !mWeaned && mStopIter > 0 && mAccepted >= mStopIter )
                {
                    mWeaned = true;
                    mReason = "sdf_reinit_stop_iter reached (" + std::to_string( mAccepted ) + " accepted iterates)";
                }
                return mWeaned;
            }
        };

        enum class ReinitMode
        {
            FIELD_REMAP,      ///< Original: remap solution field to target mesh
            INTERFACE_SDF,    ///< New: compute exact SDF from XTK interface facets
            USER_FUNCTION     ///< Deck function maps the design's ADVs to new ADVs of the same size (sdf_reinit_mode "user_function")
        };

        /**
         * Deck function of sdf_reinit_mode = "user_function" (OPT parameter reinit_user_function): it receives the ADVs of
         * the design named by the mapping sublist's adv_field (in the design's coefficient order) and the optimization
         * iteration (number of criteria evaluations so far) that requested the reinitialization, and returns the new ADVs
         * of that design, of the same size and finite. Returning any other size (e.g. an empty vector on failure) stops the
         * run with an error; the old ADVs are never kept silently.
         */
        typedef Vector< real > ( *Reinit_User_Function )( const Vector< real >& aADVs, uint aIteration );

        /** what apply_user_reinitialization() changed (for the log and the tests) */
        struct User_Reinit_Report
        {
            uint mNumADVs    = 0;      ///< ADVs of the targeted design
            uint mNumClipped = 0;      ///< returned ADVs outside their bounds, clipped to them
            real mMaxClip    = 0.0;    ///< largest bound violation that was clipped
            real mMaxChange  = 0.0;    ///< max |new - old| over the design's ADVs (after clipping)
            real mRelChange  = 0.0;    ///< ||new - old|| / ||old|| over the design's ADVs (after clipping)
        };

        class Reinitialize_Performer
        {
          private:
            std::shared_ptr< Library_IO > mLibrary = nullptr;

            // Solution Dof types
            Vector< moris::MSI::Dof_Type > mDofTypes;

            // adv filed name
            std::string mADVFiledName;

            // discretization mesh index for adof
            moris_index mAdofMeshIndex;

            // coefficents that will be populated with target and source field coeff
            moris::Matrix< moris::DDRMat > mCoefficients;

            // reinitialization frequency
            sint mReinitializationFrequency;

            // mtk fields that will be used to overwrite gen fields
            Vector< std::shared_ptr< mtk::Field > > mMTKFields;

            // mesh outputting params
            std::string mOutputMeshFile;
            moris::real mTimeOffset;

            // SDF reinitialization mode and parameters
            ReinitMode  mReinitMode     = ReinitMode::FIELD_REMAP;
            moris_index mMaterialPhase  = 0;    ///< Bulk phase index for "inside" (negative SDF)
            Vector< moris_index > mExcludePhases;  ///< Bulk phases to exclude from interface (e.g., external zone)
            uint mSmoothingIterations = 0;  ///< Number of Laplacian smoothing iterations (0 = disabled)
            real mSmoothingLambda = 0.5;  ///< Laplacian smoothing strength (0.0-1.0)
            bool mInitializeAtStart = false;  ///< Reinit once at the first iteration to start from a true SDF
            real mWeanTol = 0.0;              ///< Wean-off tolerance on the reinit's relative change (0 = disabled)
            uint mWeanPatience = 3;           ///< in-place mode: consecutive accepted iterates below mWeanTol
            uint mStopIter     = 0;           ///< in-place mode: no redistance after this many accepted iterates (0 = off)
            bool mLastReinitBelowWeanTol = false;  ///< Set when the most recent reinit's change fell below mWeanTol
            bool mReinitEveryStep = false;    ///< Redistance every iteration in-place (no restart); smooth every reinit_freq
            bool mDiagnostics     = false;    ///< sdf_reinit_diagnostics: log the footprint of every in-place redistance
            bool mPreserveInterface = false;  ///< sdf_preserve_interface: keep every coefficient that can reach a cut cell
            Reinit_User_Function  mUserFunction           = nullptr;    ///< sdf_reinit_mode "user_function": the deck's reinit_user_function
            std::string           mUserFunctionName;                    ///< its name (for the log)

          public:
            //------------------------------------------------------------------------------

            /**
             * @brief Construct a new Reinitialize_Performer object
             *
             * @param aParameterlist
             * @param aLibrary
             */

            Reinitialize_Performer( const std::shared_ptr< Library_IO >& aLibrary );

            //------------------------------------------------------------------------------

            /**
             * @brief Destroy the Reinitialize_Performer object
             *
             */

            ~Reinitialize_Performer(){};

            //------------------------------------------------------------------------------

            /**
             * @brief
             *
             * @param aHMRPerformers
             * @param aGENPerformer
             * @param aMTKPerformer
             * @param mMDLPerformer
             */

            void perform(
                    Vector< std::shared_ptr< hmr::HMR > >&            aHMRPerformers,
                    Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer,
                    Vector< std::shared_ptr< mtk::Mesh_Manager > >&   aMTKPerformer,
                    Vector< std::shared_ptr< mdl::Model > >           mMDLPerformer );

            //------------------------------------------------------------------------------

            /**
             * @brief Get the reinitialization frequency object
             *
             * @return moris::uint
             */

            moris::sint
            get_reinitialization_frequency() const;

            //------------------------------------------------------------------------------

            /**
             * @brief Get the coefficients object
             *
             * @return Matrix <DDRMat> const&
             */

            Matrix< DDRMat > const &
            get_coefficients() const;

            //------------------------------------------------------------------------------

            /**
             * @brief Get the name of the ADV (level-set) field this performer reinitializes.
             *        Used to target that design's ADV slice when writing reinitialized coefficients.
             *
             * @return std::string const&
             */
            std::string const &
            get_adv_field_name() const { return mADVFiledName; }

            //------------------------------------------------------------------------------

            /**
             * @brief clip values of advs
             *
             * @param aGENPerformer
             */

            void
            impose_upper_lower_bound( Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer, mtk::Field* aField );

            //------------------------------------------------------------------------------

            /**
             * @brief Get the mtk fields object get the replaced fields to use in GEN
             *
             * @return Vector< std::shared_ptr< mtk::Field > >
             */
            Vector< std::shared_ptr< mtk::Field > >
            get_mtk_fields() const;

            //------------------------------------------------------------------------------

            /**
             * @brief  output the mapped and original field on the same mesh
             *
             * @param aTarget
             * @param aSource
             */
            void
            output_fields( mtk::Field* aTarget, mtk::Field* aSource, std::string aExoFileName ) const;

            //------------------------------------------------------------------------------

            /**
             * @brief Set the reinitialization mode
             *
             * @param aMode FIELD_REMAP (original) or INTERFACE_SDF (new)
             */
            void
            set_reinit_mode( ReinitMode aMode );

            //------------------------------------------------------------------------------

            /**
             * @brief Get the current reinitialization mode
             */
            ReinitMode
            get_reinit_mode() const;

            //------------------------------------------------------------------------------

            /**
             * @brief Whether to initialize the design as an SDF on the first iteration
             *
             * @return true if a one-time reinit should fire at the first optimization iteration
             */
            bool
            get_initialize_at_start() const;

            //------------------------------------------------------------------------------

            /**
             * @brief Whether the most recent reinit's relative change fell below the wean tolerance
             *
             * @return true if the reinit has stopped doing meaningful work and should be weaned off
             */
            bool
            last_reinit_below_wean_tol() const;

            //------------------------------------------------------------------------------

            /**
             * @brief Wean-off tolerance on the relative design-variable change (0 = disabled)
             *
             * @return the configured sdf_reinit_wean_tol
             */
            real
            get_wean_tol() const { return mWeanTol; }

            /** in-place taper: a monitor configured from sdf_reinit_wean_tol / _wean_patience / _stop_iter */
            SDF_Wean_Monitor
            create_wean_monitor() const
            {
                SDF_Wean_Monitor tMonitor;
                tMonitor.mTol      = mWeanTol;
                tMonitor.mPatience = mWeanPatience;
                tMonitor.mStopIter = mStopIter;
                return tMonitor;
            }

            //------------------------------------------------------------------------------

            /**
             * @brief Whether to redistance the SDF every iteration in-place (no GCMMA restart)
             *
             * @return true if every-step redistancing is enabled
             */
            bool
            get_reinit_every_step() const { return mReinitEveryStep; }

            /** sdf_preserve_interface: whether the in-place redistance freezes the coefficients near the interface */
            bool
            get_preserve_interface() const { return mPreserveInterface; }

            //------------------------------------------------------------------------------

            /**
             * Interface-preserving redistance (sdf_preserve_interface, MB-027). Given the design coefficients before
             * (aOldCoeffs = psi) and after (aNewCoeffs = R(psi)) a redistance, reset to psi every coefficient that can
             * change the cut, so that the cut geometry is bit-identical:
             *  1. "possibly cut" cells: cells whose psi coefficients do not all have one strict sign (|c| > aTolerance).
             *     By the convex-hull property of B-splines (nonnegative partition of unity) every other cell has a
             *     strictly signed field, so this is a superset of the cells any cut test (nodal, multilinear or
             *     cell order) can intersect. All coefficients nonzero on these cells are frozen (support radius: the
             *     (p+1)^d basis functions of each such cell, i.e. p cells around it);
             *  2. every other cell must keep a strict sign: all its new coefficients must have the cell's psi sign and
             *     |c| > aTolerance; otherwise its coefficients are frozen too, and the check repeats (a frozen
             *     coefficient changes its neighbours) until no cell violates it.
             * A frozen cell evaluates bit-identical nodal values (same coefficients, same T-matrices); a strictly
             * signed cell stays uncut. Returns the number of frozen coefficients; aRings = number of growth passes.
             * Pure function of its arguments (aCellCoefficients: see cell_coefficients()).
             */
            static uint
            freeze_interface_band(
                    Matrix< DDRMat >&                      aNewCoeffs,
                    const Matrix< DDRMat >&                aOldCoeffs,
                    const Vector< Vector< moris_index > >& aCellCoefficients,
                    real                                   aTolerance,
                    uint&                                  aRings );

            /** cell -> design coefficient indices nonzero on the cell (union of its nodes' T-matrix indices) */
            static Vector< Vector< moris_index > >
            cell_coefficients( mtk::Interpolation_Mesh* aMesh, uint aDiscretizationIndex );

            /** Lagrange nodal values sum_k T_nk c_k on aMesh for coefficients aCoeffs */
            static Matrix< DDRMat >
            nodal_values( mtk::Interpolation_Mesh* aMesh, uint aDiscretizationIndex, const Matrix< DDRMat >& aCoeffs );

            /**
             * In-place redistance, collective on all processors: write the redistanced coefficients of the ADV field's
             * design (get_coefficients(), computed by compute_sdf_from_interface()) into that design's slice of the
             * optimizer's ADV vector, which lives on processor 0 (aADVs is empty on every other processor).
             *  - Every coefficient is taken once, from the processor that owns it, and placed by its global ADV ID.
             *  - sdf_preserve_interface: freeze_interface_band() runs on processor 0 on the whole design (the cells
             *    of all processors), so the frozen set does not depend on the partition.
             *  - sdf_reinit_diagnostics: logs the footprint (log_redistance_footprint()).
             * On one processor this is the former serial code path.
             *
             * @param aADVs            the optimizer's ADV vector (processor 0), edited in place
             * @param aNumWritten      number of coefficients written into aADVs (same value on every processor)
             * @param aNumCoefficients number of coefficients of the design (same value on every processor)
             * @return false if the redistanced coefficients are not those of the design (the mesh changed) on any
             *         processor; nothing is written then. Same value on every processor.
             */
            bool
            apply_redistance_to_advs(
                    Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer,
                    Vector< real >&                                    aADVs,
                    uint&                                              aNumWritten,
                    uint&                                              aNumCoefficients ) const;

            //------------------------------------------------------------------------------

            /**
             * sdf_reinit_mode = "user_function", pure core (unit-tested alone): gather the slice aPositions of aADVs, call
             * aFunction( slice, aIteration ), check that it returns aPositions.size() finite values, clip each to its own
             * bounds aLowerBounds / aUpperBounds, and write it back into the slice of aADVs. Every other ADV is unchanged.
             * Errors (MORIS_ERROR) on an empty or unresolved slice, a wrong-size or non-finite result.
             */
            static User_Reinit_Report
            apply_user_reinitialization(
                    Vector< real >&       aADVs,
                    const Vector< sint >& aPositions,
                    const Vector< real >& aLowerBounds,
                    const Vector< real >& aUpperBounds,
                    Reinit_User_Function  aFunction,
                    uint                  aIteration,
                    const std::string&    aFunctionName );

            /**
             * sdf_reinit_mode = "user_function": replace the ADVs of the adv_field design in GEN by the deck function's
             * result (apply_user_reinitialization on GEN's current ADVs, i.e. those of the last evaluated design) and log
             * the change. Called by Workflow_HMR_XTK::initialize() on the optimizer restart that the reinitialization
             * schedule (OPT reinitialize_interface_iter / first_reinitialize_interface_iter) requested.
             * Collective: on several processors the deck function is called once, on processor 0 (which holds the
             * optimizer's whole ADV vector), and set_advs() distributes its result. The design's ADV IDs must be the same,
             * in the same order, on every processor (analytic and Gaussian-splat geometry variables); a design that is
             * distributed over the processors (B-spline coefficients) stops with an error.
             */
            void
            apply_user_function(
                    Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer,
                    uint                                               aIteration ) const;

            //------------------------------------------------------------------------------

            /** sdf_reinit_diagnostics: whether to log the footprint of every in-place redistance */
            bool
            get_diagnostics() const { return mDiagnostics; }

            //------------------------------------------------------------------------------

            /**
             * For every Lagrange cell of the ADV field's interpolation mesh, the (local) indices of the design
             * coefficients that are nonzero on it: the union of the T-matrix coefficient indices of its nodes. These
             * are the basis functions whose support intersects the (open) cell.
             */
            Vector< Vector< moris_index > >
            get_cell_coefficients( Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer ) const;

            /**
             * Lagrange nodal values sum_k T_nk c_k of the ADV field's interpolation mesh for coefficients aCoeffs
             * (same evaluation order as the GEN B-spline field)
             */
            Matrix< DDRMat >
            get_nodal_values(
                    Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer,
                    const Matrix< DDRMat >&                            aCoeffs ) const;

            /**
             * sdf_reinit_diagnostics: log what one in-place redistance changed between the design coefficients
             * aOldCoeffs (psi) and aNewCoeffs (phi = R(psi)): max |delta c| on the coefficients that touch a cell cut
             * in psi and on the others, nodal sign flips, and the cut-cell sets (a cell is cut if its Lagrange nodal
             * values do not all have one sign; zero counts as positive, the redistance's sign rule). The coefficient
             * vectors are this processor's (local indices); the logged numbers are those of the whole mesh.
             */
            void
            log_redistance_footprint(
                    Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer,
                    const Matrix< DDRMat >&                            aOldCoeffs,
                    const Matrix< DDRMat >&                            aNewCoeffs ) const;

            //------------------------------------------------------------------------------

            /**
             * @brief Set the material phase index (for sign determination)
             *
             * @param aPhase Bulk phase index that represents "inside" (negative SDF)
             */
            void
            set_material_phase( moris_index aPhase );

            //------------------------------------------------------------------------------

            /**
             * @brief Get the excluded phases for SDF interface computation
             *
             * @return Vector of bulk phase indices to exclude from interface facets
             */
            Vector< moris_index > const&
            get_exclude_phases() const;

            //------------------------------------------------------------------------------

            /**
             * @brief Set phases to exclude from SDF interface computation
             *
             * @param aExcludePhases Vector of bulk phase indices to exclude
             */
            void
            set_exclude_phases( Vector< moris_index > const& aExcludePhases );

            //------------------------------------------------------------------------------

            /**
             * @brief Get number of Laplacian smoothing iterations for SDF reinit
             */
            uint
            get_smoothing_iterations() const { return mSmoothingIterations; }

            /**
             * @brief Set number of Laplacian smoothing iterations for SDF reinit
             * @param aNumIter Number of iterations (0 = disabled, 1-5 recommended)
             */
            void
            set_smoothing_iterations( uint aNumIter ) { mSmoothingIterations = aNumIter; }

            //------------------------------------------------------------------------------

            /**
             * @brief Compute SDF from XTK interface facets
             *
             * Uses the triangulated interface from XTK to compute exact signed
             * distances at all mesh nodes. This is an alternative to field remapping
             * that maintains the exact SDF property (|∇φ| = 1).
             *
             * @param aCutMesh XTK cut integration mesh containing interface facets
             * @param aInterpMesh Interpolation mesh (Lagrange nodes)
             * @param aGENPerformer Geometry engine for ADV updates
             * @param aMTKPerformer Mesh manager
             * @param aSDFField Output: MTK field with reinitialized SDF values
             * @param aApplySmoothing Whether to apply Laplacian smoothing this call (decoupled from
             *        redistancing in every-step mode, where smoothing runs only every reinit_freq)
             */
            void
            compute_sdf_from_interface(
                    xtk::Cut_Integration_Mesh&                       aCutMesh,
                    mtk::Mesh*                                       aInterpMesh,
                    Vector< std::shared_ptr< gen::Geometry_Engine > >& aGENPerformer,
                    Vector< std::shared_ptr< mtk::Mesh_Manager > >&  aMTKPerformer,
                    std::shared_ptr< mtk::Field >&                   aSDFField,
                    bool                                             aApplySmoothing = true );

            //------------------------------------------------------------------------------

            /**
             * @brief Apply Laplacian smoothing to the ADV field
             *
             * This method smooths the ADV field by averaging each node's value
             * with its neighbors. Used for failure recovery to remove thin features
             * and small islands that cause numerical instabilities.
             *
             * @param aCoefficients ADV values to smooth (modified in place)
             * @param aInterpMesh   Interpolation mesh (for connectivity)
             * @param aNumIterations Number of smoothing iterations (default: 3)
             * @param aLambda       Smoothing factor in [0,1], higher = more smoothing (default: 0.5)
             */
            static void
            apply_laplacian_smoothing(
                    Matrix< DDRMat >&   aCoefficients,
                    mtk::Mesh*          aInterpMesh,
                    uint                aNumIterations = 3,
                    real                aLambda = 0.5 );
        };
    }    // namespace wrk
}    // namespace moris

#endif /* cl_WRK_Reinitailize_Performer.hpp */
