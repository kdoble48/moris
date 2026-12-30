/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_WRK_Workflow_HMR_XTK.hpp
 *
 */

#pragma once

#include "cl_WRK_Workflow.hpp"
#include "cl_WRK_Reinitialize_Performer.hpp"
#include <memory>
#include "cl_OPT_Criteria_Interface.hpp"
#include "moris_typedefs.hpp"    //MRS/COR/src
#include "cl_Vector.hpp"

#include "cl_Matrix.hpp"
#include "linalg_typedefs.hpp"
#include "cl_MTK_Enums.hpp"
#include "cl_Communication_Tools.hpp"

namespace xtk
{
    class Model;
}

namespace moris
{
    class Library_IO;
    //------------------------------------------------------------------------------
    namespace hmr
    {
        class HMR;
    }
    namespace mtk
    {
        class Mesh_Manager;
    }
    namespace ge
    {
        class GEN_Geometry_Engine;
    }
    namespace mdl
    {
        class Model;
    }
    namespace opt
    {
        class Manager;
    }

    namespace wrk
    {
        class Performer_Manager;
        class TD_Design_Operator;
        //------------------------------------------------------------------------------
        // Naming convention here means the background mesh is constructed by HMR and the integration mesh is constructed by XTK
        class Workflow_HMR_XTK : public Workflow
        {
          private:
            /// Flag to track that SDF reinit has triggered NANs and coefficients are pending
            bool mSDFReinitPending = false;
            
            /// Flag to skip SDF reinit on the first iteration after restart
            bool mSkipNextSDFReinit = false;

            /// Flag to track that the one-time start-of-run SDF initialization has fired
            bool mSDFInitialized = false;

            /// Flag to permanently disable SDF reinit once it has weaned off (design converged)
            bool mSDFWeanedOff = false;

            /// sdf_reinit_mode "user_function": the reinitialization schedule requested the current optimizer restart, so
            /// initialize() replaces the design's ADVs by the deck function's result before the mesh and GEN are rebuilt
            bool mUserReinitPending = false;

            /// optimization iteration (criteria evaluations so far) of the evaluation that requested it
            uint mUserReinitIteration = 0;

            /// user_function reinitializations applied so far (log only)
            uint mUserReinitCount = 0;

            /// Whether the MDL fields (e.g. an error indicator) were computed on the current mesh: set by a forward
            /// solve, cleared by a remesh. A remesh requested before any solve on the new mesh (XTK failed) must not
            /// refine on them (MB-033).
            bool mMDLFieldsOnCurrentMesh = false;

            /// Design variables (ADVs) captured at the previous scheduled reinit, used to measure
            /// the design-variable change between reinits for the wean-off decision
            Vector< real > mPrevReinitADVs;

            /// in-place taper over accepted iterates (created from the reinit performer's parameters on first use)
            std::unique_ptr< SDF_Wean_Monitor > mWeanMonitor;

            /// topological-derivative design operator (MORISGENERAL sublist TD_OPERATOR), null if the sublist is not set
            std::shared_ptr< TD_Design_Operator > mTDDesignOperator;
            /// MB-089: the ADVs the current background mesh was refined for (GEN refinement), set by initialize()
            Vector< real > mRefinedForADVs;

            /// MB-089: per geometry, the hidden-edge count of the XTK geometry resolution check on the first cut after the
            /// last (re)refinement (on the mesh refined for the design it was cut with); empty until that cut
            Vector< uint > mRedetectBaselineEdges;

            /// MB-087 / MB-089: evaluations in which perform() redid the GEN refinement on the current design
            uint mNumRefinementRedos = 0;

            /**
             * Errors if any GEN design uses discretization_mode = "additive" while HMR remeshing or level-set
             * reinitialization is active (the additive field split cannot be remapped).
             */
            void check_additive_discretization_compatibility();

            /**
             * Whether GEN refines the decomposition mesh (any geometry with number_of_refinements > 0). Then a design
             * whose interface leaves the refined band can be meshed again by redoing the GEN refinement on the current
             * ADVs (refine_hmr_on_current_design()), without a remeshing performer.
             */
            bool gen_refines_mesh();

            /**
             * Builds a new HMR mesh from the HMR parameter list (uniform initial refinement, then the GEN-driven
             * refinement, incl. the MB-084 sub-cell feature refinement, on GEN's CURRENT ADVs) and replaces the HMR
             * performer and the HMR mesh manager with it. Used when the design moved its interface out of the band
             * refined for an earlier design, and no remeshing performer is set up.
             */
            void refine_hmr_on_current_design();

            /**
             * MB-086: with an OPT restart file, gives GEN the file's primitive ADVs before the initial GEN-driven
             * refinement, so the initial mesh is refined around the restart design and not the deck's seed.
             * No-op without a restart file, without GEN refinement, or when the ADVs are distributed already.
             */
            void apply_restart_advs_before_refinement();

            /**
             * MB-089: per geometry, feature_refinement_redetect_edges (-1 = off). All -1 when no geometry asks for the
             * re-detection, when GEN does not refine the mesh, or when the ADVs are not all primitive (a redo of the
             * refinement needs a remeshing performer then).
             *
             * @param aNumADVs Number of ADVs of the design, the same on every processor (get_num_advs_on_all_procs())
             */
            Vector< sint > get_feature_redetect_thresholds( uint aNumADVs );

            /**
             * MB-097: the number of ADVs in aADVs on processor 0, on every processor. The full ADV vector exists on
             * processor 0 only (the other processors evaluate through opt::Algorithm::dummy_solve() with an empty vector,
             * GEN's get_advs() is empty there), so a decision that guards a collective (the redo of the GEN refinement,
             * the restart paths of initialize()) must not compare the local size. Collective: every processor calls it.
             */
            uint get_num_advs_on_all_procs( const Vector< real >& aADVs ) const;

            /**
             * MB-097: GEN's current ADVs, complete on every processor (processor 0's vector, broadcast): a GEN rebuilt
             * from its parameter list refines the mesh before the ADVs are distributed, on every processor, with its
             * primitive ADVs. Collective: every processor calls it.
             */
            Vector< real > get_current_advs_on_all_procs();

            /**
             * Background cells of the decomposition mesh on refinement level > 0, and all background cells (owned, summed
             * over processors): the size of the GEN refinement, for the MB-087 / MB-089 logs.
             */
            std::pair< uint, uint > count_refined_background_cells();

          public:
            //------------------------------------------------------------------------------
            /**
             * constructor
             */
            Workflow_HMR_XTK( wrk::Performer_Manager* aPerformerManager );

            //------------------------------------------------------------------------------
            /**
             * destructor
             */
            ~Workflow_HMR_XTK() override{};

            //------------------------------------------------------------------------------
            /**
             * Initializes the vectors of ADV values, lower bounds, and upper bounds
             */
            void initialize(
                    Vector< real >& aADVs,
                    Vector< real >& aLowerBounds,
                    Vector< real >& aUpperBounds,
                    Matrix< IdMat >& aIjklIDs ) override;

            //------------------------------------------------------------------------------
            /**
             * Gets the names of the ADVs that were created from design variables, which come first in the vector of ADVs
             */
            Vector< std::string > get_adv_names() override;

            //------------------------------------------------------------------------------
            /**
             * Gets the criteria values given a new set of ADVs
             *
             * @return vector of criteria
             */
            Vector< real > perform( Vector< real >& aNewADVs ) override;

            //------------------------------------------------------------------------------
            /**
             * SDF taper (in-place every-step mode): feeds the relative step ||aAccepted - aPrevious|| / ||aPrevious|| of
             * an accepted optimizer iterate to the wean monitor; weans the redistance off for the rest of the run once it
             * fires. Rank 0 (the optimizer's rank); perform() broadcasts the result. An empty aAccepted marks an iterate
             * accepted at the inner-loop cap (not a convergence sample: resets the run of small changes).
             */
            void notify_accepted_iterate( const Vector< real >& aPrevious, const Vector< real >& aAccepted ) override;

            /** false once the in-place redistance has been tapered off */
            bool is_reinit_active() const override
            {
                return !mSDFWeanedOff;
            }

            /** MB-087 / MB-089: evaluations in which perform() redid the GEN refinement on the current design */
            uint get_num_refinement_redos() const
            {
                return mNumRefinementRedos;
            }

            //------------------------------------------------------------------------------
            /**
             * Topological-derivative design operator (TD_OPERATOR sublist): the filtered topological derivative g~ of the
             * last evaluation, a full ADV vector (level-set coefficients at their ADV positions, zero elsewhere). Errors if
             * the sublist is not set or no evaluation has run. Rank 0 reads a cached vector; no collective call.
             */
            Vector< real > get_design_direction() override;

            /**
             * a^T M b with the B-spline mass matrix of the TD operator's design field (full ADV vectors)
             */
            real mass_inner_product( const Vector< real >& aFirst, const Vector< real >& aSecond ) override;

            /** the TD design operator, null if the TD_OPERATOR sublist is not set */
            std::shared_ptr< TD_Design_Operator >
            get_td_design_operator() const
            {
                return mTDDesignOperator;
            }

            //------------------------------------------------------------------------------
            /**
             * Gets the derivative of the criteria with respect to the advs
             *
             * @return matrix d(criteria)_i/d(adv)_j
             */
            Matrix< DDRMat > compute_dcriteria_dadv() override;

            //------------------------------------------------------------------------------
            /**
             * @brief Performs T-Matrix and MPC outputs (used for project work) if requested
             * by user.
             *
             * @param aMTKPerformer pointer to MTK Mesh_Manager
             * @param aXTKPerformer pointer to XTK_Model
             */
            bool
            output_T_matrices(
                    const std::shared_ptr< mtk::Mesh_Manager >& aMTKPerformer,
                    xtk::Model* const &                         aXTKPerformer );
        };
        //------------------------------------------------------------------------------
    }    // namespace wrk
} /* namespace moris */
