/*
 * Copyright (c) 2022 University of Colorado
 * Licensed under the MIT license. See LICENSE.txt file in the MORIS root for details.
 *
 *------------------------------------------------------------------------------------
 *
 * cl_GEN_Field.hpp
 *
 */

#pragma once

#include "cl_GEN_ADV_Handler.hpp"
#include "cl_GEN_Node_Manager.hpp"
#include "cl_MTK_Field.hpp"

/**
 * \def ADV_ARG_TYPES
 * All the ADV arguments to a field
 */
#define ADV_ARG_TYPES Vector< real >&aADVs, const Vector< uint >&aFieldVariableIndices, const Vector< uint >&aADVIndices, const Vector< real >&aConstants, const std::string &aName = ""

/**
 * \def ADV_ARGS
 * Just the ADV arguments a field receives, to pass to the base constructor
 */
#define ADV_ARGS aADVs, aFieldVariableIndices, aADVIndices, aConstants, aName

/**
 * \def VARIABLE_CHECK( num_variables )
 * Generates a moris error that checks that the number of variables passed to a field is correct. This should be called in most child field constructors.
 */
#define VARIABLE_CHECK( num_variables ) MORIS_ERROR( aFieldVariableIndices.size() + aConstants.size() == num_variables, \
        "A GEN %s must be created with a total of exactly %d variables (ADVs + constants)",                             \
        __FUNCTION__,                                                                                                   \
        num_variables )

namespace moris::mtk
{
    class Mesh;
}

namespace moris::gen
{
    // Forward declare derived node
    class Derived_Node;
    class Field_Evaluation_Log;

    class Field
    {
      protected:
        ADV_Handler      mADVHandler;
        Matrix< DDRMat > mSensitivities;

        // diagnostic log of this field's evaluations (log_field_evaluations); nullptr = off
        std::shared_ptr< Field_Evaluation_Log > mEvaluationLog;

      private:
        std::string        mName;
        inline static uint mCount = 0;

      public:
        // FIXME this is only used for Field_Analytic, this should be removed when refinement is done through a proper interface
        mtk::Mesh_Pair     mMeshPairForAnalytic = mtk::Mesh_Pair( nullptr, nullptr );
        static inline uint gDiscretizationIndex = 0;

        /**
         * Constructor using pointers to ADVs for variable evaluations. NOTE this will be removed
         *
         * @param aADVs ADV vector
         * @param aFieldVariableIndices Indices of field variables to be filled by the ADVs
         * @param aADVIndices The indices of the ADV vector to fill in the field variables
         * @param aConstants The constant field variables not filled by ADVs
         * @param aName Name of this field
         */
        Field( Vector< real >&        aADVs,
                const Vector< uint >& aFieldVariableIndices,
                const Vector< uint >& aADVIndices,
                const Vector< real >& aConstants,
                std::string           aName );

        /**
         * Constructor using created ADVs.
         *
         * @param aADVs The parameters that define this field and may be changed as a part of a design
         * @param aName Name of this field
         */
        Field( const Vector< ADV >& aADVs,
                std::string         aName );

        /**
         * Constructor that sets all field variables as consecutive ADVs. Assumes the use of distributed ADVs.
         *
         * @param aFieldVariableIndices Field variable indices for assigning the shared ADV IDs
         * @param aSharedADVIds Shared ADV IDs needed for this field
         */
        Field( const Vector< sint >& aSharedADVIds,
                std::string          aName );

        /**
         * Copy constructor with replacement variables for new constants.
         *
         * @param aCopy Analytic field to copy
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         */
        Field( const Field&           aCopy,
                const Vector< uint >& aReplaceVariables,
                const Vector< real >& aNewConstants );

        /**
         * Destructor
         */
        virtual ~Field() = default;

        /**
         * Whether this field records its evaluations in an attached Field_Evaluation_Log (analytic fields).
         *
         * @return false for fields that do not support the log
         */
        virtual bool supports_evaluation_log() const
        {
            return false;
        }

        /**
         * Attaches a diagnostic log of this field's evaluations (nullptr detaches it).
         *
         * @param aLog Evaluation log
         */
        void set_evaluation_log( std::shared_ptr< Field_Evaluation_Log > aLog )
        {
            mEvaluationLog = std::move( aLog );
        }

        /**
         * Gets the attached evaluation log (nullptr if none).
         */
        const std::shared_ptr< Field_Evaluation_Log >& get_evaluation_log() const
        {
            return mEvaluationLog;
        }

        /**
         * Copies the current field into a shared pointer with replacement variables for new constants.
         * Right now, the only practical use for this is to translate analytic field, so the default
         * implementation for discrete fields does not copy. This can be changed in the future.
         *
         * @param aReplaceVariables Variable indices to replace
         * @param aNewConstants New constants
         * @return Shared pointer to copied field
         */
        virtual std::shared_ptr< Field > copy(
                const Vector< uint >& aReplaceVariables,
                const Vector< real >& aNewConstants );

        /**
         * Sets the ADVs and grabs the field variables needed from the ADV vector
         *
         * @tparam Vector_Type Type of vector where ADVs are stored
         * @param aADVs ADVs
         */
        template< typename Vector_Type >
        void set_advs( Vector_Type& aADVs )
        {
            mADVHandler.set_advs( aADVs );
        }

        /**
         * Sets distributed ADVs. Fields which depend on other fields need to pass these on.
         *
         * @param aADVs Distributed ADVs
         */
        virtual void set_advs( sol::Dist_Vector* aADVs )
        {
            mADVHandler.set_advs( aADVs );
        }

        /**
         * Imports the local ADVs required from the full owned ADV distributed vector.
         *
         * @param aOwnedADVs Full owned distributed ADV vector
         */
        virtual void import_advs( sol::Dist_Vector* aOwnedADVs );

        /**
         * Gets the number of reference coordinates this field has.
         *
         * @return Number of reference coordinates
         */
        virtual uint get_number_of_reference_coordinates();

        /**
         * Given a node index or coordinate, returns the field value.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Vector of coordinate values
         * @return Field value
         */
        virtual real get_field_value(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates ) = 0;

        /**
         * Gets a field value of a derived node.
         *
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         * @return Field value
         */
        virtual real get_field_value(
                const Derived_Node& aDerivedNode,
                const Node_Manager& aNodeManager ) = 0;

        /**
         * Splits the value at a derived node into contributions of fields which are either evaluated exactly at the node, or
         * interpolated from its locators. How the value follows a moving node is different for both.
         *
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         * @param aWeight Weight of this field
         * @param aContributions Fields with their weights to append to
         */
        virtual void append_contributing_fields(
                const Derived_Node&                  aDerivedNode,
                const Node_Manager&                  aNodeManager,
                real                                 aWeight,
                Vector< std::pair< Field*, real > >& aContributions );

        /**
         * Whether derived-node values of this field are evaluated exactly at the node coordinates (an analytic field)
         * rather than interpolated from background-node values. Only such a field can change sign inside a background
         * cell while every corner value keeps one sign (MB-031). Default: false (interpolated).
         *
         * @return If derived-node values are exact point evaluations
         */
        virtual bool has_exact_derived_node_values() const;

        /**
         * Whether the derived-node values of this field are interpolated from the values at the background nodes. Such a field
         * cannot change sign inside a background cell while all corner values keep one sign. The minimum of interpolated
         * fields is neither exact nor interpolated, and can change sign. Default: every field without exact values.
         *
         * @return If derived-node values are interpolated from background-node values of this field
         */
        virtual bool interpolates_derived_node_values() const;

        /**
         * Evaluates the field at an arbitrary point that is not (yet) a node. Only valid for fields that have exact
         * derived-node values (see has_exact_derived_node_values()); the value is the one a derived node at this point
         * would get.
         *
         * @param aCoordinates Point coordinates
         * @return Field value
         */
        virtual real get_field_value_at_point( const Matrix< DDRMat >& aCoordinates );

        /**
         * Gets the thickness of the thinnest wall or gap that a line passes through completely. Default: nothing is found.
         *
         * @param aStart Coordinates of the start of the line
         * @param aEnd Coordinates of the end of the line
         * @return Length of the line between both sides of the wall or gap, or MORIS_REAL_MAX if there is none
         */
        virtual real get_thinnest_feature(
                const Matrix< DDRMat >& aStart,
                const Matrix< DDRMat >& aEnd );

        /**
         * Gets the number of smooth faces of this field. The zero isocontour of a field like the minimum of two others, or the
         * distance to a box, consists of several smooth faces that meet in sharp edges. Away from those edges, the field
         * follows one face. A field with just one face (the default) has no sharp edges.
         *
         * @return Number of faces, including the faces of fields which this field depends on
         */
        virtual uint get_num_faces() const;

        /**
         * Gets the face that this field follows at a point. Only valid for fields that have exact derived-node values.
         *
         * @param aCoordinates Point coordinates
         * @return Face index
         */
        uint get_active_face( const Matrix< DDRMat >& aCoordinates );

        /**
         * Gets the faces that this field follows at a point, within a tolerance. Only valid for fields that have exact
         * derived-node values.
         *
         * @param aCoordinates Point coordinates
         * @param aTolerance Largest difference between the values of the faces
         * @return Face indices, starting with the one that the field follows if there is a tie
         */
        virtual Vector< uint > get_active_faces(
                const Matrix< DDRMat >& aCoordinates,
                real                    aTolerance );

        /**
         * Evaluates one face, which continues smoothly beyond its edges.
         *
         * @param aFace Face index
         * @param aCoordinates Point coordinates
         * @return Value of the face, negative on the same side as the field
         */
        virtual real get_face_value(
                uint                    aFace,
                const Matrix< DDRMat >& aCoordinates );

        /**
         * Appends the derivatives of one face with respect to its ADVs, in the order of append_face_adv_ids().
         *
         * @param aFace Face index
         * @param aCoordinates Point coordinates
         * @param aWeight Factor to apply to the derivatives
         * @param aSensitivities Row of derivatives to append to
         */
        virtual void append_face_dfield_dadvs(
                uint                    aFace,
                const Matrix< DDRMat >& aCoordinates,
                real                    aWeight,
                Matrix< DDRMat >&       aSensitivities );

        /**
         * Appends the IDs of the ADVs that determine one face.
         *
         * @param aFace Face index
         * @param aCoordinates Point coordinates
         * @param aDeterminingADVIDs IDs to append to
         */
        virtual void append_face_adv_ids(
                uint                    aFace,
                const Matrix< DDRMat >& aCoordinates,
                Vector< sint >&         aDeterminingADVIDs );

        /**
         * Gets whether two faces can meet in a sharp edge or point.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @return If a crease between these faces is defined
         */
        virtual bool has_crease(
                uint aFirstFace,
                uint aSecondFace ) const;

        /**
         * Evaluates the crease between two faces. Its zero isocontour is a smooth surface that contains the sharp edge
         * and separates the region of the first face from the region of the second one. The default is the difference of the
         * faces.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @param aCoordinates Point coordinates
         * @return Crease value
         */
        virtual real get_crease_value(
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCoordinates );

        /**
         * Appends the derivatives of a crease with respect to its ADVs, in the order of append_crease_adv_ids().
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @param aCoordinates Point coordinates
         * @param aWeight Factor to apply to the derivatives
         * @param aSensitivities Row of derivatives to append to
         */
        virtual void append_crease_dfield_dadvs(
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCoordinates,
                real                    aWeight,
                Matrix< DDRMat >&       aSensitivities );

        /**
         * Appends the IDs of the ADVs that determine a crease.
         *
         * @param aFirstFace Face index
         * @param aSecondFace Face index
         * @param aCoordinates Point coordinates
         * @param aDeterminingADVIDs IDs to append to
         */
        virtual void append_crease_adv_ids(
                uint                    aFirstFace,
                uint                    aSecondFace,
                const Matrix< DDRMat >& aCoordinates,
                Vector< sint >&         aDeterminingADVIDs );

        /**
         * Appends every field whose creases have to be resolved to resolve the edges of this field, in the order in which this has
         * to happen. This is the field itself if it has several faces, after any fields with sharp edges of their own which
         * it blends into one face.
         *
         * @param aCreasedFields Fields to append to, each with the factor from a change of its value to one of this field
         */
        virtual void append_creased_fields( Vector< std::pair< Field*, real > >& aCreasedFields );

        /**
         * Gets an interpolated field value based on given basis nodes.
         *
         * @param aBasisNodes Basis nodes of a derived node
         * @return Field value
         */
        real get_interpolated_field_value(
                const Vector< Basis_Node >& aBasisNodes,
                const Node_Manager&         aNodeManager );

        /**
         * Given a node index or coordinates, returns a vector of the field derivatives with respect to its ADVs.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Vector of coordinate values
         * @return d(field value)/d(ADV_j)
         */
        virtual const Matrix< DDRMat >& get_dfield_dadvs(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates ) = 0;

        /**
         * Gets a vector of the field derivatives with respect to ADVs of a derived node.
         *
         * @param aSensitivities Sensitivities to fill for the given derived node
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         */
        virtual void get_dfield_dadvs(
                Matrix< DDRMat >&   aSensitivities,
                const Derived_Node& aDerivedNode,
                const Node_Manager& aNodeManager ) = 0;

        /**
         * Interpolates the field derivatives with respect to ADVs based on given basis nodes.
         *
         * @param aInterpolatedSensitivities Appended d(field value)/d(ADV_j)
         * @param aBasisNodes Basis nodes of a derived node
         */
        void append_interpolated_dfield_dadvs(
                Matrix< DDRMat >&           aInterpolatedSensitivities,
                const Vector< Basis_Node >& aBasisNodes,
                const Node_Manager&         aNodeManager,
                real                        aBasisFactor = 1.0 );

        /**
         * Gets the IDs of ADVs that this field depends on for evaluations.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Node coordinates
         * @return Determining ADV IDs at this node
         */
        virtual Vector< sint > get_determining_adv_ids(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates );

        /**
         * Gets the global ADV IDs of every coefficient/parameter this field owns, in coefficient
         * order (for a discretized B-spline field, the per-coefficient design-variable IDs). Used
         * to write reinitialized coefficients into the correct slice of the global ADV vector
         * without disturbing other designs' ADVs or PDVs.
         *
         * @return Determining ADV IDs of this field's coefficients
         */
        virtual Vector< sint > get_coefficient_adv_ids()
        {
            return mADVHandler.get_determining_adv_ids();
        }

        /**
         * Gets the IDs of ADVs that this field depends on for evaluations at a derived node.
         *
         * @param aDeterminingADVIDs Determining ADV IDs to fill for the given derived node
         * @param aDerivedNode Derived node
         * @param aNodeManager Node manager
         */
        virtual void get_determining_adv_ids(
                Vector< sint >&     aDeterminingADVIDs,
                const Derived_Node& aDerivedNode,
                const Node_Manager& aNodeManager );

        /**
         * Gets the interpolated IDs of ADVs that this field depends on given basis nodes.
         *
         * @param aInterpolatedADVIDs Appended determining ADV IDs
         * @param aBasisNodes Basis nodes of a derived node
         */
        void append_interpolated_determining_adv_ids(
                Vector< sint >&             aInterpolatedADVIDs,
                const Vector< Basis_Node >& aBasisNodes,
                const Node_Manager&         aNodeManager );

        /**
         * Given a node index or coordinates, returns a vector of the field derivatives with respect to the nodal
         * coordinates.
         *
         * @param aNodeIndex Node index
         * @param aCoordinates Vector of coordinate values
         * @param aSensitivities Sensitivities to be filled with d(field value)/d(coordinate_j)
         */
        virtual void get_dfield_dcoordinates(
                uint                    aNodeIndex,
                const Matrix< DDRMat >& aCoordinates,
                Matrix< DDRMat >&       aSensitivities ) = 0;

        /**
         * Gets if this manager has ADVs (at least one non-constant parameter)
         *
         * @return if this manager has ADVs
         */
        virtual bool has_advs();

        /**
         * Updates the potential dependencies of this field. By default does nothing.
         *
         * @param aUpdatedFields Other fields that this field may depend on.
         */
        virtual void update_dependencies( const Vector< std::shared_ptr< Field > >& aUpdatedFields );

        /**
         * Resets all nodal information, including child nodes. This should be called when a new XTK mesh is being
         * created.
         */
        virtual void reset_nodal_data( mtk::Interpolation_Mesh* aMesh );

        /**
         * Gets the name of this field
         *
         * @return Name
         */
        std::string get_name();

        /**
         * Gets an MTK field, if this field needs to be remapped to a new mesh
         *
         * @return MTK field
         */
        virtual std::shared_ptr< mtk::Field > get_mtk_field() = 0;

      protected:
        /**
         * Appends a weighted row of derivatives to another one.
         *
         * @param aRow Row to append
         * @param aWeight Factor to apply to the row
         * @param aSensitivities Row of derivatives to append to
         */
        static void append_weighted_row(
                const Matrix< DDRMat >& aRow,
                real                    aWeight,
                Matrix< DDRMat >&       aSensitivities );

        /**
         * Creates an MTK field based on this field on a given mesh. Should only need to be called by discrete fields.
         *
         * @param aMesh Mesh pointer
         * @return MTK field
         */
        std::shared_ptr< mtk::Field > create_mtk_field( const mtk::Mesh_Pair& aMeshPair );

      private:
        /**
         * Checks that a unique name has been given, and if not assigns a default name
         */
        void verify_name();
    };
}    // namespace moris::gen
