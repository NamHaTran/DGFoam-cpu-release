/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    DGFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::dgField

Description
    Discontinuous Galerkin field container.

    Stores degrees of freedom (DoF) and corresponding GaussField
    representations for all cells in the mesh.

SourceFiles
    dgField.C
    dgFieldI.H

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgField_H
#define Foam_dgField_H

#include "regIOobject.H"
#include "dimensionSet.H"
#include "cellDof.H"
#include "dofField.H"
#include "GaussField.H"
#include "dgGeomMesh.H"
#include "dgGeneralBoundaryManager.H"
#include "tensor.H"

namespace Foam
{

template<class Type>
class dgProcessorBoundaryManager;

/*---------------------------------------------------------------------------*\
                          Class dgField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgField
 * \brief DG field storing DoFs and Gauss-point values
 *
 * \tparam Type Field value type (e.g. scalar, vector, tensor)
 *
 * \details
 * dgField represents a field discretized using the Discontinuous
 * Galerkin method over the entire mesh.
 *
 * The class stores:
 * - Degrees of freedom (DoF) per cell via dofField<Type>
 * - Precomputed GaussField<Type> values for each cell
 *
 * A dgField may own a DoF field (primary DG variables) or act
 * as an auxiliary field without DoFs (derived quantities).
 *
 * The class derives from regIOobject to integrate with OpenFOAM
 * I/O and objectRegistry mechanisms.
 */
template<class Type>
class dgField
:
    public regIOobject
{
    private:

    //====================================================================//
    //                           Data members
    //====================================================================//

        /** \brief DG geometric mesh on which the field is defined. */
        const dgGeomMesh& mesh_;

        /** \brief Flag indicating whether the field is constructed with DoF storage. */
        bool hasDof_;

        /** \brief Optional DoF storage, null when the field is Gauss-value only. */
        autoPtr<dofField<Type>> dofPtr_;

        /** \brief Per-cell Gauss-point representation of the DG field. */
        List<GaussField<Type>> gaussFields_;

        /** \brief Whether to keep a persistent cell-average volField. */
        bool declareMeanField_;

        /** \brief Optional persistent cell-average volField owned by this field. */
        mutable autoPtr<GeometricField<Type, fvPatchField, volMesh>> meanFieldPtr_;

        /** \brief Dimensions of mean output only; unused by DG arithmetic. */
        dimensionSet meanDimensions_;

        /** \brief Whether to keep a persistent cell-centre FVM volField. */
        /* bool declareFVMField_; */

        /** \brief Optional persistent FVM volField written by this DG field. */
        /*
        mutable autoPtr<GeometricField<Type, fvPatchField, volMesh>>
            FVMFieldPtr_;
        */

        /**
         * Lazy processor-boundary synchronizer for this field.
         *
         * Allocated on first synch() call so call sites can simply use
         * field.synch() without wiring an external manager everywhere.
         */
        autoPtr<dgProcessorBoundaryManager<Type>> procSyncPtr_;

        /**
         * \brief Build a temporary volField containing cell-average values.
         *
         * The returned field is used purely as an I/O adapter so DG fields can
         * be written in a ParaView-readable OpenFOAM volume-field format.
         */
        tmp<GeometricField<Type, fvPatchField, volMesh>> cellAverageVolField() const;

        /**
         * \brief Fill a volField with cell-average values from this DG field.
         *
         * \param avgField OpenFOAM volume field receiving the cell averages.
         */
        void updateMeanField
        (
            GeometricField<Type, fvPatchField, volMesh>& avgField
        ) const;

        /**
         * \brief Update one cell and its boundary-face values in a
         * cell-average volField.
         *
         * Physical boundary-face values are averaged using the face Gauss
         * weights and surface Jacobian. Processor faces receive the local
         * owner-cell mean, including when preparing field output.
         */
        void updateMeanFieldCell
        (
            GeometricField<Type, fvPatchField, volMesh>& avgField,
            const label cellI
        ) const;

        /**
         * \brief Fill the FVM volField from cell-centre and face DG values.
         *
         * Internal values use the cell-centre value. Processor-patch faces
         * use the mean of the two face-centre traces; other boundary faces
         * use the arithmetic mean of their middle Gauss-point values.
         */
        /* void updateFVMField() const; */

public:

    //- Runtime type information
    TypeName("dgField");

    //====================================================================//
    //                           Constructors
    //====================================================================//

        /**
         * \brief Construct a DG field on a DG geometric mesh.
         *
         * Optionally allocates DoF storage and initializes the corresponding
         * Gauss-field representation for every cell in the mesh.
         *
         * \param io OpenFOAM I/O descriptor for the field object.
         * \param mesh DG geometric mesh on which the field lives.
         * \param hasDof Set to \c true to allocate a DoF field, or \c false
         *     for Gauss-value-only fields.
         * \param declareMeanField Create a persistent cell-average volField.
         * \param allocateGauss Keep Gauss values for all cells; when false,
         *     only processor-adjacent cells retain communication storage.
         */
        dgField
        (
            const IOobject& io,
            const dgGeomMesh& mesh,
            bool hasDof = true,
            bool declareMeanField = false,
            bool /*declareFVMField*/ = false,
            bool allocateGauss = true
        );

        /**
         * \brief Construct with dimensions for the mean adapter only.
         *
         * DoF backing fields and Gauss values retain their existing numerical
         * representation. The constructor without dimensions uses dimless.
         *
         * \param io OpenFOAM I/O descriptor.
         * \param mesh DG geometric mesh.
         * \param meanDimensions Dimensions assigned only to mean volFields.
         * \param hasDof Allocate DoF storage.
         * \param declareMeanField Create a persistent mean volField.
         * \param allocateGauss Keep persistent Gauss values, except that
         *     processor-adjacent cells always retain their communication storage.
         */
        dgField
        (
            const IOobject& io,
            const dgGeomMesh& mesh,
            const dimensionSet& meanDimensions,
            bool hasDof = true,
            bool declareMeanField = false,
            bool /*declareFVMField*/ = false,
            bool allocateGauss = true
        );

        /** \brief Copy construction is disabled. */
        dgField(const dgField&) = delete;

        /** \brief Copy assignment is disabled. */
        dgField& operator=(const dgField&) = delete;

    //====================================================================//
    //                           Access
    //====================================================================//

        /** \brief Return true if this field currently owns DoF storage. */
        inline bool hasDof() const
        {
            return dofPtr_ != nullptr;
        }

        /**
         * \brief Return writable access to the DoF field.
         *
         * Fatal error if this field does not own DoF data.
         *
         * \return Reference to the owned DoF field.
         */
        inline dofField<Type>& dof()
        {
            if (!dofPtr_)
            {
                FatalErrorInFunction
                    << "Attempt to access non-existing DOF field"
                    << abort(FatalError);
            }
            return *dofPtr_;
        }

        /**
         * \brief Return read-only access to the DoF field.
         *
         * Fatal error if this field does not own DoF data.
         *
         * \return Const reference to the owned DoF field.
         */
        inline const dofField<Type>& dof() const
        {
            if (!dofPtr_)
            {
                FatalErrorInFunction
                    << "Attempt to access non-existing DOF field"
                    << abort(FatalError);
            }
            return *dofPtr_;
        }

        /** \brief Return writable access to all per-cell Gauss fields. */
        inline List<GaussField<Type>>& gaussFields()
        {
            return gaussFields_;
        }

        /** \brief Return read-only access to all per-cell Gauss fields. */
        inline const List<GaussField<Type>>& gaussFields() const
        {
            return gaussFields_;
        }

        /** \brief Return whether one cell retains persistent Gauss storage. */
        inline bool hasGaussStorage(const label cellI) const
        {
            return gaussFields_[cellI].cellID() >= 0;
        }

        /**
         * \brief Access stored values or interpolate a temporary from DoFs.
         * \param cellI Cell index whose polynomial is evaluated.
         * \return A borrowed stored field or an owned cell-local temporary.
         * Keep this handle alive while expressions reference its values.
         */
        tmp<GaussField<Type>> gaussField(const label cellI) const;

        /** \brief Return the number of cells covered by the DG field. */
        inline label nCells() const
        {
            return gaussFields_.size();
        }

        /**
         * \brief Return the mean value in one cell.
         *
         * \details
         * For fields with DoF storage, the zeroth DoF is returned.  For
         * Gauss-value-only fields, the mean is evaluated by volume quadrature
         * using the cell weights and physical-space Jacobian determinants.
         *
         * \param cellI Cell index.
         * \return Cell mean value.
         */
        Type mean(const label cellI) const;

        /** \brief Return the DG geometric mesh on which the field is defined. */
        inline const dgGeomMesh& dgMesh() const
        {
            return mesh_;
        }

        /** \brief Return the registered object name of the field. */
        inline const word& name() const
        {
            return regIOobject::name();
        }

        /** \brief Return true if this field owns a persistent mean volField. */
        inline bool hasMeanField() const
        {
            return meanFieldPtr_.valid();
        }

        /** \brief Return the mean adapter name, distinct from the DG object. */
        inline word meanFieldName() const
        {
            return name() + "_Mean";
        }

        /** \brief Return stored mean dimensions, without affecting DG values. */
        inline const dimensionSet& meanDimensions() const
        {
            return meanDimensions_;
        }

        /**
         * \brief Refresh a present mean adapter and exchange coupled patches.
         *
         * Call collectively in the same field order on all ranks, outside
         * cell loops. Physical boundary Gauss values must already be current.
         */
        void syncMeanField() const;

        /** \brief Refresh registered mean adapters in sorted field order. */
        static void syncMeanFields(const objectRegistry& registry);

        /**
         * \brief Return the persistent mean volField, updating values first.
         *
         * Fatal error if the field was constructed without declareMeanField.
         * This is a local refresh; use syncMeanField() collectively before
         * function objects require coupled-patch values.
         */
        const GeometricField<Type, fvPatchField, volMesh>& meanField() const;

        /**
         * \brief Update the persistent mean volField owned by this DG field.
         *
         * Fatal error if the field was constructed without declareMeanField.
         */
        void updateMeanField() const;

        /**
         * \brief Update one persistent mean-field cell if this field owns one.
         *
         * This is a no-op when declareMeanField was false.
         * Coupled-patch communication is deferred to syncMeanField().
         */
        void updateMeanFieldCellIfPresent(const label cellI) const;

        /**
         * \brief Interpolate one cell from DOFs and refresh its mean value.
         */
        void interpolateFromDof(const label cellI);

        /**
         * \brief Rebuild one cell's DOF storage from its backing volFields.
         */
        void updateCellDof(const label cellI);

        /**
         * \brief Replace one cell GaussField and refresh its mean value.
         */
        void setGaussField
        (
            const label cellI,
            const GaussField<Type>& field
        );

        /**
         * \brief Synchronize processor-boundary data for this DG field.
         *
         * On parallel runs this updates processor-face plus states and
         * buffered neighbour DoFs so downstream DG operators can consume a
         * consistent interface state via a simple field-local API.
         */
        void synch();

        /**
         * \brief Access neighbour DoFs for one face of one cell.
         *
         * This helper hides whether the neighbour is local (internal face)
         * or comes from a processor-face synchronization buffer.
         *
         * \param cellID Owner cell index.
         * \param localFaceI Local face index inside the owner cell.
         * \return Read-only neighbour cell DoF data for that face.
         */
        inline const cellDof<Type>& neighbourCellDof
        (
            const label cellID,
            const label localFaceI
        ) const
        {
            if (cellID < 0 || cellID >= gaussFields_.size())
            {
                FatalErrorInFunction
                    << "Cell index " << cellID << " is out of range [0, "
                    << gaussFields_.size() - 1 << ']'
                    << abort(FatalError);
            }

            return gaussFields_[cellID].neighbourCellDof(localFaceI);
        }

    //====================================================================//
    //                              I/O
    //====================================================================//

        /**
         * \brief Write the field data payload to a stream.
         *
         * \param os Output stream receiving the serialized data.
         * \return True if the write succeeds.
         */
        bool writeData(Ostream& os) const;

        /**
         * \brief Write this DG field as a standard OpenFOAM volField.
         *
         * This overrides regIOobject writing so the on-disk file header matches
         * `volScalarField`/`volVectorField` etc, which ParaView can read.
         */
        bool writeObject
        (
            IOstreamOption streamOpt,
            const bool writeOnProc
        ) const override;

    //====================================================================//
    //                           Assignment
    //====================================================================//

        /**
         * \brief Assign a uniform value to all Gauss fields.
         *
         * \param value Uniform value assigned at every stored Gauss location.
         * \return Reference to this field.
         */
        dgField<Type>& operator=(const Type& value);
};

} // End namespace Foam

#include "dgFieldI.H"

#endif

// ************************************************************************* //
