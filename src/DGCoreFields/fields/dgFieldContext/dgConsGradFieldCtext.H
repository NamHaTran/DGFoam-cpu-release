/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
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
    along with DGFoam.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::dgConsGradFieldCtext

Description
    dgConsGradFieldCtext groups conservative-gradient DG fields
    and their additional registered gradient fields on the CPU side.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgConsGradFieldCtext_H
#define Foam_dgConsGradFieldCtext_H

#include "dgAdditionalFieldRegistry.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
           Class dgConsGradFieldCtext Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgConsGradFieldCtext
 * \brief Non-owning CPU-side grouping of conservative-gradient DG fields
 *
 * \details
 * dgConsGradFieldCtext binds the gradient counterparts of the
 * conservative core fields and maintains additional gradient fields in stable
 * registration order. One overload of \c registerField() enforces ID parity
 * with the matching conservative additional field.
 */
class dgConsGradFieldCtext
{
private:

    /** Gradient of density */
    dgField<vector>& rho_;

    /** Gradient of momentum */
    dgField<tensor>& rhoU_;

    /** Gradient of total energy */
    dgField<vector>& E_;

    /** Additional conservative-gradient fields */
    dgAdditionalFieldRegistry additional_;

public:

    /** Construct from the core conservative-gradient fields. */
    dgConsGradFieldCtext
    (
        dgField<vector>& rho,
        dgField<tensor>& rhoU,
        dgField<vector>& E
    )
    :
        rho_(rho),
        rhoU_(rhoU),
        E_(E),
        additional_()
    {}

    /** Construct and immediately register one scalar-gradient field. */
    dgConsGradFieldCtext
    (
        dgField<vector>& rho,
        dgField<tensor>& rhoU,
        dgField<vector>& E,
        dgField<vector>& scalarGradient
    )
    :
        dgConsGradFieldCtext(rho, rhoU, E)
    {
        registerField(scalarGradient);
    }

    /** Return the density-gradient field. */
    dgField<vector>& rho() const { return rho_; }

    /** Return the momentum-gradient field. */
    dgField<tensor>& rhoU() const { return rhoU_; }

    /** Return the energy-gradient field. */
    dgField<vector>& E() const { return E_; }

    /**
     * \brief Register one additional conservative-gradient field
     * \return Stable context-local gradient field ID
     */
    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    /**
     * \brief Register a gradient field and verify ID parity with its source
     * conservative additional field
     * \param conservativeFieldId ID of the matching conservative field
     * \return Stable context-local gradient field ID
     */
    template<class Type>
    label registerField(const label conservativeFieldId, dgField<Type>& field)
    {
        const label gradientFieldId = additional_.registerField(field);

        if (gradientFieldId != conservativeFieldId)
        {
            FatalErrorInFunction
                << "Gradient field " << field.name() << " received ID "
                << gradientFieldId << " but its conservative field has ID "
                << conservativeFieldId << exit(FatalError);
        }

        return gradientFieldId;
    }

    /** Return the additional conservative-gradient registry. */
    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    /** Return a mutable additional conservative-gradient registry. */
    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    /** Synchronise the complete conservative-gradient state. */
    void synch() const
    {
        rho_.synch();
        rhoU_.synch();
        E_.synch();
        additional_.synch();
    }

    /**
     * \brief Interpolate all conservative-gradient fields for one cell
     * \param cellI Cell index to rebuild
     */
    void interpolateFromDof(const label cellI) const
    {
        rho_.interpolateFromDof(cellI);
        rhoU_.interpolateFromDof(cellI);
        E_.interpolateFromDof(cellI);
        additional_.interpolateFromDof(cellI);
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
