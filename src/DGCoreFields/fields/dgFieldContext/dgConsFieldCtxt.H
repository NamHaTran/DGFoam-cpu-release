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
    Foam::dgConsFieldCtxt

Description
    dgConsFieldCtxt groups the conservative DG state fields and
    their additional registered fields on the CPU side.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgConsFieldCtxt_H
#define Foam_dgConsFieldCtxt_H

#include "dgAdditionalFieldRegistry.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class dgConsFieldCtxt Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgConsFieldCtxt
 * \brief Non-owning CPU-side grouping of conservative DG state fields
 *
 * \details
 * dgConsFieldCtxt binds the core conservative fields
 * \c rho, \c rhoU, and \c E together with a registry of additional fields.
 * Additional fields are assigned stable context-local IDs in registration
 * order.
 *
 * Core field names are reserved and cannot be re-registered as additional
 * fields.
 */
class dgConsFieldCtxt
{
private:

    /** Conservative density field */
    dgField<scalar>& rho_;

    /** Conservative momentum field */
    dgField<vector>& rhoU_;

    /** Conservative total-energy field */
    dgField<scalar>& E_;

    /** Additional conservative fields in stable registration order */
    dgAdditionalFieldRegistry additional_;

public:

    /**
     * \brief Construct from the core conservative fields
     */
    dgConsFieldCtxt
    (
        dgField<scalar>& rho,
        dgField<vector>& rhoU,
        dgField<scalar>& E
    )
    :
        rho_(rho),
        rhoU_(rhoU),
        E_(E),
        additional_()
    {}

    /**
     * \brief Construct and immediately register one scalar additional field
     */
    dgConsFieldCtxt
    (
        dgField<scalar>& rho,
        dgField<vector>& rhoU,
        dgField<scalar>& E,
        dgField<scalar>& scalarField
    )
    :
        dgConsFieldCtxt(rho, rhoU, E)
    {
        registerField(scalarField);
    }

    /** Return the density field. */
    dgField<scalar>& rho() const { return rho_; }

    /** Return the momentum field. */
    dgField<vector>& rhoU() const { return rhoU_; }

    /** Return the total-energy field. */
    dgField<scalar>& E() const { return E_; }

    /**
     * \brief Register one additional conservative field
     * \return Stable context-local field ID
     */
    template<class Type>
    label registerField(dgField<Type>& field)
    {
        if
        (
            field.name() == rho_.name()
         || field.name() == rhoU_.name()
         || field.name() == E_.name()
        )
        {
            FatalErrorInFunction
                << "Core conservative field " << field.name()
                << " cannot also be registered as an additional field"
                << exit(FatalError);
        }

        return additional_.registerField(field);
    }

    /** Return the additional conservative-field registry. */
    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    /** Return a mutable additional conservative-field registry. */
    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    /** Synchronise the complete conservative state and additional fields. */
    void synch() const
    {
        rho_.synch();
        rhoU_.synch();
        E_.synch();
        additional_.synch();
    }

    /**
     * \brief Interpolate all conservative fields from DoF storage for one cell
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
