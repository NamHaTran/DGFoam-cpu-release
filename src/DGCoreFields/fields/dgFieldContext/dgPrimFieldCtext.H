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
    Foam::dgPrimFieldCtext

Description
    dgPrimFieldCtext groups the primitive DG state fields and their
    additional registered fields on the CPU side.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgPrimFieldCtext_H
#define Foam_dgPrimFieldCtext_H

#include "dgAdditionalFieldRegistry.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Class dgPrimFieldCtext Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgPrimFieldCtext
 * \brief Non-owning CPU-side grouping of primitive DG state fields
 *
 * \details
 * dgPrimFieldCtext groups the primitive core fields \c rho, \c U,
 * \c T, and \c p together with any registered additional primitive fields.
 * Additional fields receive stable IDs in registration order.
 */
class dgPrimFieldCtext
{
private:

    /** Primitive density field */
    dgField<scalar>& rho_;

    /** Primitive velocity field */
    dgField<vector>& U_;

    /** Primitive temperature field */
    dgField<scalar>& T_;

    /** Primitive pressure field */
    dgField<scalar>& p_;

    /** Additional primitive fields */
    dgAdditionalFieldRegistry additional_;

public:

    /** Construct from the core primitive fields. */
    dgPrimFieldCtext
    (
        dgField<scalar>& rho,
        dgField<vector>& U,
        dgField<scalar>& T,
        dgField<scalar>& p
    )
    :
        rho_(rho),
        U_(U),
        T_(T),
        p_(p),
        additional_()
    {}

    /** Construct and immediately register one scalar additional field. */
    dgPrimFieldCtext
    (
        dgField<scalar>& rho,
        dgField<vector>& U,
        dgField<scalar>& T,
        dgField<scalar>& p,
        dgField<scalar>& scalarField
    )
    :
        dgPrimFieldCtext(rho, U, T, p)
    {
        registerField(scalarField);
    }

    /** Return the density field. */
    dgField<scalar>& rho() const { return rho_; }

    /** Return the velocity field. */
    dgField<vector>& U() const { return U_; }

    /** Return the temperature field. */
    dgField<scalar>& T() const { return T_; }

    /** Return the pressure field. */
    dgField<scalar>& p() const { return p_; }

    /**
     * \brief Register one additional primitive field
     * \return Stable context-local field ID
     */
    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    /** Return the additional primitive-field registry. */
    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    /** Return a mutable additional primitive-field registry. */
    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    /** Synchronise the complete primitive state and additional fields. */
    void synch() const
    {
        rho_.synch();
        U_.synch();
        T_.synch();
        p_.synch();
        additional_.synch();
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
