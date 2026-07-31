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
    Foam::dgPrimGradFieldCtext

Description
    dgPrimGradFieldCtext groups primitive-gradient DG fields and
    their additional registered gradient fields on the CPU side.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgPrimGradFieldCtext_H
#define Foam_dgPrimGradFieldCtext_H

#include "dgAdditionalFieldRegistry.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class dgPrimGradFieldCtext Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgPrimGradFieldCtext
 * \brief Non-owning CPU-side grouping of primitive-gradient DG fields
 *
 * \details
 * dgPrimGradFieldCtext binds the gradients of the primitive core
 * fields and stores any additional primitive-gradient fields in stable
 * registration order. The ID-checking \c registerField() overload keeps
 * gradient additional fields aligned with the corresponding primitive field.
 */
class dgPrimGradFieldCtext
{
private:

    /** Gradient of velocity */
    dgField<tensor>& U_;

    /** Gradient of temperature */
    dgField<vector>& T_;

    /** Gradient of pressure */
    dgField<vector>& p_;

    /** Additional primitive-gradient fields */
    dgAdditionalFieldRegistry additional_;

public:

    /** Construct from the core primitive-gradient fields. */
    dgPrimGradFieldCtext
    (
        dgField<tensor>& U,
        dgField<vector>& T,
        dgField<vector>& p
    )
    :
        U_(U),
        T_(T),
        p_(p),
        additional_()
    {}

    /** Construct and immediately register one scalar-gradient field. */
    dgPrimGradFieldCtext
    (
        dgField<tensor>& U,
        dgField<vector>& T,
        dgField<vector>& p,
        dgField<vector>& scalarGradient
    )
    :
        dgPrimGradFieldCtext(U, T, p)
    {
        registerField(scalarGradient);
    }

    /** Return the velocity-gradient field. */
    dgField<tensor>& U() const { return U_; }

    /** Return the temperature-gradient field. */
    dgField<vector>& T() const { return T_; }

    /** Return the pressure-gradient field. */
    dgField<vector>& p() const { return p_; }

    /**
     * \brief Register one additional primitive-gradient field
     * \return Stable context-local gradient field ID
     */
    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    /**
     * \brief Register a gradient field and verify ID parity with its source
     * primitive additional field
     * \param primitiveFieldId ID of the matching primitive field
     * \return Stable context-local gradient field ID
     */
    template<class Type>
    label registerField(const label primitiveFieldId, dgField<Type>& field)
    {
        const label gradientFieldId = additional_.registerField(field);

        if (gradientFieldId != primitiveFieldId)
        {
            FatalErrorInFunction
                << "Primitive-gradient field " << field.name()
                << " received ID " << gradientFieldId
                << " but its primitive field has ID " << primitiveFieldId
                << exit(FatalError);
        }

        return gradientFieldId;
    }

    /** Return the additional primitive-gradient registry. */
    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    /** Return a mutable additional primitive-gradient registry. */
    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }

    /** Synchronise the complete primitive-gradient state. */
    void synch() const
    {
        U_.synch();
        T_.synch();
        p_.synch();
        additional_.synch();
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
