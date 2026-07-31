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
    Foam::dgThermoFieldCtext

Description
    dgThermoFieldCtext groups thermophysical DG fields and their
    additional registered fields on the CPU side.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgThermoFieldCtext_H
#define Foam_dgThermoFieldCtext_H

#include "dgAdditionalFieldRegistry.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Class dgThermoFieldCtext Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgThermoFieldCtext
 * \brief Non-owning CPU-side grouping of thermophysical DG fields
 *
 * \details
 * dgThermoFieldCtext groups thermodynamic and transport fields
 * derived from the primitive or conservative state and provides stable-order
 * registration for any additional thermophysical fields.
 */
class dgThermoFieldCtext
{
private:

    /** Sensible enthalpy or internal-energy-like thermodynamic field */
    dgField<scalar>& he_;

    /** Speed-of-sound field */
    dgField<scalar>& a_;

    /** Dynamic-viscosity field */
    dgField<scalar>& mu_;

    /** Thermal-conductivity field */
    dgField<scalar>& kappa_;

    /** Additional thermophysical fields */
    dgAdditionalFieldRegistry additional_;

public:

    /** Construct from the core thermophysical fields. */
    dgThermoFieldCtext
    (
        dgField<scalar>& he,
        dgField<scalar>& a,
        dgField<scalar>& mu,
        dgField<scalar>& kappa
    )
    :
        he_(he),
        a_(a),
        mu_(mu),
        kappa_(kappa),
        additional_()
    {}

    /** Return the thermodynamic energy field. */
    dgField<scalar>& he() const { return he_; }

    /** Return the speed-of-sound field. */
    dgField<scalar>& a() const { return a_; }

    /** Return the dynamic-viscosity field. */
    dgField<scalar>& mu() const { return mu_; }

    /** Return the thermal-conductivity field. */
    dgField<scalar>& kappa() const { return kappa_; }

    /**
     * \brief Register one additional thermophysical field
     * \return Stable context-local field ID
     */
    template<class Type>
    label registerField(dgField<Type>& field)
    {
        return additional_.registerField(field);
    }

    /** Return the additional thermophysical-field registry. */
    const dgAdditionalFieldRegistry& additionalFields() const
    {
        return additional_;
    }

    /** Return a mutable additional thermophysical-field registry. */
    dgAdditionalFieldRegistry& additionalFieldsRef()
    {
        return additional_;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
