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

File
    dgCompressibleBoundaryThermo.H

Description
    Thermodynamic construction of conservative boundary states.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleBoundaryThermo_H
#define Foam_dgCompressibleBoundaryThermo_H

#include "dgCompressibleBoundaryStateTypes.H"

namespace Foam
{
namespace dgBoundaryHelper
{

/**
 * \brief Construct a state from rho, T, U and the corresponding pressure.
 * \details Convert enthalpy to internal energy when required by the CPU thermo.
 * The caller supplies pressure from the same state to avoid an extra EOS call.
 */
template<class Thermo>
inline ConservativeState fromRhoTPU
(
    const Thermo& thermo,
    const scalar rho,
    const scalar T,
    const scalar p,
    const vector& U
)
{
    const vector rhoU = rho*U;
    const scalar he = thermo.calcHeFromRhoT(rho, T);
    if (thermo.heIsInternalEnergy())
    {
        return {rho, rhoU, rho*(he + 0.5*magSqr(U))};
    }
    return {rho, rhoU, rho*(he + 0.5*magSqr(U)) - p};
}

/** \brief Construct a conservative state from prescribed pressure, temperature and velocity. */
template<class Thermo>
inline ConservativeState fromPTU
(
    const Thermo& thermo,
    const scalar p,
    const scalar T,
    const vector& U
)
{
    return fromRhoTPU(thermo, thermo.eos().calcRhoFromPT(p, T), T, p, U);
}

/** \brief Construct a conservative state while retaining prescribed density. */
template<class Thermo>
inline ConservativeState fromRhoTU
(
    const Thermo& thermo,
    const scalar rho,
    const scalar T,
    const vector& U
)
{
    const vector rhoU = rho*U;
    const scalar he = thermo.calcHeFromRhoT(rho, T);
    scalar E = rho*(he + 0.5*magSqr(U));
    if (!thermo.heIsInternalEnergy())
    {
        E -= thermo.eos().calcPFromRhoT(rho, T);
    }
    return {rho, rhoU, E};
}

} // End namespace dgBoundaryHelper
} // End namespace Foam

#endif

// ************************************************************************* //
