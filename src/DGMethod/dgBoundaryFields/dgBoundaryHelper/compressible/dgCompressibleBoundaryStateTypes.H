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
    dgCompressibleBoundaryStateTypes.H

Description
    Point addressing and conservative states for CPU boundary models.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleBoundaryStateTypes_H
#define Foam_dgCompressibleBoundaryStateTypes_H

#include "dgBoundaryPoint.H"
#include "scalar.H"
#include "vector.H"

namespace Foam
{
namespace dgBoundaryHelper
{

/** \brief Density, momentum and total energy per unit volume. */
struct ConservativeState
{
    /** \brief Density. */
    scalar rho;
    /** \brief Momentum per unit volume. */
    vector rhoU;
    /** \brief Total energy per unit volume. */
    scalar E;

    /** \brief Recover velocity using the caller's density floor. */
    inline vector velocity(const scalar rhoFloor) const
    {
        return rhoU/max(rho, rhoFloor);
    }

    /** \brief Recover specific internal energy using the same density floor. */
    inline scalar internalEnergy(const scalar rhoFloor) const
    {
        return E/max(rho, rhoFloor) - scalar(0.5)*magSqr(velocity(rhoFloor));
    }
};

/**
 * \brief Independent conservative ghost and physical boundary states.
 * \details The middle state is model-defined, not necessarily an average.
 */
struct BoundaryStates
{
    /** \brief Exterior state used by the numerical flux. */
    ConservativeState plus;
    /** \brief Physical boundary state. */
    ConservativeState mid;
};

/** \brief Reflect velocity about a wall while preserving rho and internal energy. */
inline ConservativeState reflectWallVelocity
(
    const ConservativeState& minus,
    const vector& wallVelocity
)
{
    return
    {
        minus.rho,
        2*minus.rho*wallVelocity - minus.rhoU,
        minus.E + 2*(minus.rho*magSqr(wallVelocity) - (wallVelocity & minus.rhoU))
    };
}

} // End namespace dgBoundaryHelper
} // End namespace Foam

#endif

// ************************************************************************* //
