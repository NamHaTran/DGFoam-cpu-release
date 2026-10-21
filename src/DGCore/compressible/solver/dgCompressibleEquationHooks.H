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
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::dgCompressibleEquationHooks

Description
    Default state hooks for application-defined compressible equations.

SourceFiles
    None

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleEquationHooks_H
#define Foam_dgCompressibleEquationHooks_H

#include "dgCompressibleSystem.H"

namespace Foam
{

/**
 * \class Foam::dgCompressibleEquationHooks
 * \brief Default state reconstruction hooks for user-defined equations.
 *
 * \details
 * An application adapter supplies updateGradients() and assembleResiduals().
 * It can specialize boundary/primitive reconstruction by defining the methods
 * below. Stage templates call the concrete adapter without virtual dispatch.
 */
class dgCompressibleEquationHooks
{
protected:

    /** Existing solver system, referenced but not owned. */
    dgCompressibleSystem& system_;

public:

    /** Bind the caller-owned solver system. */
    explicit dgCompressibleEquationHooks(dgCompressibleSystem& system)
    :
        system_(system)
    {}

    /** Apply conservative physical BCs and reconstruct thermal ghost states. */
    void updateBoundary(const label cellI)
    {
        system_.boundary().update
        (
            system_.state().conservative,
            system_.state().primitive,
            cellI
        );
        system_.thermo().updateBC(cellI);
    }

    /** Reconstruct the core primitive/thermal state after limiting. */
    void updatePrimitive(const label cellI)
    {
        system_.thermo().update(cellI);
    }

    /** Synchronize thermo-owned traces after the all-cell reconstruction. */
    void finishPrimitiveUpdate()
    {
        system_.thermo().synch();
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
