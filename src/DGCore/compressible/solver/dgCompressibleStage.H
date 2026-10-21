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
    Foam::dgCompressibleStage

Description
    Shared CPU stage ordering with application-supplied equation hooks.

SourceFiles
    dgCompressibleStageI.H

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleStage_H
#define Foam_dgCompressibleStage_H

#include "dgCompressibleSystem.H"

namespace Foam
{

/**
 * \class Foam::dgCompressibleStage
 * \brief Shared state transitions independent of application equation files.
 *
 * \details
 * Equations supplies concrete boundary/primitive hooks and updateGradients().
 * The stage owns update ordering, synchronization, output preparation and CFL.
 * It includes no application header and performs no virtual call per cell.
 */
class dgCompressibleStage
{
    /** Existing solver system, referenced but not owned. */
    dgCompressibleSystem& system_;

public:

    /** Bind the existing state and numerical managers. */
    explicit dgCompressibleStage(dgCompressibleSystem& system)
    :
        system_(system)
    {}

    /** Prepare synchronized stage input using the application's state hooks. */
    template<class Equations>
    void prepare(Equations& equations);

    /** Advance all DoFs, rebuild history/Gauss, limit and reconstruct state. */
    template<class Equations>
    void advance(Equations& equations);

    /** Refresh physical traces and registered mean-field adapters. */
    template<class Equations>
    void prepareOutput(Equations& equations);

    /** Evaluate the original CFL/LTS constraints with application gradients. */
    template<class Equations>
    void updateDeltaT(Equations& equations);
};

} // End namespace Foam

#include "dgCompressibleStageI.H"

#endif

// ************************************************************************* //
