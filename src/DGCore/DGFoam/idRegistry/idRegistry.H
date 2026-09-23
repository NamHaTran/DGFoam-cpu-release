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

File
    idRegistry.H

Description
    Umbrella include for DGFoam model-family ID registration and GPU dispatch.

\*---------------------------------------------------------------------------*/

#ifndef Foam_idRegistry_H
#define Foam_idRegistry_H

#include "modelIdTypes.H"
#include "deviceParameterStorage.H"
#include "modelIdRegistry.H"
#include "modelIdMacros.H"
// CPU model IDs from the runtime-selection manifest.
#define DGF_CPU_MODEL_ID(Family, CpuModel) \
    (::Foam::idRegistry::modelTraits<Family, CpuModel>::modelId)

#endif

// ************************************************************************* //
