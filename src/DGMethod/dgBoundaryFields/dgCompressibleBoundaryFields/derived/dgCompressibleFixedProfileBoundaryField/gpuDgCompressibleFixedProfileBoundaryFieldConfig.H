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
    gpuDgCompressibleFixedProfileBoundaryFieldConfig.H

Description
    GPU parameters and sampled spatial profiles for fixedProfile boundaries.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleFixedProfileBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleFixedProfileBoundaryFieldConfig_H

#include "label.H"
#include "scalar.H"

namespace Foam
{

/**
 * \struct dgDeviceFixedProfileSample
 * \brief Prescribed primitive values at one physical face Gauss point.
 */
struct dgDeviceFixedProfileSample
{
    scalar p;
    scalar T;
    scalar U[3];
};

/**
 * \struct dgDeviceCompressibleFixedProfileBoundaryFieldParams
 * \brief Selected primitive fields and offset into the profile-face table.
 */
struct dgDeviceCompressibleFixedProfileBoundaryFieldParams
{
    label hasP;
    label hasT;
    label hasU;
    label faceOffset;
};

} // End namespace Foam

#endif

// ************************************************************************* //
