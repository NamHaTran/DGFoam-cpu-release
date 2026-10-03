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
    gpuDgCompressibleUSlipTJump_test_BoundaryFieldConfig.H

Description
    Velocity-slip and temperature-jump test boundary, cloned from USlipTJump.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleUSlipTJump_test_BoundaryFieldConfig_H
#define Foam_gpuDgCompressibleUSlipTJump_test_BoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
#include "gpuDgCompressibleTemperatureJumpConfig.H"
#include "gpuDgCompressibleVelocitySlipConfig.H"
namespace Foam
{
    /** \brief Packed parameters for the slip/jump test boundary. */
    struct dgDeviceCompressibleUSlipTJump_test_BoundaryFieldParams
    {
        scalar TValue;
        scalar rampTime;
        label weakEnforcement;
        scalar tangentialAngleTolDeg;
        scalar tangentialMinSpeed;
        scalar Uwall[3];
        dgDeviceCompressibleVelocitySlipConfig USlip;
        dgDeviceCompressibleTemperatureJumpConfig TJump;
    };
}
#endif
