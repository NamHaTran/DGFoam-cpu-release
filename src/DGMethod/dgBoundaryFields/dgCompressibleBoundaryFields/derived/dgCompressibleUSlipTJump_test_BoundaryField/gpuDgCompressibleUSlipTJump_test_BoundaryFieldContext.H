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
    gpuDgCompressibleUSlipTJump_test_BoundaryFieldContext.H

Description
    Velocity-slip and temperature-jump test boundary, cloned from USlipTJump.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleUSlipTJump_test_BoundaryFieldContext_H
#define Foam_gpuDgCompressibleUSlipTJump_test_BoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryModelManifest.H"
#include "dgCompressibleBoundaryField.H"
#include "dgCompressibleUSlipTJump_test_BoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "messageStream.H"
#include "vector.H"
#include "word.H"
#include "gpuDgCompressibleUSlipTJump_test_BoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

/** \brief Copy a wall velocity into device parameter storage. */
inline void setGpuUSlipTJump_test_Vector
(
    scalar (&target)[3],
    const vector& value
)
{
    target[0] = value.x();
    target[1] = value.y();
    target[2] = value.z();
}

} // End namespace detail


/** \brief Read the test boundary dictionary into device parameters. */
inline void writeGpuDgCompressibleUSlipTJump_test_BoundaryFieldContext
(
    const dictionary& dict,
    const word& conditionType,
    dgDeviceCompressibleUSlipTJump_test_BoundaryFieldParams& params
)
{
    params.TValue = dict.get<scalar>("TValue");
    params.rampTime = dict.lookupOrDefault<scalar>("rampTime", 0);
    detail::setGpuUSlipTJump_test_Vector
    (
        params.Uwall,
        dict.lookupOrDefault<vector>("Uwall", vector::zero)
    );
    params.USlip = {};
    params.TJump = {};
    params.USlip.modelFamilyId =
        idRegistry::familyTraits<dgCompressibleVelocitySlipFamily>::familyId;
    params.TJump.modelFamilyId =
        idRegistry::familyTraits
        <
            dgCompressibleTemperatureJumpFamily
        >::familyId;

    if (params.rampTime > SMALL)
    {
        WarningInFunction
            << "Patch boundary condition " << conditionType
            << " sets rampTime, but GPU boundary updates do not yet "
            << "receive the simulation time. Using TValue directly."
            << nl;
    }
}

/** Serialize the parent wall and its selected slip/jump child models. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::gpuDgCompressibleUSlipTJump_test_BoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleUSlipTJump_test_BoundaryFieldParams& params
)
{
    writeGpuDgCompressibleUSlipTJump_test_BoundaryFieldContext
    (
        condition.configDictionary(),
        condition.type(),
        params
    );

    const auto* wall =
        dynamic_cast<const dgCompressibleUSlipTJump_test_BoundaryField*>(&condition);

    if (!wall)
    {
        FatalErrorInFunction
            << "Failed to cast patch boundary condition " << condition.type()
            << " to dgCompressibleUSlipTJump_test_BoundaryField"
            << exit(FatalError);
    }

    params.USlip = wall->gpuUSlipConfig();
    params.TJump = wall->gpuTJumpConfig();

    if
    (
        params.USlip.modelFamilyId
        != idRegistry::familyTraits<dgCompressibleVelocitySlipFamily>::familyId
     || !idRegistry::modelIdRegistry
        <
            dgCompressibleVelocitySlipFamily
        >::isConcreteModelId(params.USlip.modelId)
    )
    {
        FatalErrorInFunction
            << "Invalid velocity-slip model IDs for boundary "
            << condition.type() << exit(FatalError);
    }

    if
    (
        params.TJump.modelFamilyId
        != idRegistry::familyTraits
        <
            dgCompressibleTemperatureJumpFamily
        >::familyId
     || !idRegistry::modelIdRegistry
        <
            dgCompressibleTemperatureJumpFamily
        >::isConcreteModelId(params.TJump.modelId)
    )
    {
        FatalErrorInFunction
            << "Invalid temperature-jump model IDs for boundary "
            << condition.type() << exit(FatalError);
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
