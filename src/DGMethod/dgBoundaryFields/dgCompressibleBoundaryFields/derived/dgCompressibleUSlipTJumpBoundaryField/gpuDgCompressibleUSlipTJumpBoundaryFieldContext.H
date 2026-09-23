/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\/     A nd           | www.openfoam.com
     \/                   |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleUSlipTJumpBoundaryFieldContext_H
#define Foam_gpuDgCompressibleUSlipTJumpBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryModelManifest.H"
#include "dgCompressibleBoundaryField.H"
#include "dgCompressibleUSlipTJumpBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "messageStream.H"
#include "vector.H"
#include "word.H"
#include "gpuDgCompressibleUSlipTJumpBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuUSlipTJumpVector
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


inline void writeGpuDgCompressibleUSlipTJumpBoundaryFieldContext
(
    const dictionary& dict,
    const word& conditionType,
    dgDeviceCompressibleUSlipTJumpBoundaryFieldParams& params
)
{
    params.TValue = dict.get<scalar>("TValue");
    params.rampTime = dict.lookupOrDefault<scalar>("rampTime", 0);
    detail::setGpuUSlipTJumpVector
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
        gpuBoundary::gpuDgCompressibleUSlipTJumpBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleUSlipTJumpBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleUSlipTJumpBoundaryFieldContext
    (
        condition.configDictionary(),
        condition.type(),
        params
    );

    const auto* wall =
        dynamic_cast<const dgCompressibleUSlipTJumpBoundaryField*>(&condition);

    if (!wall)
    {
        FatalErrorInFunction
            << "Failed to cast patch boundary condition " << condition.type()
            << " to dgCompressibleUSlipTJumpBoundaryField"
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
