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

#ifndef Foam_gpuDgCompressibleAdiabaticWallBoundaryFieldContext_H
#define Foam_gpuDgCompressibleAdiabaticWallBoundaryFieldContext_H

#include "dictionary.H"
#include "messageStream.H"
#include "vector.H"
#include "word.H"
#include "derivedBoundaryVelocitySlipIds.H"
#include "gpuDgCompressibleAdiabaticWallBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuAdiabaticWallVector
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


inline void writeGpuDgCompressibleAdiabaticWallBoundaryFieldContext
(
    const dictionary& dict,
    const word& conditionType,
    dgDeviceCompressibleAdiabaticWallBoundaryFieldParams& params
)
{
    params.weakEnforcement =
        dict.lookupOrDefault<bool>("weakEnforcement", false);
    params.tangentialAngleTolDeg =
        dict.lookupOrDefault<scalar>("weakEnforcementTangentialAngleTolDeg", 5.0);
    params.tangentialMinSpeed =
        dict.lookupOrDefault<scalar>("weakEnforcementTangentialMinSpeed", 1e-6);
    detail::setGpuAdiabaticWallVector
    (
        params.Uwall,
        dict.lookupOrDefault<vector>("Uwall", vector::zero)
    );
    params.enableUSlip = dict.lookupOrDefault<bool>("enableUSlip", false);
    params.USlip = {};
    params.USlip.modelId =
        derivedBoundaryVelocitySlipIds::toLabel
        (
            derivedBoundaryVelocitySlipIds::velocitySlipModel::velocitySlipBase
        );

    if (params.enableUSlip)
    {
        WarningInFunction
            << "Patch boundary condition " << conditionType
            << " enables USlip but its packed model config must be supplied by "
            << "the owning wall boundary object." << nl;
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
