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

    if (dict.lookupOrDefault<bool>("enableUSlip", false))
    {
        WarningInFunction
            << "Patch boundary condition " << conditionType
            << " enables USlip, which is not available on the GPU. "
            << "Using the basic adiabatic-wall GPU condition." << nl;
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
