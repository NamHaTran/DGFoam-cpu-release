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

#ifndef Foam_gpuDgCompressibleSlipWallBoundaryFieldContext_H
#define Foam_gpuDgCompressibleSlipWallBoundaryFieldContext_H

#include "dictionary.H"
#include "gpuDgCompressibleSlipWallBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressibleSlipWallBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleSlipWallBoundaryFieldParams& params
)
{
    params.weakEnforcement =
        dict.lookupOrDefault<bool>("weakEnforcement", false);
    params.tangentialAngleTolDeg =
        dict.lookupOrDefault<scalar>("weakEnforcementTangentialAngleTolDeg", 5.0);
    params.tangentialMinSpeed =
        dict.lookupOrDefault<scalar>("weakEnforcementTangentialMinSpeed", 1e-6);
}

} // End namespace Foam

#endif

// ************************************************************************* //
