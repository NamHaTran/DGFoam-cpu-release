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

#ifndef Foam_gpuDgCompressibleSymmetryBoundaryFieldContext_H
#define Foam_gpuDgCompressibleSymmetryBoundaryFieldContext_H

#include "dictionary.H"
#include "gpuDgCompressibleSymmetryBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressibleSymmetryBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleSymmetryBoundaryFieldParams& params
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
