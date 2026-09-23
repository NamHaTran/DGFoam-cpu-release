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
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "gpuDgCompressibleSlipWallBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressibleSlipWallBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleSlipWallBoundaryFieldParams& params
)
{
    params.weakEnforce = dict.lookupOrDefault<bool>("weakEnforce", false);
    params.anglTolDeg = params.weakEnforce
        ? dict.get<scalar>("anglTolDeg") : scalar(0);

    if (params.anglTolDeg < 0 || params.anglTolDeg > 90)
    {
        FatalErrorInFunction
            << "anglTolDeg must be between 0 and 90 degrees"
            << exit(FatalError);
    }
}

/** Serialize slip-wall parameters through the manifest-associated hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag<gpuBoundary::gpuDgCompressibleSlipWallBoundaryField>,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleSlipWallBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleSlipWallBoundaryFieldContext
    (
        condition.configDictionary(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
