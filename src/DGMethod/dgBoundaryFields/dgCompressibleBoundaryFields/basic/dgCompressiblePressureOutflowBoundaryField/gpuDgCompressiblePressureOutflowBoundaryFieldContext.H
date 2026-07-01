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

#ifndef Foam_gpuDgCompressiblePressureOutflowBoundaryFieldContext_H
#define Foam_gpuDgCompressiblePressureOutflowBoundaryFieldContext_H

#include "dictionary.H"
#include "gpuDgCompressiblePressureOutflowBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressiblePressureOutflowBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressiblePressureOutflowBoundaryFieldParams& params
)
{
    params.pValue = dict.get<scalar>("pValue");
    params.subsonicMachThreshold =
        dict.lookupOrDefault<scalar>("subsonicMachThreshold", 0.99);
}

} // End namespace Foam

#endif

// ************************************************************************* //
