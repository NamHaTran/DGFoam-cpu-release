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

#ifndef Foam_gpuDgCompressiblePressureMachTemperatureBoundaryFieldContext_H
#define Foam_gpuDgCompressiblePressureMachTemperatureBoundaryFieldContext_H

#include "dictionary.H"
#include "dgBoundaryConfig.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "vector.H"
#include "gpuDgCompressiblePressureMachTemperatureBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressiblePressureMachTemperatureBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressiblePressureMachTemperatureBoundaryFieldParams& params
)
{
    params.pValue = dict.get<scalar>("pValue");
    params.TValue = dict.get<scalar>("TValue");
    dgBoundaryHelper::packVector
    (
        params.MachValue,
        dict.get<vector>("MachValue")
    );
}

/** Serialize pressure/Mach/temperature parameters through the manifest hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::gpuDgCompressiblePressureMachTemperatureBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressiblePressureMachTemperatureBoundaryFieldParams& params
)
{
    writeGpuDgCompressiblePressureMachTemperatureBoundaryFieldContext
    (
        condition.configDictionary(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
