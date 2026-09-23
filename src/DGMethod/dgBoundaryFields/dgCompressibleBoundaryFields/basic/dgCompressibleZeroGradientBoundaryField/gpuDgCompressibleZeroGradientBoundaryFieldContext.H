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

#ifndef Foam_gpuDgCompressibleZeroGradientBoundaryFieldContext_H
#define Foam_gpuDgCompressibleZeroGradientBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "gpuDgCompressibleZeroGradientBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressibleZeroGradientBoundaryFieldContext
(
    const dictionary&,
    dgDeviceCompressibleZeroGradientBoundaryFieldParams&
)
{}

/** Serialize zero-gradient parameters through the manifest-associated hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::gpuDgCompressibleZeroGradientBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleZeroGradientBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleZeroGradientBoundaryFieldContext
    (
        condition.configDictionary(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
