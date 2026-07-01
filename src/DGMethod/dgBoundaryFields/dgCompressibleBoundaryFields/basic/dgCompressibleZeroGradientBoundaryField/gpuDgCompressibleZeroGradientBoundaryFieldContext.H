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
#include "gpuDgCompressibleZeroGradientBoundaryFieldConfig.H"

namespace Foam
{

inline void writeGpuDgCompressibleZeroGradientBoundaryFieldContext
(
    const dictionary&,
    dgDeviceCompressibleZeroGradientBoundaryFieldParams&
)
{}

} // End namespace Foam

#endif

// ************************************************************************* //
