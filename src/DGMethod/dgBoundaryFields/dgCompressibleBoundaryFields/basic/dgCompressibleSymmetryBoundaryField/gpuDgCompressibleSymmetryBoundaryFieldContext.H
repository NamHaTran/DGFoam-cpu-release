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
    params.strongImpose =
        dict.lookupOrDefault<bool>("strongImpose", false);
}

} // End namespace Foam

#endif

// ************************************************************************* //
