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

#ifndef Foam_gpuDgCompressibleFixedValueBoundaryFieldContext_H
#define Foam_gpuDgCompressibleFixedValueBoundaryFieldContext_H

#include "dictionary.H"
#include "vector.H"
#include "gpuDgCompressibleFixedValueBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuFixedValueVector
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


inline void writeGpuDgCompressibleFixedValueBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleFixedValueBoundaryFieldParams& params
)
{
    params.pValue = dict.get<scalar>("pValue");
    params.TValue = dict.get<scalar>("TValue");
    detail::setGpuFixedValueVector(params.UValue, dict.get<vector>("UValue"));
}

} // End namespace Foam

#endif

// ************************************************************************* //
