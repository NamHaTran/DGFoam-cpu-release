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

#ifndef Foam_gpuDgCompressibleIsothermoWallBoundaryFieldContext_H
#define Foam_gpuDgCompressibleIsothermoWallBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "messageStream.H"
#include "vector.H"
#include "word.H"
#include "gpuDgCompressibleIsothermoWallBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuIsothermoWallVector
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


inline void writeGpuDgCompressibleIsothermoWallBoundaryFieldContext
(
    const dictionary& dict,
    const word& conditionType,
    dgDeviceCompressibleIsothermoWallBoundaryFieldParams& params
)
{
    params.Twall = dict.get<scalar>("TValue");
    params.rampTime = dict.lookupOrDefault<scalar>("rampTime", 0);
    detail::setGpuIsothermoWallVector
    (
        params.Uwall,
        dict.lookupOrDefault<vector>("Uwall", vector::zero)
    );
    if (params.rampTime > SMALL)
    {
        WarningInFunction
            << "Patch boundary condition " << conditionType
            << " sets rampTime, but GPU boundary updates do not yet "
            << "receive the simulation time. Using TValue directly."
            << nl;
    }
}

/** Serialize isothermal-wall parameters through the manifest hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::gpuDgCompressibleIsothermoWallBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleIsothermoWallBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleIsothermoWallBoundaryFieldContext
    (
        condition.configDictionary(),
        condition.type(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
