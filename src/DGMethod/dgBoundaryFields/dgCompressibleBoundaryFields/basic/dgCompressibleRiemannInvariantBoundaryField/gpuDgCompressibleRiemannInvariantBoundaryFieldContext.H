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

#ifndef Foam_gpuDgCompressibleRiemannInvariantBoundaryFieldContext_H
#define Foam_gpuDgCompressibleRiemannInvariantBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "vector.H"
#include "dgThermoConservative.H"
#include "gpuDgCompressibleRiemannInvariantBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuRiemannInvariantVector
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


inline void writeGpuDgCompressibleRiemannInvariantBoundaryFieldContext
(
    const dictionary& dict,
    const dgThermoConservative& thermo,
    dgDeviceCompressibleRiemannInvariantBoundaryFieldParams& params
)
{
    params.pInf =
        dict.found("pInf") ? dict.get<scalar>("pInf") : dict.get<scalar>("pValue");
    params.TInf =
        dict.found("TInf") ? dict.get<scalar>("TInf") : dict.get<scalar>("TValue");
    detail::setGpuRiemannInvariantVector
    (
        params.UInf,
        dict.found("UInf") ? dict.get<vector>("UInf") : dict.get<vector>("UValue")
    );

    params.rhoInf = thermo.eos().calcRhoFromPT(params.pInf, params.TInf);

    const scalar CpInf = thermo.thermo().calcCp(params.TInf);
    const scalar CvInf = thermo.thermo().calcCv(params.TInf);
    params.gammaInf = thermo.thermo().calcGamma(CpInf, CvInf);
    params.cInf = thermo.thermo().calcSpeedOfSound(params.TInf, params.gammaInf);
    params.sInf = params.pInf/Foam::pow(params.rhoInf, params.gammaInf);

    params.fallbackToZeroGradientIfTangential =
        dict.lookupOrDefault<bool>("fallbackToZeroGradientIfTangential", true);
    params.tangentialAngleTolDeg =
        dict.lookupOrDefault<scalar>("tangentialAngleTolDeg", 5.0);
    params.tangentialMinSpeed =
        dict.lookupOrDefault<scalar>("tangentialMinSpeed", 1e-6);
}

/** Serialize Riemann-invariant parameters through the manifest hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::gpuDgCompressibleRiemannInvariantBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleRiemannInvariantBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleRiemannInvariantBoundaryFieldContext
    (
        condition.configDictionary(),
        condition.thermo(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
