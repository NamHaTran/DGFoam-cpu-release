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

#ifndef Foam_gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldContext_H
#define Foam_gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "vector.H"
#include "word.H"
#include "gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldConfig.H"

namespace Foam
{

namespace detail
{

inline void setGpuMachInletKnudsenOutletCouplingVector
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


inline void writeGpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleMachInletKnudsenOutletCouplingBoundaryFieldParams& params
)
{
    const dictionary& coeff =
        dict.subDict("compressibleMachInletKnudsenOutletCouplingCoeff");
    const word position =
        dict.found("position")
      ? dict.get<word>("position")
      : coeff.get<word>("position");

    params.position = position == "inlet" ? 0 : 1;
    params.Kn = coeff.lookupOrDefault<scalar>("Kn", 0);
    params.MachIn = coeff.lookupOrDefault<scalar>("MachIn", 0);
    params.Tin = coeff.lookupOrDefault<scalar>("Tin", 300);
    params.Tout = coeff.lookupOrDefault<scalar>("TOut", params.Tin);
    params.pressureRatio = coeff.lookupOrDefault<scalar>("pressureRatio", 1);
    params.refL = coeff.lookupOrDefault<scalar>("refL", 1);
    params.pOut = coeff.lookupOrDefault<scalar>("pOutValue", 0);
    params.pIn = params.pressureRatio*params.pOut;
    params.usePatchNormalDirection = !coeff.found("direction");

    if (!params.usePatchNormalDirection)
    {
        detail::setGpuMachInletKnudsenOutletCouplingVector
        (
            params.direction,
            coeff.get<vector>("direction")
        );
    }
}

/** Serialize coupled inlet/outlet parameters through the manifest hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag
    <
        gpuBoundary::
            gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryField
    >,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleMachInletKnudsenOutletCouplingBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldContext
    (
        condition.configDictionary(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
