/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    DGFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

File
    gpuDgCompressibleSymmetryBoundaryFieldContext.H

Description
    Dictionary-to-device context writer for compressible symmetry.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleSymmetryBoundaryFieldContext_H
#define Foam_gpuDgCompressibleSymmetryBoundaryFieldContext_H

#include "dictionary.H"
#include "dgCompressibleBoundaryField.H"
#include "gpuBoundaryConfigWriteContext.H"
#include "gpuDgCompressibleSymmetryBoundaryFieldConfig.H"

namespace Foam
{

// * * * * * * * * * * * * * *  Global Functions * * * * * * * * * * * * * * //

/**
 * \brief Pack symmetry weak-enforcement settings for the device.
 *
 * \details
 * The angle tolerance is required only when weak enforcement is enabled.
 */
inline void writeGpuDgCompressibleSymmetryBoundaryFieldContext
(
    const dictionary& dict,
    dgDeviceCompressibleSymmetryBoundaryFieldParams& params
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

/** Serialize symmetry parameters through the manifest-associated hook. */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag<gpuBoundary::gpuDgCompressibleSymmetryBoundaryField>,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext&,
    dgDeviceCompressibleSymmetryBoundaryFieldParams& params
)
{
    writeGpuDgCompressibleSymmetryBoundaryFieldContext
    (
        condition.configDictionary(),
        params
    );
}

} // End namespace Foam

#endif

// ************************************************************************* //
