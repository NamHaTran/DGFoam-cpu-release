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
    gpuDgCompressibleFixedProfileBoundaryFieldContext.H

Description
    Serialize sampled fixedProfile values for GPU boundary updates.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleFixedProfileBoundaryFieldContext_H
#define Foam_gpuDgCompressibleFixedProfileBoundaryFieldContext_H

#include "dgCompressibleFixedProfileBoundaryField.H"
#include "gpuDgCompressibleFixedProfileBoundaryFieldConfig.H"
#include "gpuBoundaryConfigWriteContext.H"

namespace Foam
{

/**
 * \brief Serialize the CPU profile cache in patch-face/Gauss-point order.
 * \param condition Runtime-selected fixedProfile boundary condition.
 * \param context Host output buffers for offsets and primitive samples.
 * \param params Device parameters describing this patch's cache.
 */
inline void writeGpuBoundaryConfig
(
    idRegistry::modelTag<gpuBoundary::gpuDgCompressibleFixedProfileBoundaryField>,
    const dgCompressibleBoundaryField& condition,
    const gpuBoundaryConfigWriteContext& context,
    dgDeviceCompressibleFixedProfileBoundaryFieldParams& params
)
{
    const auto& profile =
        refCast<const dgCompressibleFixedProfileBoundaryField>(condition);
    params.hasP = profile.hasPressureProfile();
    params.hasT = profile.hasTemperatureProfile();
    params.hasU = profile.hasVelocityProfile();
    params.faceOffset = context.profileFaceOffsets.size();

    const auto& p = profile.pressureProfileValues();
    const auto& T = profile.temperatureProfileValues();
    const auto& U = profile.velocityProfileValues();
    if (p.size() != T.size() || p.size() != U.size())
    {
        FatalErrorInFunction
            << "Inconsistent fixedProfile face counts" << exit(FatalError);
    }
    forAll(p, faceI)
    {
        context.profileFaceOffsets.append(context.profileValues.size());
        if (p[faceI].size() != T[faceI].size() || p[faceI].size() != U[faceI].size())
        {
            FatalErrorInFunction
                << "Inconsistent fixedProfile cache on patch face " << faceI
                << exit(FatalError);
        }
        forAll(p[faceI], gp)
        {
            dgDeviceFixedProfileSample sample{};
            sample.p = p[faceI][gp];
            sample.T = T[faceI][gp];
            for (direction cmpt = 0; cmpt < vector::nComponents; ++cmpt)
            {
                sample.U[cmpt] = U[faceI][gp][cmpt];
            }
            context.profileValues.append(sample);
        }
    }
    context.profileFaceOffsets.append(context.profileValues.size());
}

} // End namespace Foam

#endif

// ************************************************************************* //
