/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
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
    dgCompressibleBoundaryModelManifest.H

Description
    Shared CPU/GPU manifests for compressible DG boundary conditions and
    their runtime-selected wall submodels.

SourceFiles
    dgCompressibleBoundaryModelFamilies.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleBoundaryModelManifest_H
#define Foam_dgCompressibleBoundaryModelManifest_H

#include "idRegistry.H"

namespace Foam
{

class dgCompressibleFixedValueBoundaryField;
class dgCompressibleZeroGradientBoundaryField;
class dgCompressibleSymmetryBoundaryField;
class dgCompressibleSlipWallBoundaryField;
class dgCompressibleAdiabaticWallBoundaryField;
class dgCompressibleIsothermoWallBoundaryField;
class dgCompressiblePressureOutflowBoundaryField;
class dgCompressiblePressureMachTemperatureBoundaryField;
class dgCompressibleRiemannInvariantBoundaryField;
class dgCompressibleMachInletKnudsenOutletCouplingBoundaryField;
class dgCompressibleUSlipTJumpBoundaryField;
class dgCompressibleMaxwellVelocitySlip;
class dgCompressibleSmoluchowskiTemperatureJump;

namespace gpuBoundary
{
struct gpuDgCompressibleFixedValueBoundaryField;
struct gpuDgCompressibleZeroGradientBoundaryField;
struct gpuDgCompressibleSymmetryBoundaryField;
struct gpuDgCompressibleSlipWallBoundaryField;
struct gpuDgCompressibleAdiabaticWallBoundaryField;
struct gpuDgCompressibleIsothermoWallBoundaryField;
struct gpuDgCompressiblePressureOutflowBoundaryField;
struct gpuDgCompressiblePressureMachTemperatureBoundaryField;
struct gpuDgCompressibleRiemannInvariantBoundaryField;
struct gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryField;
struct gpuDgCompressibleUSlipTJumpBoundaryField;
struct gpuDgCompressibleMaxwellVelocitySlip;
struct gpuDgCompressibleSmoluchowskiTemperatureJump;
}

/** Family of runtime-selected compressible boundary conditions. */
DGF_DECLARE_MODEL_FAMILY(dgCompressibleBoundaryFamily, 200);

/** Family of runtime-selected velocity-slip wall models. */
DGF_DECLARE_MODEL_FAMILY(dgCompressibleVelocitySlipFamily, 201);

/** Family of runtime-selected temperature-jump wall models. */
DGF_DECLARE_MODEL_FAMILY(dgCompressibleTemperatureJumpFamily, 202);

/** Marker policy: gpuBoundaryConditionInterface owns the device tables. */
struct dgCompressibleBoundaryGpuPolicy {};

DGF_ENABLE_MODEL_FAMILY_FOR_GPU
(
    dgCompressibleBoundaryFamily,
    dgCompressibleBoundaryGpuPolicy
);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU
(
    dgCompressibleVelocitySlipFamily,
    dgCompressibleBoundaryGpuPolicy
);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU
(
    dgCompressibleTemperatureJumpFamily,
    dgCompressibleBoundaryGpuPolicy
);

/** Concrete compressible boundary conditions. */
#define DGF_COMPRESSIBLE_BOUNDARY_MODELS(Model)                              \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleFixedValueBoundaryField,                               \
        gpuBoundary::gpuDgCompressibleFixedValueBoundaryField,               \
        1, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleZeroGradientBoundaryField,                             \
        gpuBoundary::gpuDgCompressibleZeroGradientBoundaryField,             \
        2, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleSymmetryBoundaryField,                                 \
        gpuBoundary::gpuDgCompressibleSymmetryBoundaryField,                 \
        3, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleSlipWallBoundaryField,                                 \
        gpuBoundary::gpuDgCompressibleSlipWallBoundaryField,                 \
        4, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleAdiabaticWallBoundaryField,                            \
        gpuBoundary::gpuDgCompressibleAdiabaticWallBoundaryField,            \
        5, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleIsothermoWallBoundaryField,                            \
        gpuBoundary::gpuDgCompressibleIsothermoWallBoundaryField,            \
        6, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressiblePressureOutflowBoundaryField,                          \
        gpuBoundary::gpuDgCompressiblePressureOutflowBoundaryField,          \
        7, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressiblePressureMachTemperatureBoundaryField,                  \
        gpuBoundary::gpuDgCompressiblePressureMachTemperatureBoundaryField,  \
        8, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleRiemannInvariantBoundaryField,                         \
        gpuBoundary::gpuDgCompressibleRiemannInvariantBoundaryField,         \
        9, GPU_REQUIRED                                                      \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleMachInletKnudsenOutletCouplingBoundaryField,           \
        gpuBoundary::                                                        \
            gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryField,    \
        10, GPU_REQUIRED                                                     \
    )                                                                        \
    Model                                                                    \
    (                                                                        \
        dgCompressibleBoundaryFamily,                                        \
        dgCompressibleUSlipTJumpBoundaryField,                               \
        gpuBoundary::gpuDgCompressibleUSlipTJumpBoundaryField,               \
        11, GPU_REQUIRED                                                     \
    )

/** Concrete velocity-slip wall models. */
#define DGF_COMPRESSIBLE_VELOCITY_SLIP_MODELS(Model)                         \
    Model                                                                    \
    (                                                                        \
        dgCompressibleVelocitySlipFamily,                                    \
        dgCompressibleMaxwellVelocitySlip,                                   \
        gpuBoundary::gpuDgCompressibleMaxwellVelocitySlip,                   \
        1, GPU_REQUIRED                                                      \
    )

/** Concrete temperature-jump wall models. */
#define DGF_COMPRESSIBLE_TEMPERATURE_JUMP_MODELS(Model)                      \
    Model                                                                    \
    (                                                                        \
        dgCompressibleTemperatureJumpFamily,                                \
        dgCompressibleSmoluchowskiTemperatureJump,                          \
        gpuBoundary::gpuDgCompressibleSmoluchowskiTemperatureJump,          \
        1, GPU_REQUIRED                                                      \
    )

DGF_DECLARE_MODEL_MANIFEST(DGF_COMPRESSIBLE_BOUNDARY_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_COMPRESSIBLE_VELOCITY_SLIP_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_COMPRESSIBLE_TEMPERATURE_JUMP_MODELS);

} // End namespace Foam

#endif

// ************************************************************************* //
