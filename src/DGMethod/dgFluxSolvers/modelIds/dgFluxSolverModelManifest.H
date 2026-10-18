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
    dgFluxSolverModelManifest.H

Description
    Shared CPU/GPU manifests for runtime-selected DG flux solvers.

SourceFiles
    dgFluxSolverModelFamilies.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFluxSolverModelManifest_H
#define Foam_dgFluxSolverModelManifest_H

#include "idRegistry.H"

namespace Foam
{

class dgCentralFluxSolver;
class dgLaxFriedrichsFluxSolver;
class dgAUSMFluxSolver;
class dgHLLCFluxSolver;
class dgHLLEFluxSolver;
class dgRoeFluxSolver;
class dgExactToroFluxSolver;
class dgCentralPenaltyFluxSolver;

struct dgDeviceCentralFluxSolverParams;
struct dgDeviceLaxFriedrichsFluxSolverParams;
struct dgDeviceHLLCFluxSolverParams;
struct dgDeviceHLLEFluxSolverParams;
struct dgDeviceExactToroFluxSolverParams;
struct dgDeviceRoeFluxSolverParams;
struct dgDeviceAUSMFluxSolverParams;

namespace gpuFlux
{
struct gpuCentralFluxSolver;
struct gpuLaxFriedrichsFluxSolver;
struct gpuHLLCFluxSolver;
struct gpuHLLEFluxSolver;
struct gpuExactToroFluxSolver;
struct gpuRoeFluxSolver;
struct gpuAUSMFluxSolver;
}

/** Family of runtime-selected convective DG flux solvers. */
DGF_DECLARE_MODEL_FAMILY(dgConvectiveFluxSolverFamily, 300);

/** Family of runtime-selected diffusive DG flux solvers. */
DGF_DECLARE_MODEL_FAMILY(dgDiffusiveFluxSolverFamily, 301);

/** Marker policy: gpuFluxSolversInterface owns the device tables. */
struct dgFluxSolverGpuPolicy {};

DGF_ENABLE_MODEL_FAMILY_FOR_GPU
(
    dgConvectiveFluxSolverFamily,
    dgFluxSolverGpuPolicy
);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU
(
    dgDiffusiveFluxSolverFamily,
    dgFluxSolverGpuPolicy
);

/** Concrete convective DG flux solvers. */
#define DGF_CONVECTIVE_FLUX_SOLVER_MODELS(Model)                             \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgCentralFluxSolver,                  \
        gpuFlux::gpuCentralFluxSolver, 1, GPU_REQUIRED,                     \
        dgDeviceCentralFluxSolverParams                                     \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgLaxFriedrichsFluxSolver,            \
        gpuFlux::gpuLaxFriedrichsFluxSolver, 2, GPU_REQUIRED,               \
        dgDeviceLaxFriedrichsFluxSolverParams                               \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgAUSMFluxSolver,                     \
        gpuFlux::gpuAUSMFluxSolver, 3, GPU_REQUIRED,                        \
        dgDeviceAUSMFluxSolverParams                                        \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgHLLCFluxSolver,                     \
        gpuFlux::gpuHLLCFluxSolver, 4, GPU_REQUIRED,                        \
        dgDeviceHLLCFluxSolverParams                                        \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgHLLEFluxSolver,                     \
        gpuFlux::gpuHLLEFluxSolver, 5, GPU_REQUIRED,                        \
        dgDeviceHLLEFluxSolverParams                                        \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgRoeFluxSolver,                      \
        gpuFlux::gpuRoeFluxSolver, 6, GPU_REQUIRED,                         \
        dgDeviceRoeFluxSolverParams                                         \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgConvectiveFluxSolverFamily, dgExactToroFluxSolver,                \
        gpuFlux::gpuExactToroFluxSolver, 7, GPU_REQUIRED,                   \
        dgDeviceExactToroFluxSolverParams                                   \
    )

/** Concrete diffusive DG flux solvers. */
#define DGF_DIFFUSIVE_FLUX_SOLVER_MODELS(Model)                              \
    Model                                                                   \
    (                                                                       \
        dgDiffusiveFluxSolverFamily, dgCentralPenaltyFluxSolver,            \
        void, 1, CPU_ONLY, void                                             \
    )

/** All DG flux-solver models, used by shared configuration infrastructure. */
#define DGF_FLUX_SOLVER_MODELS(Model)                                        \
    DGF_CONVECTIVE_FLUX_SOLVER_MODELS(Model)                                \
    DGF_DIFFUSIVE_FLUX_SOLVER_MODELS(Model)

DGF_DECLARE_MODEL_MANIFEST(DGF_CONVECTIVE_FLUX_SOLVER_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_DIFFUSIVE_FLUX_SOLVER_MODELS);

} // End namespace Foam

#endif

// ************************************************************************* //
