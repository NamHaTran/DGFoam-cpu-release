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
    dgLimiterModelManifest.H

Description
    Shared CPU/GPU manifests for DG limiters and trouble-cell detectors.

SourceFiles
    dgLimiterModelFamilies.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgLimiterModelManifest_H
#define Foam_dgLimiterModelManifest_H

#include "idRegistry.H"

namespace Foam
{

class TVBLimiter;
class positivityPreservingLimiter;
class meanValueLimiter;
class reducedDimensionCorrection;
class TVBMinmod;
class PerssonPeraire;
class KXRCF;

struct dgDeviceReducedDimensionCorrectionParams;
struct dgDeviceTVBLimiterParams;
struct dgDevicePositivityPreservingLimiterParams;
struct dgDeviceTVBMinmodDetectorParams;
struct dgDevicePerssonPeraireDetectorParams;
struct dgDeviceKXRCFDetectorParams;

namespace gpuLimiter
{
struct TVBLimiter;
struct PositivityPreservingLimiter;
struct ReducedDimensionCorrection;
}

namespace gpuTroubleCellDetector
{
struct TVBMinmod;
struct PerssonPeraire;
struct KXRCF;
}

/** Family of runtime-selected DG limiters. */
DGF_DECLARE_MODEL_FAMILY(dgLimiterFamily, 400);

/** Family of runtime-selected DG trouble-cell detectors. */
DGF_DECLARE_MODEL_FAMILY(dgTroubleCellDetectorFamily, 401);

/** Marker policy: the limiter GPU interfaces own both device tables. */
struct dgLimiterGpuPolicy {};

DGF_ENABLE_MODEL_FAMILY_FOR_GPU(dgLimiterFamily, dgLimiterGpuPolicy);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU
(
    dgTroubleCellDetectorFamily,
    dgLimiterGpuPolicy
);

/** Concrete DG limiter models. */
#define DGF_LIMITER_MODELS(Model)                                            \
    Model                                                                   \
    (                                                                       \
        dgLimiterFamily, TVBLimiter, gpuLimiter::TVBLimiter,                \
        1, GPU_REQUIRED, dgDeviceTVBLimiterParams                           \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgLimiterFamily, positivityPreservingLimiter,                       \
        gpuLimiter::PositivityPreservingLimiter, 2, GPU_REQUIRED,           \
        dgDevicePositivityPreservingLimiterParams                           \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgLimiterFamily, meanValueLimiter, void, 3, CPU_ONLY, void          \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgLimiterFamily, reducedDimensionCorrection,                        \
        gpuLimiter::ReducedDimensionCorrection, 4, GPU_REQUIRED,           \
        dgDeviceReducedDimensionCorrectionParams                            \
    )

/** Concrete DG trouble-cell detector models. */
#define DGF_TROUBLE_CELL_DETECTOR_MODELS(Model)                              \
    Model                                                                   \
    (                                                                       \
        dgTroubleCellDetectorFamily, TVBMinmod,                             \
        gpuTroubleCellDetector::TVBMinmod, 1, GPU_REQUIRED,                 \
        dgDeviceTVBMinmodDetectorParams                                     \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgTroubleCellDetectorFamily, PerssonPeraire,                        \
        gpuTroubleCellDetector::PerssonPeraire, 2, GPU_REQUIRED,            \
        dgDevicePerssonPeraireDetectorParams                                \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        dgTroubleCellDetectorFamily, KXRCF,                                 \
        gpuTroubleCellDetector::KXRCF, 3, GPU_REQUIRED,                     \
        dgDeviceKXRCFDetectorParams                                         \
    )

DGF_DECLARE_MODEL_MANIFEST(DGF_LIMITER_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_TROUBLE_CELL_DETECTOR_MODELS);

} // End namespace Foam

#endif

// ************************************************************************* //
