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

Class
    Foam::dgDeviceCompressibleBoundaryFieldConfig

Description
    Manifest-sized, trivially-copyable compressible boundary configuration.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleBoundaryFieldConfig_H

#include "label.H"
#include "gpuDgCompressibleFixedValueBoundaryFieldConfig.H"
#include "gpuDgCompressibleFixedProfileBoundaryFieldConfig.H"
#include "gpuDgCompressibleZeroGradientBoundaryFieldConfig.H"
#include "gpuDgCompressibleSymmetryBoundaryFieldConfig.H"
#include "gpuDgCompressibleSlipWallBoundaryFieldConfig.H"
#include "gpuDgCompressibleAdiabaticWallBoundaryFieldConfig.H"
#include "gpuDgCompressibleIsothermoWallBoundaryFieldConfig.H"
#include "gpuDgCompressibleUSlipTJumpBoundaryFieldConfig.H"
#include "gpuDgCompressibleUSlipTJump_test_BoundaryFieldConfig.H"
#include "gpuDgCompressiblePressureOutflowBoundaryFieldConfig.H"
#include "gpuDgCompressiblePressureMachTemperatureBoundaryFieldConfig.H"
#include "gpuDgCompressibleRiemannInvariantBoundaryFieldConfig.H"
#include "gpuDgCompressibleMachInletKnudsenOutletCouplingBoundaryFieldConfig.H"
#include "dgCompressibleBoundaryModelManifest.H"
#include "deviceParameterStorage.H"

#include <cstddef>
#include <type_traits>

namespace Foam
{
namespace boundaryRegistry
{
namespace detail
{

DGF_DECLARE_DEVICE_PARAMETER_LAYOUT
(
    compressibleBoundary,
    DGF_COMPRESSIBLE_BOUNDARY_MODELS
);

} // End namespace detail
} // End namespace boundaryRegistry

/** Select how numerical fluxes consume a boundary state. */
enum class dgDeviceBoundaryFluxApproach : label
{
    riemann = 0,
    prescribed = 1
};

/** CUDA-copyable configuration for one compressible boundary patch. */
struct dgDeviceCompressibleBoundaryFieldConfig
:
    idRegistry::deviceModelConfig
    <
        boundaryRegistry::detail::compressibleBoundaryParameterBytes,
        boundaryRegistry::detail::compressibleBoundaryParameterAlignment
    >
{
    /** Numerical-flux treatment requested by the CPU boundary model. */
    dgDeviceBoundaryFluxApproach approach;

    /** First additional fixed-value record owned by this patch. */
    label additionalFixedValueOffset;

    /** Number of additional fixed-value records owned by this patch. */
    label nAdditionalFixedValues;

};

static_assert
(
    std::is_trivially_copyable<dgDeviceCompressibleBoundaryFieldConfig>::value,
    "Compressible boundary configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
