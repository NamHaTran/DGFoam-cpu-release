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
    Foam::dgDeviceCompressibleTemperatureJumpConfig

Description
    Manifest-sized device configuration for a temperature-jump child model.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuDgCompressibleTemperatureJumpConfig_H
#define Foam_gpuDgCompressibleTemperatureJumpConfig_H

#include "gpuDgCompressibleSmoluchowskiTemperatureJumpConfig.H"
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
    temperatureJump,
    DGF_COMPRESSIBLE_TEMPERATURE_JUMP_MODELS
);

} // End namespace detail
} // End namespace boundaryRegistry

/** Device IDs and payload for one selected temperature-jump model. */
struct dgDeviceCompressibleTemperatureJumpConfig
:
    idRegistry::deviceModelConfig
    <
        boundaryRegistry::detail::temperatureJumpParameterBytes,
        boundaryRegistry::detail::temperatureJumpParameterAlignment
    >
{};

static_assert
(
    std::is_trivially_copyable<dgDeviceCompressibleTemperatureJumpConfig>::value,
    "Temperature-jump configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
