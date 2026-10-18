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
    Foam::dgDeviceFluxSolverConfig

Description
    Manifest-sized DG flux-solver configuration for GPU execution.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuFluxSolverConfig_H
#define Foam_gpuFluxSolverConfig_H

#include "deviceParameterStorage.H"
#include "dgFluxSolverModelManifest.H"
#include "gpuCentralConfig.H"
#include "gpuHLLCConfig.H"
#include "gpuHLLEConfig.H"
#include "gpuExactToroConfig.H"
#include "gpuRoeConfig.H"
#include "gpuAUSMConfig.H"
#include "gpuLaxFriedrichsConfig.H"

#include <cstddef>
#include <type_traits>

namespace Foam
{

/** Device views of supported IDs for both DG flux-solver families. */
struct dgDeviceFluxSolverModelIdTables
{
    idRegistry::deviceModelIdTableView convective;
    idRegistry::deviceModelIdTableView diffusive;
};

namespace fluxRegistry
{
namespace detail
{

DGF_DECLARE_DEVICE_PARAMETER_LAYOUT
(
    flux,
    DGF_FLUX_SOLVER_MODELS
);

} // End namespace detail
} // End namespace fluxRegistry

/** Tagged device configuration for one selected flux-solver model. */
struct dgDeviceFluxSolverConfig
:
    idRegistry::deviceModelConfig
    <
        fluxRegistry::detail::fluxParameterBytes,
        fluxRegistry::detail::fluxParameterAlignment
    >
{
    /** Device-visible supported IDs used to guard runtime dispatch. */
    dgDeviceFluxSolverModelIdTables modelIds;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceFluxSolverConfig>::value,
    "DG flux-solver configuration must remain directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
