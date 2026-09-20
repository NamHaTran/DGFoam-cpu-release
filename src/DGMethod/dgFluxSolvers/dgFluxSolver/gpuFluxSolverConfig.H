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
    along with DGFoam.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::dgDeviceFluxSolverConfig

Description
    Trivially-copyable packed DG flux-solver configurations for GPU execution.

SourceFiles
    gpuFluxSolversInterface.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuFluxSolverConfig_H
#define Foam_gpuFluxSolverConfig_H

#include "label.H"
#include "gpuCentralConfig.H"
#include "gpuLaxFriedrichsConfig.H"
#include "gpuAUSMConfig.H"
#include "gpuHLLCConfig.H"
#include "gpuHLLEConfig.H"
#include "gpuRoeConfig.H"
#include "gpuExactToroConfig.H"
#include "gpuCentralPenaltyConfig.H"
#include "modelIdTypes.H"

#include <type_traits>

namespace Foam
{

/** Device views of supported IDs for both DG flux-solver families. */
struct dgDeviceFluxSolverModelIdTables
{
    idRegistry::deviceModelIdTableView convective;
    idRegistry::deviceModelIdTableView diffusive;
};

/**
 * \struct Foam::dgDeviceConvectiveFluxSolverConfig
 * \brief Packed GPU configuration for one convective DG flux solver
 *
 * \details
 * Stores the selected convective solver model ID together with a union of the
 * parameter blocks required by the supported GPU convective flux solvers.
 */
struct dgDeviceConvectiveFluxSolverConfig
{
    /** Selected convective flux-solver model ID */
    label modelId;

    /** Parameter block for the selected convective solver */
    union
    {
        /** Central flux parameters */
        dgDeviceCentralFluxSolverParams central;

        /** Lax-Friedrichs flux parameters */
        dgDeviceLaxFriedrichsFluxSolverParams LaxFriedrichs;

        /** AUSM flux parameters */
        dgDeviceAUSMFluxSolverParams AUSM;

        /** HLLC flux parameters */
        dgDeviceHLLCFluxSolverParams HLLC;

        /** HLLE flux parameters */
        dgDeviceHLLEFluxSolverParams HLLE;

        /** Roe flux parameters */
        dgDeviceRoeFluxSolverParams Roe;

        /** Exact Toro flux parameters */
        dgDeviceExactToroFluxSolverParams ExactToro;
    } params;
};

/**
 * \struct Foam::dgDeviceDiffusiveFluxSolverConfig
 * \brief Packed GPU configuration for one diffusive DG flux solver
 */
struct dgDeviceDiffusiveFluxSolverConfig
{
    /** Selected diffusive flux-solver model ID */
    label modelId;

    /** Parameter block for the selected diffusive solver */
    union
    { 
        dgDeviceCentralPenaltyFluxSolverParams dgCentralPenalty;
    } params;
};

/**
 * \struct Foam::dgDeviceFluxSolverConfig
 * \brief Tagged packed GPU configuration for one DG flux solver
 *
 * \details
 * Stores the selected flux-solver family ID and the corresponding packed
 * convective or diffusive solver configuration in a trivially-copyable form
 * suitable for transfer to device memory.
 */
struct dgDeviceFluxSolverConfig
{
    /** Device-visible supported IDs used to guard runtime dispatch. */
    dgDeviceFluxSolverModelIdTables modelIds;

    /** Selected flux-solver family ID */
    label familyId;

    /** Packed solver config for the selected family */
    union
    {
        /** Convective flux-solver configuration */
        dgDeviceConvectiveFluxSolverConfig convective;

        /** Diffusive flux-solver configuration */
        dgDeviceDiffusiveFluxSolverConfig diffusive;
    } solver;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceFluxSolverConfig>::value,
    "dgDeviceFluxSolverConfig must remain directly copyable to device memory"
);
}

#endif
