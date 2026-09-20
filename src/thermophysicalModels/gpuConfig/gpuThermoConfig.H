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

Struct
    Foam::dgDeviceThermoConfig

Description
    Aggregate trivially-copyable GPU thermophysical configuration payload.

SourceFiles
    None

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuThermoConfig_H
#define Foam_gpuThermoConfig_H

#include "gpuEnergyConfig.H"
#include "gpuEqnOfStateConfig.H"
#include "gpuThermoLawConfig.H"
#include "gpuTransportConfig.H"
#include "gpuThermoConservativeConfig.H"
#include "modelIdTypes.H"

#include <type_traits>

namespace Foam
{

/** Device views of the supported IDs for every thermo model family. */
struct dgDeviceThermoModelIdTables
{
    idRegistry::deviceModelIdTableView conservative;
    idRegistry::deviceModelIdTableView eqnOfState;
    idRegistry::deviceModelIdTableView thermo;
    idRegistry::deviceModelIdTableView transport;
    idRegistry::deviceModelIdTableView energy;
};

/*---------------------------------------------------------------------------*\
                Struct dgDeviceThermoConfig Declaration
\*---------------------------------------------------------------------------*/

/**
 * \struct Foam::dgDeviceThermoConfig
 * \brief Complete POD thermophysical configuration copied to the device
 *
 * \details
 * dgDeviceThermoConfig aggregates the selected GPU thermophysical model
 * configurations into one contiguous trivially-copyable payload:
 *
 * \li conservative thermodynamics wrapper
 * \li equation of state
 * \li thermodynamic law
 * \li transport law
 * \li energy model
 *
 * The aggregate is intended to be uploaded as one immutable object and passed
 * by pointer to GPU thermophysical kernels.
 */
struct dgDeviceThermoConfig
{
    /** Device-visible supported IDs used to guard runtime dispatch. */
    dgDeviceThermoModelIdTables modelIds;
    /** Conservative thermodynamics wrapper configuration */
    dgDeviceThermoConservativeConfig conservative;
    /** Equation-of-state configuration */
    dgDeviceEqnOfStateConfig eqnOfState;
    /** Thermodynamic-law configuration */
    dgDeviceThermoLawConfig thermo;
    /** Transport-model configuration */
    dgDeviceTransportConfig transport;
    /** Energy-model configuration */
    dgDeviceEnergyConfig energy;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceThermoConfig>::value,
    "dgDeviceThermoConfig must remain directly copyable to device memory"
);

} // End namespace Foam

#endif
