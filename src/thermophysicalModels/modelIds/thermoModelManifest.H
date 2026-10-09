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
    thermoModelManifest.H

Description
    Shared CPU/GPU model manifests for thermophysical runtime-selection
    families.

SourceFiles
    thermoModelFamilies.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_thermoModelManifest_H
#define Foam_thermoModelManifest_H

#include "idRegistry.H"

namespace Foam
{

class sensibleInternalEnergy;
class idealGas;
class pengRobinson;
class constantCp;
class Sutherland;
class powerVHS;
class constantTransport;
class rhoBasedConservative;

struct dgDeviceSensibleInternalEnergyParams;
struct dgDeviceIdealGasParams;
struct dgDevicePengRobinsonParams;
struct dgDeviceConstantCpParams;
struct dgDeviceSutherlandParams;
struct dgDevicePowerVHSParams;
struct dgDeviceConstantTransportParams;
struct dgDeviceRhoBasedConservativeParams;

namespace gpuThermo
{
struct SensibleInternalEnergy;
struct IdealGas;
struct PengRobinson;
struct ConstantCp;
struct Sutherland;
struct PowerVHS;
struct ConstantTransport;
class gpuRhoBasedConservative;
}

/** Tag for the runtime-selected energy-model family. */
DGF_DECLARE_MODEL_FAMILY(thermoEnergyFamily, 100);

/** Tag for the runtime-selected equation-of-state family. */
DGF_DECLARE_MODEL_FAMILY(thermoEquationOfStateFamily, 101);

/** Tag for the runtime-selected thermodynamic-law family. */
DGF_DECLARE_MODEL_FAMILY(thermoLawFamily, 102);

/** Tag for the runtime-selected transport-law family. */
DGF_DECLARE_MODEL_FAMILY(thermoTransportFamily, 103);

/** Tag for the runtime-selected conservative-thermo family. */
DGF_DECLARE_MODEL_FAMILY(thermoConservativeFamily, 104);

/** Marker policy: thermo tables are uploaded by gpuThermoPhysicInterface. */
struct thermoModelIdGpuPolicy {};

DGF_ENABLE_MODEL_FAMILY_FOR_GPU(thermoEnergyFamily, thermoModelIdGpuPolicy);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU(thermoEquationOfStateFamily, thermoModelIdGpuPolicy);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU(thermoLawFamily, thermoModelIdGpuPolicy);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU(thermoTransportFamily, thermoModelIdGpuPolicy);
DGF_ENABLE_MODEL_FAMILY_FOR_GPU(thermoConservativeFamily, thermoModelIdGpuPolicy);

/** Models in the energy family. */
#define DGF_THERMO_ENERGY_MODELS(Model)                                     \
    Model                                                                   \
    (                                                                       \
        thermoEnergyFamily, sensibleInternalEnergy,                         \
        gpuThermo::SensibleInternalEnergy, 1, GPU_REQUIRED,                 \
        dgDeviceSensibleInternalEnergyParams                                \
    )

/** Models in the equation-of-state family. */
#define DGF_THERMO_EQUATION_OF_STATE_MODELS(Model)                          \
    Model                                                                   \
    (                                                                       \
        thermoEquationOfStateFamily, idealGas,                              \
        gpuThermo::IdealGas, 1, GPU_REQUIRED, dgDeviceIdealGasParams        \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        thermoEquationOfStateFamily, pengRobinson,                          \
        gpuThermo::PengRobinson, 2, GPU_REQUIRED,                           \
        dgDevicePengRobinsonParams                                          \
    )

/** Models in the thermodynamic-law family. */
#define DGF_THERMO_LAW_MODELS(Model)                                        \
    Model                                                                   \
    (                                                                       \
        thermoLawFamily, constantCp,                                        \
        gpuThermo::ConstantCp, 1, GPU_REQUIRED, dgDeviceConstantCpParams    \
    )

/** Models in the transport-law family. */
#define DGF_THERMO_TRANSPORT_MODELS(Model)                                  \
    Model                                                                   \
    (                                                                       \
        thermoTransportFamily, Sutherland,                                  \
        gpuThermo::Sutherland, 1, GPU_REQUIRED, dgDeviceSutherlandParams    \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        thermoTransportFamily, powerVHS,                                    \
        gpuThermo::PowerVHS, 2, GPU_REQUIRED, dgDevicePowerVHSParams        \
    )                                                                       \
    Model                                                                   \
    (                                                                       \
        thermoTransportFamily, constantTransport,                           \
        gpuThermo::ConstantTransport, 3, GPU_REQUIRED,                      \
        dgDeviceConstantTransportParams                                     \
    )

/** Models in the conservative-thermo family. */
#define DGF_THERMO_CONSERVATIVE_MODELS(Model)                               \
    Model                                                                   \
    (                                                                       \
        thermoConservativeFamily, rhoBasedConservative,                     \
        gpuThermo::gpuRhoBasedConservative, 1, GPU_REQUIRED,                \
        dgDeviceRhoBasedConservativeParams                                  \
    )

DGF_DECLARE_MODEL_MANIFEST(DGF_THERMO_ENERGY_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_THERMO_EQUATION_OF_STATE_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_THERMO_LAW_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_THERMO_TRANSPORT_MODELS);
DGF_DECLARE_MODEL_MANIFEST(DGF_THERMO_CONSERVATIVE_MODELS);

} // End namespace Foam

#endif

// ************************************************************************* //
