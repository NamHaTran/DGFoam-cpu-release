/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\/     A nd           | www.openfoam.com
     \/                   |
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
    Foam::dgDeviceThermoConfig

Description
    Trivially-copyable thermophysical model configuration for GPU execution.

    The configuration stores stable model IDs and the numeric coefficients of
    the selected conservative, equation-of-state, thermodynamic, transport,
    and energy models. Each model category uses its model ID as the tag for
    the corresponding parameter union.

    CPU thermophysical models validate dictionary input and pack the active
    union members. The resulting object contains no owning containers,
    references, virtual functions, or host pointers and can be copied directly
    to device memory.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuThermoConfig_H
#define Foam_gpuThermoConfig_H

#include "label.H"
#include "scalar.H"

#include <type_traits>

namespace Foam
{

/*---------------------------------------------------------------------------*\
                 Struct dgDeviceThermoModelIds Declaration
\*---------------------------------------------------------------------------*/

/**
 * \struct Foam::dgDeviceThermoModelIds
 * \brief Stable IDs for the complete selected thermophysical hierarchy
 */
struct dgDeviceThermoModelIds
{
    /** Selected energy model ID */
    label energyModel;

    /** Selected equation-of-state model ID */
    label eqnOfStateModel;

    /** Selected thermodynamic-law model ID */
    label thermoModel;

    /** Selected transport-law model ID */
    label transportModel;

    /** Selected conservative thermodynamics wrapper ID */
    label thermoConservativeType;
};

/*---------------------------------------------------------------------------*\
                  Equation-of-state parameter payloads
\*---------------------------------------------------------------------------*/

/** Device coefficients for the ideal-gas equation of state. */
struct dgDeviceIdealGasParams
{
    /** Specific gas constant [J/(kg.K)] */
    scalar R;
};

/** Device coefficients for the Peng-Robinson equation of state. */
struct dgDevicePengRobinsonParams
{
    /** Specific gas constant [J/(kg.K)] */
    scalar R;

    /** Critical temperature [K] */
    scalar Tc;

    /** Critical pressure [Pa] */
    scalar Pc;

    /** Pitzer acentric factor [-] */
    scalar omega;

    /** Peng-Robinson temperature-shape coefficient [-] */
    scalar fw;

    /** Precomputed attraction coefficient */
    scalar aCoeff;

    /** Precomputed co-volume coefficient */
    scalar bCoeff;

    /** Reference ideal-gas constant-pressure heat capacity [J/(kg.K)] */
    scalar cpIdeal;

    /** Reference ideal-gas constant-volume heat capacity [J/(kg.K)] */
    scalar cvIdeal;

    /** Reference ideal-gas heat-capacity ratio [-] */
    scalar gammaIdeal;
};

/**
 * \brief Tagged equation-of-state parameter union
 *
 * \c modelId identifies the active member of \c params.
 */
struct dgDeviceEqnOfStateConfig
{
    /** Active equation-of-state model ID */
    label modelId;

    /** Parameters for the active equation-of-state model */
    union
    {
        dgDeviceIdealGasParams idealGas;
        dgDevicePengRobinsonParams pengRobinson;
    } params;
};

/*---------------------------------------------------------------------------*\
                  Thermodynamic-law parameter payloads
\*---------------------------------------------------------------------------*/

/** Device coefficients for the constant-Cp thermodynamic law. */
struct dgDeviceConstantCpParams
{
    /** Constant-pressure heat capacity [J/(kg.K)] */
    scalar Cp;

    /** Specific gas constant [J/(kg.K)] */
    scalar R;

    /** Constant-volume heat capacity [J/(kg.K)] */
    scalar Cv;

    /** Heat-capacity ratio [-] */
    scalar gamma;
};

/** Tagged thermodynamic-law parameter union. */
struct dgDeviceThermoLawConfig
{
    /** Active thermodynamic-law model ID */
    label modelId;

    /** Parameters for the active thermodynamic-law model */
    union
    {
        dgDeviceConstantCpParams constantCp;
    } params;
};

/*---------------------------------------------------------------------------*\
                    Transport-law parameter payloads
\*---------------------------------------------------------------------------*/

/** Device coefficients for Sutherland transport. */
struct dgDeviceSutherlandParams
{
    /** Sutherland viscosity coefficient */
    scalar As;

    /** Sutherland temperature [K] */
    scalar S;

    /** Constant Prandtl number [-] */
    scalar Pr;
};

/** Device coefficients for variable-hard-sphere power-law transport. */
struct dgDevicePowerVHSParams
{
    /** Molecular mass [g/mol] */
    scalar molMass;

    /** Reference molecular diameter [m] */
    scalar dRef;

    /** Reference temperature [K] */
    scalar TRef;

    /** VHS power-law exponent [-] */
    scalar omega;

    /** Constant Prandtl number [-] */
    scalar Pr;

    /** Boltzmann constant [J/K] */
    scalar kB;

    /** Avogadro constant [1/mol] */
    scalar NA;

    /** Precomputed reference viscosity [kg/(m.s)] */
    scalar muRef;
};

/** Tagged transport-law parameter union. */
struct dgDeviceTransportConfig
{
    /** Active transport-law model ID */
    label modelId;

    /** Parameters for the active transport-law model */
    union
    {
        dgDeviceSutherlandParams Sutherland;
        dgDevicePowerVHSParams powerVHS;
    } params;
};

/*---------------------------------------------------------------------------*\
                      Energy-model parameter payloads
\*---------------------------------------------------------------------------*/

/** Device settings for the sensible-internal-energy model. */
struct dgDeviceSensibleInternalEnergyParams
{
    /** Stored energy-variable type encoded from energy::heType */
    label heType;
};

/** Tagged energy-model parameter union. */
struct dgDeviceEnergyConfig
{
    /** Active energy model ID */
    label modelId;

    /** Parameters for the active energy model */
    union
    {
        dgDeviceSensibleInternalEnergyParams sensibleInternalEnergy;
    } params;
};

/*---------------------------------------------------------------------------*\
               Conservative-thermodynamics parameter payloads
\*---------------------------------------------------------------------------*/

/** Device settings for density-based conservative thermodynamics. */
struct dgDeviceRhoBasedConservativeParams
{
    /** Non-zero when Franz-Durst self-diffusion is enabled */
    label selfDiffusion;

    /** Scale applied to the self-diffusion mass flux */
    scalar selfDiffCoeffScale;
};

/** Tagged conservative-thermodynamics parameter union. */
struct dgDeviceThermoConservativeConfig
{
    /** Active conservative thermodynamics wrapper ID */
    label modelId;

    /** Parameters for the active conservative thermodynamics wrapper */
    union
    {
        dgDeviceRhoBasedConservativeParams rhoBasedConservative;
    } params;
};

/*---------------------------------------------------------------------------*\
                    Struct dgDeviceThermoConfig Declaration
\*---------------------------------------------------------------------------*/

/**
 * \struct Foam::dgDeviceThermoConfig
 * \brief Complete POD thermophysical configuration copied to the device
 *
 * Each category config stores the active model ID beside its parameter union.
 * The duplicated \c modelIds summary provides compact dispatch metadata for
 * kernels and preserves compatibility with existing model-ID consumers.
 */
struct dgDeviceThermoConfig
{
    /** Compact summary of all selected model IDs */
    dgDeviceThermoModelIds modelIds;

    /** Conservative thermodynamics wrapper and settings */
    dgDeviceThermoConservativeConfig conservative;

    /** Equation-of-state model and coefficients */
    dgDeviceEqnOfStateConfig eqnOfState;

    /** Thermodynamic-law model and coefficients */
    dgDeviceThermoLawConfig thermo;

    /** Transport-law model and coefficients */
    dgDeviceTransportConfig transport;

    /** Energy model and settings */
    dgDeviceEnergyConfig energy;
};

// Device upload relies on a direct byte-wise copy of this complete payload.
static_assert
(
    std::is_trivially_copyable<dgDeviceThermoConfig>::value,
    "dgDeviceThermoConfig must remain directly copyable to device memory"
);

} // End namespace Foam

#endif

// ************************************************************************* //
