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
    gpuAUSMConfig.H

Description
    AUSM0-AUSM3 coefficients shared by CPU and GPU flux solvers.

\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuAUSMConfig_H
#define Foam_gpuAUSMConfig_H

#include "label.H"
#include "scalar.H"

namespace Foam
{

/** Device IDs matching the CPU AUSM coefficient sets. */
enum class dgDeviceAUSMVariant : label
{
    ausm0,
    ausm1,
    ausm2,
    ausm3
};

/** Selected AUSM coefficients and equation selection uploaded to the GPU. */
struct dgDeviceAUSMFluxSolverParams
{
    /** Selected coefficient set, using dgDeviceAUSMVariant IDs. */
    label variant;

    /** Mach-split polynomial coefficient. */
    scalar beta;

    /** Pressure-split polynomial coefficient. */
    scalar alpha;

    /** Pressure-difference Mach correction coefficient. */
    scalar Kp;

    /** Velocity-difference pressure correction coefficient. */
    scalar Ku;

    /** Pressure-difference sensor coefficient. */
    scalar sigma;

    /** Lower Mach-number bound for AUSM3. */
    scalar Mco;

    /** Enable pressure-difference Mach correction. */
    label usePressureMachCorrection;

    /** Enable velocity-difference pressure correction. */
    label useVelocityPressureCorrection;

    /** Equation selection for the single-expression launch interface. */
    label equationType;
};

/** Compare numerical coefficients independently of the transported equation. */
inline bool sameAUSMFluxParameters
(
    const dgDeviceAUSMFluxSolverParams& left,
    const dgDeviceAUSMFluxSolverParams& right
)
{
    return left.variant == right.variant
        && left.beta == right.beta && left.alpha == right.alpha
        && left.Kp == right.Kp && left.Ku == right.Ku
        && left.sigma == right.sigma && left.Mco == right.Mco
        && left.usePressureMachCorrection == right.usePressureMachCorrection
        && left.useVelocityPressureCorrection == right.useVelocityPressureCorrection;
}

} // End namespace Foam

#endif

// ************************************************************************* //
