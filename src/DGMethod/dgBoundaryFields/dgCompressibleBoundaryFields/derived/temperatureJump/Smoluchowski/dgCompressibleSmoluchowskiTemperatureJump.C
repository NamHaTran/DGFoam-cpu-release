/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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

\*---------------------------------------------------------------------------*/

#include "dgCompressibleSmoluchowskiTemperatureJump.H"
#include "addToRunTimeSelectionTable.H"
#include "constants.H"
#include "dgThermoConservative.H"
#include "mathematicalConstants.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleSmoluchowskiTemperatureJump, 0);
addToRunTimeSelectionTable
(
    dgCompressibleTemperatureJumpModel,
    dgCompressibleSmoluchowskiTemperatureJump,
    dictionary
);

dgCompressibleSmoluchowskiTemperatureJump::
dgCompressibleSmoluchowskiTemperatureJump
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleTemperatureJumpModel(patch, dgMesh, thermo, dict),
    accommodationCoeff_(dict.lookupOrDefault<scalar>("accommodationCoeff", 1)),
    gamma_(dict.lookupOrDefault<scalar>("gamma", 1.4)),
    useThermoGamma_(dict.lookupOrDefault<bool>("useThermoGamma", true))
{
    if (accommodationCoeff_ <= SMALL || accommodationCoeff_ > 2)
    {
        FatalIOErrorInFunction(dict)
            << "Entry accommodationCoeff must satisfy "
            << "0 < accommodationCoeff <= 2"
            << exit(FatalIOError);
    }
}


scalar dgCompressibleSmoluchowskiTemperatureJump::TJump
(
    const dgCompressibleBoundaryState& state,
    const scalar Twall
) const
{
    /*
     * Smoluchowski temperature jump:
     *
     *   L_T = nu sqrt((rho/p) pi/2)
     *       * 2 gamma/(Pr (gamma + 1))
     *       * (2 - alphaT)/alphaT
     *
     * with alphaT = accommodationCoeff_.  The Robin interpolation below uses
     * the cell-mean temperature as the interior anchor,
     *
     *   grad_n(T) ~= deltaCoeff (T_b - T_mean),
     *
     * and is equivalent to T_b = (T_wall + deltaCoeff L_T T_mean)
     *                    /(1 + deltaCoeff L_T).
     */
    const scalar rhoMinus = max(state.rhoMinus, SMALL);
    const scalar TMean = thermo_.TMean(state.cellID);
    const scalar pMean = thermo_.eos().calcPFromRhoT(rhoMinus, TMean);

    const scalar muMean = thermo_.transport().calcMu(TMean);
    const scalar Pr = thermo_.transport().calcPr(TMean);
    const scalar Cp = thermo_.thermo().calcCp(TMean);
    const scalar Cv = thermo_.thermo().calcCv(TMean);
    const scalar gamma =
        useThermoGamma_ ? thermo_.thermo().calcGamma(Cp, Cv) : gamma_;
    const scalar psiMean = rhoMinus/max(pMean, SMALL);
    const scalar nuMean = muMean/rhoMinus;

    const scalar jumpLength =
        nuMean
       *sqrt(psiMean*constant::mathematical::piByTwo)
       *scalar(2)*gamma/(Pr*(gamma + scalar(1)))
       *(scalar(2) - accommodationCoeff_)/accommodationCoeff_;

    const scalar valueFraction =
        scalar(1)/(scalar(1) + state.normalDeltaCoeff*jumpLength);

    const scalar TJumpValue =
        valueFraction*Twall + (scalar(1) - valueFraction)*TMean;

    writeBoundaryTemperature(state, TJumpValue);

    return TJumpValue;
}


void dgCompressibleSmoluchowskiTemperatureJump::writeGpuConfig
(
    dgDeviceCompressibleTemperatureJumpConfig& config
) const
{
    config = {};
    config.modelId = modelId();
    config.params.smoluchowski.accommodationCoeff_ = accommodationCoeff_;
    config.params.smoluchowski.gamma_ = gamma_;
    config.params.smoluchowski.useThermoGamma_ = useThermoGamma_;
}

} // End namespace Foam

// ************************************************************************* //
