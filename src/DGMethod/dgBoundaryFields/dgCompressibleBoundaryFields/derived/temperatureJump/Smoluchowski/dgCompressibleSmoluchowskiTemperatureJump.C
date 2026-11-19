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
#include "constants.H"
#include "dgThermoConservative.H"
#include "mathematicalConstants.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleSmoluchowskiTemperatureJump, 0);
DGF_REGISTER_MODEL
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


scalar dgCompressibleSmoluchowskiTemperatureJump::jumpLength
(
    const dgCompressibleBoundaryState& state
) const
{
    scalar pBC = state.centrePressure;
    if (!state.useCellCentre)
    {
        const scalar rhoMean =
            max(rho_.dof()[state.cellID].dof()[0], scalar(1e-12));
        const vector UMean = rhoU_.dof()[state.cellID].dof()[0]/rhoMean;
        const scalar EMean = thermo_.E().dof()[state.cellID].dof()[0];
        const scalar heMean = EMean/rhoMean - scalar(0.5)*magSqr(UMean);
        const scalar TMean =
            thermo_.calcTemperatureFromRhoHe(state.cellID, rhoMean, heMean);
        pBC = thermo_.eos().calcPFromRhoT(rhoMean, TMean);
    }

    const scalar TMid = max(state.TBC, scalar(1e-12));
    const scalar rhoBC =
        max(thermo_.eos().calcRhoFromPT(pBC, TMid), scalar(1e-12));

    const scalar muBC = thermo_.transport().calcMu(TMid);
    const scalar Pr = thermo_.transport().calcPr(TMid);
    const scalar Cp = thermo_.thermo().calcCp(TMid);
    const scalar Cv = thermo_.thermo().calcCv(TMid);
    const scalar gamma =
        useThermoGamma_ ? thermo_.thermo().calcGamma(Cp, Cv) : gamma_;
    const scalar psiBC = rhoBC/max(pBC, scalar(1e-12));
    const scalar nuBC = muBC/rhoBC;

    return
        nuBC
       *sqrt(psiBC*constant::mathematical::piByTwo)
       *scalar(2)*gamma/(Pr*(gamma + scalar(1)))
       *(scalar(2) - accommodationCoeff_)/accommodationCoeff_;
}


scalar dgCompressibleSmoluchowskiTemperatureJump::calcTJump
(
    const dgCompressibleBoundaryState& state,
    const scalar Twall
) const
{
    scalar TReference = state.centreTemperature;
    if (state.useCellCentre)
    {
        TReference += state.gradTMinus & state.tangentialDelta;
    }
    else
    {
        const scalar rhoMean =
            max(rho_.dof()[state.cellID].dof()[0], scalar(1e-12));
        const vector UMean = rhoU_.dof()[state.cellID].dof()[0]/rhoMean;
        const scalar EMean = thermo_.E().dof()[state.cellID].dof()[0];
        const scalar heMean = EMean/rhoMean - scalar(0.5)*magSqr(UMean);
        const scalar TMean =
            thermo_.calcTemperatureFromRhoHe(state.cellID, rhoMean, heMean);
        TReference = TMean;
    }
    const scalar deltaCoeff = state.useCellCentre
      ? state.normalDeltaCoeff
      : max(state.normalDeltaCoeff, scalar(1e-12));
    const scalar valueFraction =
        scalar(1)/(scalar(1) + deltaCoeff*jumpLength(state));

    const scalar TJump =
        valueFraction*Twall + (scalar(1) - valueFraction)*TReference;

    // Retain the existing middle trace if extrapolation gives a negative jump.
    return TJump < scalar(0) ? state.TBC : TJump;
}


bool dgCompressibleSmoluchowskiTemperatureJump::calcSnGradT
(
    const dgCompressibleBoundaryState& state,
    const scalar Twall,
    scalar& snGradT
) const
{
    const scalar localJumpLength = jumpLength(state);

    if (!(localJumpLength > scalar(1e-12)))
    {
        return false;
    }

    snGradT = (Twall - state.TBC)/localJumpLength;
    return true;
}


bool dgCompressibleSmoluchowskiTemperatureJump::calcGradT
(
    const dgCompressibleBoundaryState& state,
    const scalar Twall,
    vector& gradTBC
) const
{
    scalar snGradT;
    if (!calcSnGradT(state, Twall, snGradT))
    {
        return false;
    }

    gradTBC =
        state.gradTMinus
      - (state.n & state.gradTMinus)*state.n
      + snGradT*state.n;
    return true;
}


void dgCompressibleSmoluchowskiTemperatureJump::writeGpuConfig
(
    dgDeviceCompressibleTemperatureJumpConfig& config
) const
{
    config = {};
    config.modelFamilyId = modelFamilyId();
    config.modelId = modelId();
    dgDeviceCompressibleSmoluchowskiTemperatureJumpParams params{};
    params.accommodationCoeff_ = accommodationCoeff_;
    params.gamma_ = gamma_;
    params.useThermoGamma_ = useThermoGamma_;
    config.setParams(params);
}

} // End namespace Foam

// ************************************************************************* //
