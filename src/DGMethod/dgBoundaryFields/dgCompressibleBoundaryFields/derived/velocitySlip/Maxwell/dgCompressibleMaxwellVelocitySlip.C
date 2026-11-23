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

#include "dgCompressibleMaxwellVelocitySlip.H"
#include "dgField.H"
#include "dgGeomMesh.H"
#include "dgThermoConservative.H"
#include "mathematicalConstants.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleMaxwellVelocitySlip, 0);
DGF_REGISTER_MODEL
(
    dgCompressibleVelocitySlipModel,
    dgCompressibleMaxwellVelocitySlip,
    dictionary
);

dgCompressibleMaxwellVelocitySlip::dgCompressibleMaxwellVelocitySlip
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleVelocitySlipModel(patch, dgMesh, thermo, dict),
    accommodationCoeff_(dict.lookupOrDefault<scalar>("accommodationCoeff", 1)),
    thermalCreep_(dict.lookupOrDefault<Switch>("thermalCreep", true)),
    curvature_
    (
        dict.found("curvature")
      ? dict.get<Switch>("curvature")
      : dict.lookupOrDefault<Switch>("cuvature", false)
    )
{
    if (accommodationCoeff_ <= SMALL || accommodationCoeff_ > 2)
    {
        FatalIOErrorInFunction(dict)
            << "Entry accommodationCoeff must satisfy "
            << "0 < accommodationCoeff <= 2"
            << exit(FatalIOError);
    }
}

scalar dgCompressibleMaxwellVelocitySlip::jumpLength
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
    const scalar rhoBC = thermo_.eos().calcRhoFromPT(pBC, state.TBC);
    const scalar rhoSafe = max(rhoBC, scalar(1e-12));
    const scalar muBC = thermo_.transport().calcMu(state.TBC);
    const scalar nuBC = muBC/rhoSafe;
    const scalar psiBC = rhoSafe/max(pBC, scalar(1e-12));

    return
        nuBC
       *sqrt(psiBC*constant::mathematical::piByTwo)
       *(scalar(2) - accommodationCoeff_)/accommodationCoeff_;
}


tensor dgCompressibleMaxwellVelocitySlip::cellMeanGradU(const label cellI) const
{
    const scalar rho = max(rho_.dof()[cellI].dof()[0], scalar(1e-12));
    const vector U = rhoU_.dof()[cellI].dof()[0]/rho;
    return
        (thermo_.SRhoU().dof()[cellI].dof()[0]
       - U*thermo_.SRho().dof()[cellI].dof()[0])/rho;
}


tensor dgCompressibleMaxwellVelocitySlip::calcTauMC
(
    const scalar muBC,
    const tensor& gradU
)
{
    return muBC
       *
        (
            gradU.T()
          - (scalar(2)/scalar(3))*tr(gradU)*tensor::I
        );
}


bool dgCompressibleMaxwellVelocitySlip::calcGradU
(
    const dgCompressibleBoundaryState& state,
    const vector& Uwall,
    const vector& UMid,
    tensor& gradUBC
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
    const scalar rhoBC = thermo_.eos().calcRhoFromPT(pBC, state.TBC);
    const scalar rhoSafe = max(rhoBC, scalar(1e-12));
    const scalar muBC = thermo_.transport().calcMu(state.TBC);
    const scalar nuBC = muBC/rhoSafe;
    const scalar psiBC = rhoSafe/max(pBC, scalar(1e-12));
    const scalar slipLength =
        nuBC
       *sqrt(psiBC*constant::mathematical::piByTwo)
       *(scalar(2) - accommodationCoeff_)/accommodationCoeff_;

    if (!(slipLength > scalar(1e-12)))
    {
        return false;
    }

    vector snGradU = (Uwall - UMid)/slipLength;

    if (curvature_)
    {
        // Previous face-trace form: const tensor tauMC = calcTauMC(muBC, state.gradUMinus);
        const tensor tauMC = calcTauMC(muBC, cellMeanGradU(state.cellID));
        snGradU -= (tauMC & state.n)/muBC;
    }

    if (thermalCreep_)
    {
        const scalar creepFactor =
            scalar(3)*nuBC
           /(scalar(4)*max(state.TBC, scalar(1e-12))*slipLength);
        snGradU -= creepFactor*state.gradTMinus;
    }

    vector correction = snGradU - (state.gradUMinus & state.n);
    correction -= (correction & state.n)*state.n;
    gradUBC = state.gradUMinus + correction*state.n;

    return true;
}


vector dgCompressibleMaxwellVelocitySlip::calcUSlip
(
    const dgCompressibleBoundaryState& state,
    const vector& Uwall
) const
{
    vector UReference = state.centreVelocity;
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
        UReference = UMean;
    }
    const scalar rhoBC = max
    (
        thermo_.eos().calcRhoFromPT(pBC, state.TBC),
        scalar(1e-12)
    );
    const scalar muBC = thermo_.transport().calcMu(state.TBC);
    const scalar nuBC = muBC/rhoBC;
    const scalar slipLength = jumpLength(state);
    const scalar deltaCoeff = state.useCellCentre
      ? state.normalDeltaCoeff
      : max(state.normalDeltaCoeff, scalar(1e-12));
    const scalar valueFraction =
        scalar(1)/(scalar(1) + deltaCoeff*slipLength);

    vector correction(Zero);
    if (curvature_ && slipLength > scalar(0))
    {
        // Previous face-trace form: const tensor tauMC = calcTauMC(muBC, state.gradUMinus);
        const tensor tauMC = calcTauMC(muBC, cellMeanGradU(state.cellID));
        correction += (slipLength/muBC)*(tauMC & state.n);
    }
    if (thermalCreep_)
    {
        correction += scalar(3)*nuBC
           /(scalar(4)*max(state.TBC, scalar(1e-12)))*state.gradTMinus;
    }

    // Each velocity component uses its interior tangential derivative.
    if (state.useCellCentre)
    {
        UReference += state.gradUMinus & state.tangentialDelta;
    }
    vector slip =
        (scalar(1) - valueFraction)*(UReference - Uwall)
      - valueFraction*correction;
    slip -= (slip & state.n)*state.n;
    return Uwall + slip;
}


void dgCompressibleMaxwellVelocitySlip::writeGpuConfig
(
    dgDeviceCompressibleVelocitySlipConfig& config
) const
{
    config = {};
    config.modelFamilyId = modelFamilyId();
    config.modelId = modelId();
    dgDeviceCompressibleMaxwellVelocitySlipParams params{};
    params.accommodationCoeff_ = accommodationCoeff_;
    params.thermalCreep_ = thermalCreep_;
    params.curvature_ = curvature_;
    config.setParams(params);
}

} // End namespace Foam

// ************************************************************************* //
