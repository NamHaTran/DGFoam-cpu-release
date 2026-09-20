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
DGF_ADD_TO_RUNTIME_SELECTION_AND_MODEL_ID_TABLE
(
    dgCompressibleVelocitySlipModel,
    dgCompressibleMaxwellVelocitySlip,
    dictionary,
    dgCompressibleVelocitySlipFamily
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

bool dgCompressibleMaxwellVelocitySlip::calcGradU
(
    const dgCompressibleBoundaryState& state,
    const vector& Uwall,
    const vector& UMinus,
    tensor& gradUBC
) const
{
    const scalar rhoMean =
        max(rho_.dof()[state.cellID].dof()[0], scalar(1e-12));
    const vector UMean = rhoU_.dof()[state.cellID].dof()[0]/rhoMean;
    const scalar EMean = thermo_.E().dof()[state.cellID].dof()[0];
    const scalar heMean = EMean/rhoMean - scalar(0.5)*magSqr(UMean);
    const scalar TMean =
        thermo_.calcTemperatureFromRhoHe(state.cellID, rhoMean, heMean);
    const scalar pBC = thermo_.eos().calcPFromRhoT(rhoMean, TMean);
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

    vector snGradU = (Uwall - UMinus)/slipLength;

    if (curvature_)
    {
        const tensor PImc = muBC
           *
            (
                state.gradUMinus.T()
              - (scalar(2)/scalar(3))*tr(state.gradUMinus)*tensor::I
            );
        snGradU -= (state.n & PImc)/muBC;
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


void dgCompressibleMaxwellVelocitySlip::writeGpuConfig
(
    dgDeviceCompressibleVelocitySlipConfig& config
) const
{
    config = {};
    config.modelFamilyId = modelFamilyId();
    config.modelId = modelId();
    config.params.maxwell.accommodationCoeff_ = accommodationCoeff_;
    config.params.maxwell.thermalCreep_ = thermalCreep_;
    config.params.maxwell.curvature_ = curvature_;
}

} // End namespace Foam

// ************************************************************************* //
