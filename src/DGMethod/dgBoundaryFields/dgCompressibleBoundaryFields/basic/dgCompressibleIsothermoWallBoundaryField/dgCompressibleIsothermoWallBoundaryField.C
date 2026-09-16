/*---------------------------------------------------------------------------*\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     |
    \\\\  /    A nd           | www.openfoam.com
     \\\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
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

#include "dgCompressibleIsothermoWallBoundaryField.H"
#include "dgCompressibleTemperatureJumpModel.H"
#include "dgCompressibleVelocitySlipModel.H"
#include "dgThermoConservative.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleIsothermoWallBoundaryField, 0);
addToRunTimeSelectionTable
(
    dgCompressibleBoundaryField,
    dgCompressibleIsothermoWallBoundaryField,
    dictionary
);

dgCompressibleIsothermoWallBoundaryField::
dgCompressibleIsothermoWallBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    UField_(dict.lookupOrDefault<word>("UField", word("U"))),
    TField_(dict.lookupOrDefault<word>("TField", word("T"))),
    U_(dgMesh.getFvMesh().lookupObject<dgField<vector>>(UField_)),
    T_(dgMesh.getFvMesh().lookupObject<dgField<scalar>>(TField_)),
    TWall_(dict.get<scalar>("TValue")),
    enableUSlip_(dict.lookupOrDefault<bool>("enableUSlip", false)),
    enableTJump_(dict.lookupOrDefault<bool>("enableTJump", false)),
    UWall_(dict.lookupOrDefault<vector>("Uwall", vector::zero)),
    USlipModel_(nullptr),
    TJumpModel_(nullptr),
    gpuUSlipConfig_(),
    gpuTJumpConfig_(),
    Uslip_(UWall_),
    Tjump_(TWall_),
    rhoBC_(Zero),
    rhoUBC_(Zero),
    EBC_(Zero)
{
    gpuUSlipConfig_.modelId =
        derivedBoundaryVelocitySlipIds::toLabel
        (
            derivedBoundaryVelocitySlipIds::velocitySlipModel::
                velocitySlipBase
        );
    gpuTJumpConfig_.modelId =
        derivedBoundaryTemperatureJumpIds::toLabel
        (
            derivedBoundaryTemperatureJumpIds::temperatureJumpModel::
                temperatureJumpBase
        );

    if (enableUSlip_)
    {
        const dictionary& coeffDict =
            dict.found("USlipCoefficients")
          ? dict.subDict("USlipCoefficients")
          : dictionary::null;

        USlipModel_ = dgCompressibleVelocitySlipModel::New
        (
            dict.get<word>("USlipModel"),
            patch,
            dgMesh,
            thermo,
            coeffDict
        );
        USlipModel_->writeGpuConfig(gpuUSlipConfig_);
    }

    if (enableTJump_)
    {
        const dictionary& coeffDict =
            dict.found("TJumpCoefficients")
          ? dict.subDict("TJumpCoefficients")
          : dictionary::null;

        TJumpModel_ = dgCompressibleTemperatureJumpModel::New
        (
            dict.get<word>("TJumpModel"),
            patch,
            dgMesh,
            thermo,
            coeffDict
        );
        TJumpModel_->writeGpuConfig(gpuTJumpConfig_);
    }
}


scalar dgCompressibleIsothermoWallBoundaryField::patchDeltaCoeff
(
    const label cellID,
    const label faceLocalID
) const
{
    const label globalFaceID = dgMesh_.cells()[cellID]->faces()[faceLocalID];
    const label patchFaceID =
        dgMesh_.getLocalFaceID(globalFaceID, patch_.index());

    return patch_.deltaCoeffs()[patchFaceID];
}


dgCompressibleBoundaryState
dgCompressibleIsothermoWallBoundaryField::makeBoundaryState
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    const scalar TBC,
    const scalar rhoPlus,
    const vector& rhoUPlus,
    const scalar EPlus
) const
{
    dgCompressibleBoundaryState state;

    state.cellID = cellID;
    state.faceLocalID = faceLocalID;
    state.localGauss = localGauss;
    state.n = n;
    state.normalDeltaCoeff = patchDeltaCoeff(cellID, faceLocalID);
    state.rhoMinus = rhoMinus;
    state.rhoUMinus = rhoUMinus;
    state.EMinus = EMinus;
    state.rhoPlus = rhoPlus;
    state.rhoUPlus = rhoUPlus;
    state.EPlus = EPlus;
    state.TBC = TBC;
    state.gradUMinus =
        thermo_.gradU().gaussFields()[cellID]
            .faceField().minusValueOnFace(faceLocalID, localGauss);
    state.gradTMinus =
        thermo_.gradT().gaussFields()[cellID]
            .faceField().minusValueOnFace(faceLocalID, localGauss);

    return state;
}


void dgCompressibleIsothermoWallBoundaryField::prepare
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus
) const
{
    Uslip_ = UWall_;
    Tjump_ = TWall_;

    const scalar TMid =
        T_.gaussFields()[cellID]
            .faceField().midValueOnFace(faceLocalID, localGauss);

    if (enableUSlip_ || enableTJump_)
    {
        const dgCompressibleBoundaryState state = makeBoundaryState
        (
            cellID,
            faceLocalID,
            localGauss,
            n,
            rhoMinus,
            rhoUMinus,
            EMinus,
            TMid
        );

        if (enableUSlip_)
        {
            Uslip_ = USlipModel_->USlip(state, UWall_);
        }

        if (enableTJump_)
        {
            Tjump_ = TJumpModel_->TJump(state, TWall_);
        }
    }

    const scalar rhoMean =
        max(thermo_.rho().dof()[cellID].dof()[0], scalar(SMALL));
    const vector UMean = thermo_.rhoU().dof()[cellID].dof()[0]/rhoMean;
    const scalar heMean =
        thermo_.E().dof()[cellID].dof()[0]/rhoMean - 0.5*magSqr(UMean);
    const scalar pMean =
        thermo_.calcPressureFromRhoHe(cellID, rhoMean, heMean);
    const scalar pBC = pMean;
    const scalar TBC = Tjump_;

    rhoBC_ = thermo_.eos().calcRhoFromPT(pBC, TBC);
    rhoUBC_ = rhoBC_*Uslip_;

    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC_, TBC);
    const scalar kineticEnergyBC = 0.5*magSqr(rhoUBC_)/rhoBC_;

    if (thermo_.heIsInternalEnergy())
    {
        EBC_ = rhoBC_*heBC + kineticEnergyBC;
    }
    else
    {
        EBC_ = rhoBC_*heBC - pBC + kineticEnergyBC;
    }
}

#include "isothermoWallUpdateConservativeFieldStatesI.H"
#include "isothermoWallUpdatePrimitiveFieldStatesI.H"

void dgCompressibleIsothermoWallBoundaryField::checkPatchType() const
{
    if (this->patch_.type() != "wall")
    {
        FatalErrorInFunction
            << "Boundary condition " << this->type() << " can only "
            << "be applied to patch type:\n"
            << "    wall\n"
            << "but patch " << this->patch_.name()
            << " is of type " << this->patch_.type() << nl
            << exit(FatalError);
    }
}

} // End namespace Foam

// ************************************************************************* //
