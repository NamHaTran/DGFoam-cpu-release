/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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

File
    uSlipTJump_test_UpdateConservativeFieldStatesI.H

Description
    Conservative wall and ghost states from reflected slip/jump primitives.

\*---------------------------------------------------------------------------*/

void dgCompressibleUSlipTJump_test_BoundaryField::updateConservativeFieldStates
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector& n,
    const scalar rhoMinus,
    const vector& rhoUMinus,
    const scalar EMinus,
    scalar& rhoPlus,
    vector& rhoUPlus,
    scalar& EPlus,
    scalar& rhoBC,
    vector& rhoUBC,
    scalar& EBC
) const
{
    const auto& TFace = T_.gaussFields()[cellID].faceField();
    const label patchFaceID = dgMesh_.getLocalFaceID
    (
        TFace.globalFaceID(faceLocalID), patch_.index()
    );

    dgCompressibleBoundaryState state;
    state.cellID = cellID;
    state.faceLocalID = faceLocalID;
    state.localGauss = localGauss;
    state.n = n;
    state.normalDeltaCoeff = patch_.deltaCoeffs()[patchFaceID];
    state.rhoMinus = rhoMinus;
    state.rhoUMinus = rhoUMinus;
    state.EMinus = EMinus;
    state.TBC = TFace.midValueOnFace(faceLocalID, localGauss);
    state.gradUMinus = thermo_.gradU().gaussFields()[cellID]
        .faceField().minusValueOnFace(faceLocalID, localGauss);
    // Match the surface temperature gradient used by the GPU slip evaluator.
    state.gradTMinus = thermo_.gradT().gaussFields()[cellID]
        .faceField().midValueOnFace(faceLocalID, localGauss);

    const scalar TBC = TJumpModel_->calcTJump(state, TWall_);
    state.TBC = TBC;
    const vector UBC = USlipModel_->calcUSlip(state, UWall_);

    // Match the original USlipTJump ghost state.
    const scalar normalMomentum = n & rhoUMinus;
    rhoPlus = rhoMinus;
    rhoUPlus = rhoUMinus - scalar(2)*normalMomentum*n;
    EPlus = EMinus;

    // The physical state is evaluated independently of the conservative mean.
    rhoBC = rhoMinus;
    rhoUBC = rhoBC*UBC;
    const scalar heBC = thermo_.calcHeFromRhoT(rhoBC, TBC);
    EBC = rhoBC*(heBC + scalar(0.5)*magSqr(UBC));
    if (!thermo_.heIsInternalEnergy())
    {
        EBC -= thermo_.eos().calcPFromRhoT(rhoBC, TBC);
    }
}
