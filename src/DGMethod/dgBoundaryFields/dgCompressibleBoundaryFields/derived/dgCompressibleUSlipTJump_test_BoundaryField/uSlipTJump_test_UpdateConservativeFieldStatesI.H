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

void dgCompressibleUSlipTJump_test_BoundaryField::evaluateState
(
    const BoundaryPoint& point,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    const auto& TFace = T_.gaussFields()[point.cellID].faceField();
    dgCompressibleBoundaryState state;
    state.cellID = point.cellID;
    state.faceLocalID = point.faceLocalID;
    state.localGauss = point.localGauss;
    state.n = point.n;
    setCellCentreState(state);
    state.rhoMinus = minus.rho;
    state.rhoUMinus = minus.rhoU;
    state.EMinus = minus.E;
    state.TBC = TFace.midValueOnFace(point.faceLocalID, point.localGauss);
    state.gradUMinus = thermo_.gradU().gaussFields()[point.cellID]
        .faceField().minusValueOnFace(point.faceLocalID, point.localGauss);
    // Use the interior gradient for tangential extrapolation and thermal creep.
    state.gradTMinus = thermo_.gradT().gaussFields()[point.cellID]
        .faceField().minusValueOnFace(point.faceLocalID, point.localGauss);

    const scalar TBC = TJumpModel_->calcTJump(state, TWall_);
    state.TBC = TBC;
    const vector UBC = USlipModel_->calcUSlip(state, UWall_);

    // Match the original USlipTJump ghost state.
    const scalar normalMomentum = point.n & minus.rhoU;
    states.plus.rho = minus.rho;
    states.plus.rhoU = minus.rhoU - scalar(2)*normalMomentum*point.n;
    states.plus.E = minus.E;

    // The physical state is evaluated independently of the conservative mean.
    states.mid = dgBoundaryHelper::fromRhoTU(thermo_, minus.rho, TBC, UBC);
}
