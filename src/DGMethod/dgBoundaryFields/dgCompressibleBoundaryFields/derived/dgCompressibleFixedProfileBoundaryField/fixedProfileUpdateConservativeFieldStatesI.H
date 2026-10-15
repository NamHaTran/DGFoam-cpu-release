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
    fixedProfileUpdateConservativeFieldStatesI.H

Description
    Conservative boundary and ghost-state reconstruction for the
    compressible fixed-profile boundary condition.

\*---------------------------------------------------------------------------*/

/**
 * \brief Reconstruct conservative boundary and ghost states.
 *
 * Selected primitive fields use their face-Gauss-point profile values. Unselected
 * fields retain their interior values. The primitive ghost state is reflected
 * about the physical boundary state before both states are converted to
 * conservative form.
 */
void dgCompressibleFixedProfileBoundaryField::evaluateState
(
    const BoundaryPoint& point,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    const auto& rhoFace =
        thermo_.rho().gaussFields()[point.cellID].faceField();
    const label patchFaceID = dgMesh_.getLocalFaceID
    (
        rhoFace.globalFaceID(point.faceLocalID),
        patch_.index()
    );

    const scalar rhoM = max(minus.rho, scalar(SMALL));
    const vector UM = minus.rhoU/rhoM;
    const scalar heM = minus.E/rhoM - 0.5*magSqr(UM);
    const scalar pM = thermo_.calcPressureFromRhoHe(point.cellID, rhoM, heM);
    const scalar TM = thermo_.calcTemperatureFromRhoHe(point.cellID, rhoM, heM);

    const scalar pBC = hasP_ ? pBC_[patchFaceID][point.localGauss] : pM;
    const scalar TBC = hasT_ ? TBC_[patchFaceID][point.localGauss] : TM;
    const vector UBC = hasU_ ? UBC_[patchFaceID][point.localGauss] : UM;

    scalar pPlus = 2*pBC - pM;
    scalar TPlus = 2*TBC - TM;
    const vector UPlus = 2*UBC - UM;

    if (pPlus <= 0)
    {
        pPlus = pBC;
    }

    if (TPlus <= 0)
    {
        TPlus = TBC;
    }

    states.mid = primitiveToConservative(pBC, TBC, UBC);

    states.plus = primitiveToConservative(pPlus, TPlus, UPlus);
}

// ************************************************************************* //
