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
void dgCompressibleFixedProfileBoundaryField::updateConservativeFieldStates
(
    const label cellID,
    const label faceLocalID,
    const label localGauss,
    const vector&,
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
    const auto& rhoFace =
        thermo_.rho().gaussFields()[cellID].faceField();
    const label patchFaceID = dgMesh_.getLocalFaceID
    (
        rhoFace.globalFaceID(faceLocalID),
        patch_.index()
    );

    const scalar rhoM = max(rhoMinus, scalar(SMALL));
    const vector UM = rhoUMinus/rhoM;
    const scalar heM = EMinus/rhoM - 0.5*magSqr(UM);
    const scalar pM = thermo_.calcPressureFromRhoHe(cellID, rhoM, heM);
    const scalar TM = thermo_.calcTemperatureFromRhoHe(cellID, rhoM, heM);

    const scalar pBC = hasP_ ? pBC_[patchFaceID][localGauss] : pM;
    const scalar TBC = hasT_ ? TBC_[patchFaceID][localGauss] : TM;
    const vector UBC = hasU_ ? UBC_[patchFaceID][localGauss] : UM;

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

    primitiveToConservative
    (
        pBC,
        TBC,
        UBC,
        rhoBC,
        rhoUBC,
        EBC
    );

    primitiveToConservative
    (
        pPlus,
        TPlus,
        UPlus,
        rhoPlus,
        rhoUPlus,
        EPlus
    );
}

// ************************************************************************* //
