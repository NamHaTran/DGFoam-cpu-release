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
    compressibleSymmetryUpdateConservativeFieldStatesI.H

Description
    Conservative ghost states and physical boundary values for symmetry.
    Included inside namespace Foam by dgCompressibleSymmetryBoundaryField.C.

\*---------------------------------------------------------------------------*/

// * * * * * * * * * * * * * *  Member Functions * * * * * * * * * * * * * * //

/**
 * \brief Update conservative ghost and physical boundary states.
 */
void dgCompressibleSymmetryBoundaryField::updateConservativeFieldStates
(
    const label,
    const label,
    const label,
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
    rhoPlus  = rhoMinus;
    rhoUPlus = rhoUMinus
        - (useWeakGhostState(n, rhoUMinus) ? 1.0 : 2.0)
            *(n & rhoUMinus)*n;
    EPlus    = EMinus;
    rhoBC  = rhoMinus;
    rhoUBC = rhoUMinus - (n & rhoUMinus)*n;
    EBC    = EMinus;
}

// ************************************************************************* //
