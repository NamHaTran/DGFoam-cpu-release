/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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
    dgCompressibleBoundaryField/updateConservativeFieldStatesI.H

Description
    Default conservative ghost-state and boundary-value update.

\*---------------------------------------------------------------------------*/

/**
 * \brief Update conservative ghost and physical boundary states.
 *
 * \details
 * Copies the interior state to both the ghost and physical boundary states.
 *
 * \param cellID Owner cell index.
 * \param faceLocalID Local face index on the owner cell.
 * \param localGauss Local Gauss-point index on the face.
 * \param n Outward unit normal of the owner cell.
 * \param rhoMinus Interior density.
 * \param rhoUMinus Interior momentum.
 * \param EMinus Interior total energy.
 * \param rhoPlus Ghost density.
 * \param rhoUPlus Ghost momentum.
 * \param EPlus Ghost total energy.
 * \param rhoBC Physical boundary density.
 * \param rhoUBC Physical boundary momentum.
 * \param EBC Physical boundary total energy.
 */
inline void Foam::dgCompressibleBoundaryField::updateConservativeFieldStates
(
    const label,
    const label,
    const label,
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
    rhoPlus = rhoMinus;
    rhoUPlus = rhoUMinus;
    EPlus = EMinus;
    rhoBC = rhoMinus;
    rhoUBC = rhoUMinus;
    EBC = EMinus;
}

// ************************************************************************* //
