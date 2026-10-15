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
    dgCompressibleBoundaryField/evaluateStateI.H

Description
    Default conservative ghost-state and boundary-value update.

\*---------------------------------------------------------------------------*/

/**
 * \brief Update conservative ghost and physical boundary states.
 *
 * \details
 * Copies the interior state to both the ghost and physical boundary states.
 *
 * \param point Boundary Gauss-point addressing and outward unit normal.
 * \param minus Interior conservative state.
 * \param states Independent ghost and physical boundary outputs.
 */
inline void Foam::dgCompressibleBoundaryField::evaluateState
(
    const BoundaryPoint&,
    const ConservativeState& minus,
    BoundaryStates& states
) const
{
    states.plus = minus;
    states.mid = minus;
}

// ************************************************************************* //
