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

Description
    Cell-loop scratch storage for the CPU conservative flux expressions.
    Include once per residual assembly, before visiting the mesh cells.

\*---------------------------------------------------------------------------*/

/**
 * \file prepareFluxWorkspace.H
 * \brief Bounded scratch fields shared by the CPU residual cell loop.
 *
 * \details Copy assignment refreshes geometry and trace metadata while
 * retaining same-sized List allocations. Borrowed tmp handles preserve the
 * existing PDE-term interface. Every term must be destroyed before its
 * workspace is reused for the next cell.
 */
GaussField<vector> massFluxStorage, energyFluxStorage, energyDiffFluxStorage;
GaussField<vector> selfDiffFluxStorage;
GaussField<tensor> momentumFluxStorage, momentumDiffFluxStorage;
const auto evaluateFlux =
    [](const auto& expression, const auto& prototype, auto& storage)
    {
        storage = prototype;
        dg::assign(storage, expression);
        tmp<std::decay_t<decltype(storage)>> result;
        result.ref(storage);
        return result;
    };

const bool hasGravity = g.value() != vector::zero;

// ************************************************************************* //
