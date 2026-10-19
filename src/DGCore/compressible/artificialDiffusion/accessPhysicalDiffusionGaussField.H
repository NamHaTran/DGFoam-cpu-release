/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

File
    accessPhysicalDiffusionGaussField.H

Description
    Local effective transport expressions for Physical shock capturing.

\*---------------------------------------------------------------------------*/

// Effective coefficients are local temporaries. Molecular muG/kappaG remain
// available unchanged to slip/jump, thermo, and Franz-Durst mass diffusion.
tmp<GaussField<scalar>> tPhysicalMu;
tmp<GaussField<scalar>> tPhysicalKappa;
if (physicalDiffusion.enabled())
{
    const auto& av = physicalDiffusion.muAV().gaussFields()[cellI];
    const auto& coeffs = physicalDiffusion.coeffs();
    tPhysicalMu = dg::evaluate<scalar>
    (
        dg::expr(muG) + dg::expr(av), cellI, &dgMesh
    );
    tPhysicalKappa = dg::evaluate<scalar>
    (
        dg::expr(kappaG) + (coeffs.Cp/coeffs.PrAV)*dg::expr(av), cellI, &dgMesh
    );
}
const GaussField<scalar>& viscousMuG =
    physicalDiffusion.enabled() ? tPhysicalMu() : muG;
const GaussField<scalar>& viscousKappaG =
    physicalDiffusion.enabled() ? tPhysicalKappa() : kappaG;
