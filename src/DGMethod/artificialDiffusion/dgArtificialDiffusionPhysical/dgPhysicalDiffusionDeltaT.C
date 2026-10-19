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
    dgPhysicalDiffusionDeltaT.C

Description
    Explicit physical diffusion time-step estimates including neighbour traces.

\*---------------------------------------------------------------------------*/

#include "dgArtificialDiffusionPhysical.H"
#include "dgThermoConservative.H"
#include "error.H"

namespace Foam
{

scalar dgArtificialDiffusionPhysical::diffusiveDeltaT
(
    const label cellI,
    const dgField<scalar>& rho
) const
{
    if (!enabled_) return GREAT;
    scalar nuMax = 0;
    auto sample = [&](scalar r, scalar mu, scalar kappa, scalar av)
    {
        const scalar nu = physicalDiffusivity(coeffs_, r, mu, kappa, av);
        if (nu < 0)
        {
            FatalErrorInFunction << "Invalid Physical diffusion state in cell "
                << cellI << abort(FatalError);
        }
        nuMax = max(nuMax, nu);
    };
    const auto& r = rho.gaussFields()[cellI];
    const auto& mu = thermo_.mu().gaussFields()[cellI];
    const auto& k = thermo_.kappa().gaussFields()[cellI];
    const auto& av = muAV_().gaussFields()[cellI];
    forAll(r.cellField(), gp)
    {
        sample(r.cellField()[gp], mu.cellField()[gp], k.cellField()[gp], av.cellField()[gp]);
    }
    const auto& rf = r.faceField();
    for (label f = 0; f < rf.nFaces(); ++f)
    for (label gp = 0; gp < rf.nGaussPerFace(); ++gp)
    {
        sample
        (
            rf.minusValueOnFace(f,gp), mu.faceField().minusValueOnFace(f,gp),
            k.faceField().minusValueOnFace(f,gp), av.faceField().minusValueOnFace(f,gp)
        );
        sample
        (
            rf.plusValueOnFace(f,gp), mu.faceField().plusValueOnFace(f,gp),
            k.faceField().plusValueOnFace(f,gp), av.faceField().plusValueOnFace(f,gp)
        );
    }
    if (nuMax <= VSMALL) return GREAT;
    const scalar h = hOverP_[cellI]*max(scalar(mesh_.pOrder()), scalar(1));
    return coeffs_.diffusiveCFL*sqr(h)/(sqr(sqr(scalar(mesh_.pOrder()+1)))*nuMax);
}

} // End namespace Foam

// ************************************************************************* //
