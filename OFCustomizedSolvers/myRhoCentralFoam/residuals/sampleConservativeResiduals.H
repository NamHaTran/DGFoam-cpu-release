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

\*---------------------------------------------------------------------------*/

/**
 * \file sampleConservativeResiduals.H
 * \brief Assemble the complete spatial RHS before any conservative update.
 *
 * Use the original central-upwind face fluxes and the viscous operators of
 * rhoCentralFoam on one common state. The Laplacians are evaluated explicitly
 * only for monitoring; the original implicit time update remains unchanged.
 */
{
    volScalarField massRhs("massSpatialRhs", -fvc::div(phi));
    volVectorField momentumRhs("momentumSpatialRhs", -fvc::div(phiUp));

    // This is evaluated with the input U, unlike the work flux used later by
    // the split time update, which uses the already updated velocity.
    surfaceScalarField residualSigmaDotU
    (
        "residualSigmaDotU",
        (
            fvc::interpolate(muEff)*mesh.magSf()*fvc::snGrad(U)
          + fvc::dotInterpolate(mesh.Sf(), tauMC)
        )
      & (a_pos*U_pos + a_neg*U_neg)
    );

    volScalarField energyRhs
    (
        "energySpatialRhs",
        -fvc::div(phiEp) + fvc::div(residualSigmaDotU)
    );

    if (!inviscid)
    {
        momentumRhs += fvc::laplacian(muEff, U) + fvc::div(tauMC);
        energyRhs += fvc::laplacian(turbulence->alphaEff(), e);
    }

    residualMonitor.sample(massRhs, momentumRhs, energyRhs);
}

// ************************************************************************* //
