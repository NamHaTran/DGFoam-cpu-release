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

\*---------------------------------------------------------------------------*/

#include "dgCompressibleEquations.H"

namespace Foam
{

// Solve the auxiliary gradient block for the current conservative state.
// Boundary traces must already be prepared by stage.prepare(). The same
// operation can also be requested when a diffusion-based CFL estimate needs
// fresh gradients outside the RK loop.
void dgCompressibleEquations::updateGradients()
{
    // These references expose existing system data under the names expected
    // by the equation includes. They do not allocate or copy solution fields.
    auto& mesh = system_.mesh();
    auto& dgMesh = system_.dgMesh();
    auto& stateFields = system_.state();
    auto* thermo = &system_.thermo();
    auto& fluxSolverMgr = system_.fluxSolvers();
    auto& massProjection = system_.projection();
    auto& limiterMgr = system_.limiters();

    // Project SRho/SRhoU/SE with the DG mass matrix, reconstruct grad(U),
    // and apply thermo chain rules for grad(T) and grad(p). These auxiliary
    // fields are solved algebraically here, not advanced by the time scheme.
    #include "../solveAuxiliaryEqn.H"
}


void dgCompressibleEquations::assembleResiduals()
{
    // Provide the current fields, transport models and gravity to the
    // application-owned mass/momentum/energy definitions below.
    auto& mesh = system_.mesh();
    auto& dgMesh = system_.dgMesh();
    auto& stateFields = system_.state();
    auto* thermo = &system_.thermo();
    auto& timeDisc = system_.timeDiscretization();
    auto& fluxSolverMgr = system_.fluxSolvers();
    auto& artificialDiffNonSmooth = system_.artificialDiffusion();
    auto& physicalDiffusion = system_.physicalDiffusion();
    const auto& g = system_.gravity();

    // For each cell, build Fc and Fd in dQ/dt + div(Fc + Fd) = S, select
    // numerical face fluxes, and submit R to timeDisc by conservative name.
    // The convention is R = volume flux - surface flux + volume source;
    // timeDisc applies the mass inverse and time scheme later in advance().
    #include "../stateResiduals/assembleStageResiduals.H"
}

} // End namespace Foam

// ************************************************************************* //
