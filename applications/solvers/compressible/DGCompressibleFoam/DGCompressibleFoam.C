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
    Density-based CPU DG solver for the compressible Navier-Stokes-Fourier
    equations. Field construction retains the OpenFOAM registry lifecycle;
    system, stage and equation interfaces coordinate the numerical workflow.

    The time-dependent unknowns are rho, rhoU and E, where E is total energy
    per unit volume. U, T and p are reconstructed from this conservative
    state. Equation definitions remain in solveAuxiliaryEqn.H and
    stateResiduals/; see README.md for the mathematical conventions.

\*---------------------------------------------------------------------------*/

#include "dgFoamBanner.H"
#include "DGGenerals.H"
#include "DGCompressible.H"
#include "dgCompressibleRunControl.H"
#include "dgCompressibleSystem.H"
#include "dgCompressibleStage.H"
#include "solver/dgCompressibleEquations.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    Foam::argList::noBanner();

    // Enable the DG post-processing path before normal case initialization.
    #include "dgPostProcess.H"

    #include "setRootCase.H"
    Foam::printDgFoamBanner(args);

    // Read the case time controls and finite-volume mesh. The gravity field
    // supplies the momentum/energy source terms, including the zero-g case.
    #include "createTime.H"
    #include "createMesh.H"
    #include "readGravitationalAcceleration.H"

    // Add DG basis functions, quadrature and cell/face geometry to the mesh.
    #include "createDGMesh.H"

    // Create conservative DoFs, derived Gauss fields, thermo and physical BCs.
    // Gauss values are evaluations of the DG polynomial, not separate RK
    // unknowns; flux expressions read them after the state is reconstructed.
    #include "createDGFields.H"

    // Bind the fields/models to the shared CPU workflow. The system provides
    // flux selection, time integration, gradient projection and limiters;
    // the application equations below retain the actual PDE definitions.
    dgCompressibleSystem system
    (
        runTime, mesh, dgMesh, stateFields, thermo(), compressibleBC(), g
    );
    dgCompressibleStage stage(system);
    dgCompressibleEquations equations(system);

    // With adaptive stepping or LTS, estimate the first step from the initial
    // state. Fixed-step runs retain the deltaT read from controlDict.
    stage.updateDeltaT(equations);

    // Run control handles time advancement, residual reporting and output.
    // It does not define any flux or source term of the PDE system.
    dgCompressibleRunControl control(system, "DGCompressibleFoam");

    // One outer iteration is a physical step, or a pseudo-time iteration for
    // local time stepping. The inner loop visits the configured RK stages.
    while (control.loop())
    {
        while (control.nextStage())
        {
            // Start from synchronized stage data: clear residuals, impose
            // physical boundary states and reset cached numerical fluxes.
            stage.prepare(equations);

            // Project grad(rho/rhoU/E), then reconstruct grad(U/T/p) needed
            // by the viscous, thermal and optional self-diffusion fluxes.
            equations.updateGradients();

            // Assemble M*dQ/dt = R from volume, surface and source integrals.
            // This fills residual buffers; it does not advance the solution.
            equations.assembleResiduals();

            // If the convergence criterion is met, keep the evaluated state
            // and let finishStep write it without another RK update.
            if (control.updateResiduals()) break;

            // Update all-cell DoFs, then all-cell Gauss/RK history, then
            // limit and reconstruct thermo. Keeping the all-cell passes
            // separate prevents face interpolation from using old neighbours.
            stage.advance(equations);
        }

        // Refresh output fields, handle convergence, and otherwise reset
        // stage bookkeeping, choose the next deltaT and write when enabled.
        control.finishStep(stage, equations);
    }
    // Complete the run reports after the time loop has ended.
    control.finalize();

    return 0;
}


// ************************************************************************* //
