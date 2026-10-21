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
    Density-based DG solver for the compressible Navier-Stokes-Fourier
    equations coupled to conservative scalar transport.

    The solver advances the conservative variables

        rho, rhoU, E, rhos

    and assembles the mass, momentum, and total-energy conservation laws with
    convective fluxes, Newtonian viscous stress, and Fourier heat conduction.
    LDG auxiliary equations project the conservative gradients needed to
    reconstruct grad(U), grad(T), and other thermo gradients before the
    diffusive residual is assembled.

    The additional passive scalar satisfies

        d(rhos)/dt + div(rhos*U) = div(rho*D_s*grad(s)),
        s = rhos/rho,  grad(s) = (SRhos - s*SRho)/rho.

    Only rhos is time-advanced; s is reconstructed and SRhos is obtained
    from an auxiliary gradient projection. README.md lists the field,
    closure and residual connections needed to add another equation.

    Tutorial execution flow:
    1. Build the OpenFOAM time database and fvMesh.
    2. Wrap the fvMesh into a dgGeomMesh that stores DG geometry/basis data.
    3. Create/register NSF and scalar fields, then construct the thermo model.
    4. Create flux-solver and time-discretization managers from dgSchemes.
    5. For each physical step or local pseudo-time iteration:
       - use the current global/per-cell explicit time-step estimate,
       - iterate over RK/Euler stages managed by dgTimeDiscretization,
       - prepare stage input states and boundary data,
       - project LDG auxiliary gradients for viscous/thermal terms,
       - assemble mass, momentum, energy and scalar residuals,
       - advance all registered conservative fields and reconstruct primitives.
    6. Estimate the next step and write the updated state when scheduled.

    Core dgFoam ideas used by this tutorial:
    - dgGeomMesh extends fvMesh with DG geometry, quadrature, basis, and
      cell/face connectivity.
    - dgField stores one DG variable over the whole mesh, while each cell owns
      a GaussField that bundles interior and face Gauss-point values.
    - cellGaussField, faceGaussField, and boundaryGaussField behave much like
      scalar/vector/tensor containers, so many expressions can be written in a
      compact pointwise algebra style.
    - dgConvectiveTerm assembles convective DG operators with the selected
      numerical flux.
    - dgDiffusiveTerm assembles the central diffusive DG operators for
      viscous stress and heat conduction.
    - auxEqnResidual and dgMassProjection solve the LDG auxiliary gradient
      blocks used by the Navier-Stokes-Fourier closure.
    - dgTimeDiscretization drives the explicit stage loop and updates the
      registered conservative fields using the selected time scheme.

\*---------------------------------------------------------------------------*/

#include "dgFoamBanner.H"
#include "DGGenerals.H"
#include "DGCompressible.H"
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    Foam::argList::noBanner();

    // Provide the same DG post-processing entry point as the NSF solver.
    #include "dgPostProcess.H"

    #include "setRootCase.H"
    Foam::printDgFoamBanner(args);

    // Build the standard OpenFOAM run-time database:
    // - runTime reads system/controlDict,
    // - mesh reads the polyMesh and creates the underlying fvMesh.
    #include "createTime.H"
    #include "createMesh.H"
    #include "readGravitationalAcceleration.H"

    // Build the DG-specific geometric layer on top of fvMesh. This is the
    // core geometry/data structure used throughout the solver: it provides
    // per-cell basis data, Gauss points, Jacobians, face connectivity, and
    // other DG geometric information needed for interpolation, integration,
    // flux assembly, and also the time-step estimate.
    #include "createDGMesh.H"

    // Create/register rhos/SRhos and s/gradS alongside the NSF field groups.
    // Registration makes the shared time/gradient drivers aware of them;
    // updatePassiveScalarPrimitive.H supplies the actual relation s=rhos/rho.
    // This include also reads D_s from scalarTransportProperties.
    #include "createDGFields.H"

    // Read numerical choices, create flux/limiter/time/projection managers,
    // and register the complete conservative context (including rhos) with
    // timeDisc. The matching gradient context includes SRhos for projection.
    #include "readSolverSettings.H"

    // Estimate the stable explicit time step before the first stage. This is
    // especially important for pseudo-LTS because the per-cell increments are
    // derived from the same calculation.
    #include "calculateDeltaT.H"

    // Each outer iteration is a physical step, or a pseudo-time iteration
    // when local time stepping is enabled.
    while (runTime.run())
    {
        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl
            << "deltaT = " << runTime.deltaTValue() << nl << endl;

        // The inner loop walks through explicit RK/Euler stages.
        // dgTimeDiscretization::loop() updates its internal stage index and
        // tells the solver when all stages of this outer step are complete.
        while (timeDisc.loop())
        {
            // 1) Synchronize input fields, clear all registered residuals,
            //    impose conservative BCs and rebuild s at the updated faces.
            #include "prepareStageFields.H"

            // 2) Project all conservative gradients, including SRhos, then
            //    reconstruct gradS=(SRhos-s*SRho)/rho and its boundary states
            //    together with the NSF primitive/thermo gradients.
            #include "solveAuxiliaryEqn.H"

            // 3) Assemble NSF plus the scalar fluxes rhos*U and -rho*D_s*gradS.
            //    Each residual is submitted under its conservative field name;
            //    the scalar contribution belongs to "rhos", not "s".
            //    Assembly fills R in M*dQ/dt=R without updating the DoFs.
            #include "stateResiduals/assembleStageResiduals.H"

            // The monitor decides whether to stop on the evaluated state
            // before applying another explicit update.
            timeDisc.updateResiduals();
            timeDisc.writeResiduals(Info);
            if (timeDisc.converged()) break;

            // 4) Advance all DoFs first, then interpolate/save stage data over
            //    the whole mesh, apply limiters and reconstruct thermo and s.
            //    Keep the all-cell passes separate so neighbour face values
            //    are not interpolated from a mixture of old and new DoFs.
            #include "advanceStage.H"
        }

        // Refresh registered mean-field adapters used by OpenFOAM output and
        // function objects. These do not replace the full modal DG solution.
        #include "updateMeanFields.H"

        // Write the converged state immediately, even if it is not a normal
        // output time; no additional RK stage is applied on this path.
        if (timeDisc.converged())
        {
            Info<< "DG solution converged; writing final state and stopping"
                << nl;
            if (!runTime.writeAndEnd())
            {
                FatalErrorInFunction << "Failed to write converged solution"
                    << exit(FatalError);
            }
            continue;
        }

        // Clear stage bookkeeping so the next outer step starts from
        // stage 0 with fresh residual storage.
        timeDisc.reset();

        // Estimate the stable explicit time step from the current state
        // before incrementing the OpenFOAM time database.
        #include "calculateDeltaT.H"

        // write() follows the case output schedule for the registered fields.
        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
