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

Class
    Foam::dgCompressibleStage

Description
    CPU stage templates using application equation hooks.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleStageI_H
#define Foam_dgCompressibleStageI_H

namespace Foam
{

template<class Equations>
void dgCompressibleStage::prepare(Equations& equations)
{
    auto& mesh = system_.mesh();
    auto& stateFields = system_.state();
    auto& timeDisc = system_.timeDiscretization();

    stateFields.primitive.synch();
    forAll(mesh.cells(), cellI)
    {
        timeDisc.clearResiduals(cellI);
        equations.updateBoundary(cellI);
    }
    system_.fluxSolvers().reset();
}

template<class Equations>
void dgCompressibleStage::advance(Equations& equations)
{
    auto& mesh = system_.mesh();
    auto& timeDisc = system_.timeDiscretization();

    forAll(mesh.cells(), cellI)
    {
        timeDisc.updateStage(cellI);
    }
    forAll(mesh.cells(), cellI)
    {
        timeDisc.saveStageFields(cellI);
    }
    system_.limiters().correct();
    system_.state().conservative.synch();

    forAll(mesh.cells(), cellI)
    {
        equations.updatePrimitive(cellI);
    }
    equations.finishPrimitiveUpdate();
}

template<class Equations>
void dgCompressibleStage::prepareOutput(Equations& equations)
{
    auto& mesh = system_.mesh();
    system_.state().primitive.synch();
    forAll(mesh.cells(), cellI)
    {
        equations.updateBoundary(cellI);
    }
    #include "syncMeanFields.H"
}

template<class Equations>
void dgCompressibleStage::updateDeltaT(Equations& equations)
{
    auto& mesh = system_.mesh();
    auto& dgMesh = system_.dgMesh();
    auto& stateFields = system_.state();
    auto& timeDisc = system_.timeDiscretization();
    auto& runTime = system_.runTime();
    auto& fluxSolverMgr = system_.fluxSolvers();
    auto& artificialDiffNonSmooth = system_.artificialDiffusion();
    auto& physicalDiffusion = system_.physicalDiffusion();

    if (runTime.isAdjustTimeStep() || timeDisc.localTimeStepping())
    {
        // Compute explicit time-step estimates from the current DG state.
        // dgTimeDiscretization decides whether the selected scheme receives the
        // global minimum or capped per-cell pseudo-time increments.
        const scalar CFL = runTime.controlDict().getOrDefault<scalar>("maxCo", 0.5);
        const scalar maxDeltaT =
            runTime.controlDict().getOrDefault<scalar>("maxDeltaT", GREAT);

        if (maxDeltaT <= SMALL)
        {
            FatalIOErrorInFunction(runTime.controlDict())
                << "Entry 'maxDeltaT' must be positive, but got "
                << maxDeltaT << '.'
                << exit(FatalIOError);
        }

        // Explicit DG schemes usually tighten the CFL with the polynomial order.
        // Here we use the common (p+1)^2 scaling.
        const scalar pScale = sqr(scalar(dgMesh.pOrder() + 1));
        List<scalar> candidateDeltaT(dgMesh.nCells(), runTime.deltaTValue());
        // Refresh artificial viscosity before evaluating its diffusive time-step
        // restriction.
        const bool artificialDiff = artificialDiffNonSmooth.enabled();

        if (artificialDiff)
        {
            artificialDiffNonSmooth.updateMuAV();
        }

        if (physicalDiffusion.enabled())
        {
            // Fresh gradients are needed before the initial and every subsequent CFL estimate.
            // Do not clear stage residuals here: the time integrator is outside its loop.
            stateFields.primitive.synch();
            forAll(mesh.cells(), cellI)
            {
                equations.updateBoundary(cellI);
            }
            fluxSolverMgr.reset();
            equations.updateGradients();
            physicalDiffusion.update
            (
                stateFields.conservative.rho(), stateFields.primitive.U(),
                stateFields.thermophysical.a(), stateFields.primitiveGrad.U()
            );
        }

        for (label cellI = 0; cellI < dgMesh.nCells(); ++cellI)
        {
            // h is a geometric characteristic size stored on dgGeomCell.
            const scalar h = dgMesh.cells()[cellI]->cellSize();

            if (h <= SMALL)
            {
                FatalErrorInFunction
                    << "Non-positive characteristic cell size for cell " << cellI
                    << abort(FatalError);
            }

            const auto lambdaExpr =
                dg::expr
                (
                    stateFields.thermophysical.a()
                        .gaussFields()[cellI].cellField()
                )
              + dg::mag
                (
                    dg::expr
                    (
                        stateFields.primitive.U()
                            .gaussFields()[cellI].cellField()
                    )
                );

            // Keep the original CFL semantics: only interior Gauss points
            // contribute to the local time-step estimate.
            const scalar lambdaMax = dg::maxValue(lambdaExpr);

            if (lambdaMax <= SMALL)
            {
                FatalErrorInFunction
                    << "Non-positive maximum wave speed for cell " << cellI
                    << ": lambdaMax = " << lambdaMax
                    << abort(FatalError);
            }

            scalar dtCell = CFL*h/(pScale*lambdaMax);

            #include "limitArtificialDiffusionDeltaT.H"

            dtCell = min(dtCell, maxDeltaT);
            candidateDeltaT[cellI] = dtCell;
        }

        timeDisc.setDeltaT(candidateDeltaT);
    }
}

} // End namespace Foam

#endif

// ************************************************************************* //
