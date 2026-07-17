if (runTime.isAdjustTimeStep() || timeDiscretization.localTimeStepping())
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
    #include "updateArtificialDiffusionDeltaT.H"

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

    timeDiscretization.setDeltaT(candidateDeltaT);
}
