std::optional<dgDiffusiveTerm<scalar, vector>>
    artificialDiffETerm;

if (artificialDiff)
{
    const auto tGradient = stateFields.conservativeGrad.E().gaussField(cellI);
    const GaussField<vector>& SEG = tGradient();
    const auto artificialDiffEFluxExpr =
       -dg::expr(muAVG)*dg::expr(SEG);

    tmp<GaussField<vector>> tArtificialDiffEFlux =
        dg::evaluate<vector>
        (
            artificialDiffEFluxExpr,
            cellI,
            &dgMesh
        );

    artificialDiffETerm.emplace
    (
        "artificialDiffusionEnergyTerm",
        dgFluxSolver::equationType::energyTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        EG,
        tArtificialDiffEFlux,
        fluxSolverMgr
    );

    artificialDiffETerm->updateFlux();
    ERes.addTerm(*artificialDiffETerm);
}
