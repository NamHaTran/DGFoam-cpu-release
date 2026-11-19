std::optional<dgDiffusiveTerm<vector, tensor>>
    artificialDiffMTerm;

if (artificialDiff)
{
    const auto tGradient = stateFields.conservativeGrad.rhoU().gaussField(cellI);
    const GaussField<tensor>& SRhoUG = tGradient();
    const auto artificialDiffMFluxExpr =
       -dg::expr(muAVG)*dg::expr(SRhoUG);

    tmp<GaussField<tensor>> tArtificialDiffMFlux =
        dg::evaluate<tensor>
        (
            artificialDiffMFluxExpr,
            cellI,
            &dgMesh
        );

    artificialDiffMTerm.emplace
    (
        "artificialDiffusionMomentumTerm",
        dgFluxSolver::equationType::momentumTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        rhoUG,
        tArtificialDiffMFlux,
        fluxSolverMgr
    );

    artificialDiffMTerm->updateFlux();
    MRes.addTerm(*artificialDiffMTerm);
}
