std::optional<dgDiffusiveTerm<vector, tensor>>
    artificialDiffusionMomentumTerm;

if (artificialDiffusion)
{
    const auto artificialDiffusionMomentumFluxExpr =
       -dg::expr(muAVG)*dg::expr(SRhoUG);

    tmp<GaussField<tensor>> tArtificialDiffusionMomentumFlux =
        dg::evaluate<tensor>
        (
            artificialDiffusionMomentumFluxExpr,
            cellI,
            &dgMesh
        );

    artificialDiffusionMomentumTerm.emplace
    (
        "artificialDiffusionMomentumTerm",
        dgFluxSolver::equationType::momentumTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        rhoUG,
        tArtificialDiffusionMomentumFlux,
        fluxSolverManager
    );

    artificialDiffusionMomentumTerm->updateFlux();
    momentumResidual.addTerm(*artificialDiffusionMomentumTerm);
}
