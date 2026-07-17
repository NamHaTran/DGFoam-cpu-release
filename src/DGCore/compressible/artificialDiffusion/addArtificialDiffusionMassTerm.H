std::optional<dgDiffusiveTerm<scalar, vector>> artificialDiffusionMassTerm;

if (artificialDiffusion)
{
    const auto artificialDiffusionMassFluxExpr =
       -dg::expr(muAVG)*dg::expr(SRhoG);

    tmp<GaussField<vector>> tArtificialDiffusionMassFlux =
        dg::evaluate<vector>
        (
            artificialDiffusionMassFluxExpr,
            cellI,
            &dgMesh
        );

    artificialDiffusionMassTerm.emplace
    (
        "artificialDiffusionMassTerm",
        dgFluxSolver::equationType::massTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        rhoG,
        tArtificialDiffusionMassFlux,
        fluxSolverManager
    );

    artificialDiffusionMassTerm->updateFlux();
    massResidual.addTerm(*artificialDiffusionMassTerm);
}
