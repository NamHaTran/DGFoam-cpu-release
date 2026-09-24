std::optional<dgDiffusiveTerm<scalar, vector>> artificialDiffMassTerm;

if (artificialDiff)
{
    const auto artificialDiffMassFluxExpr =
       -dg::expr(muAVG)*dg::expr(SRhoG);

    tmp<GaussField<vector>> tArtificialDiffMassFlux =
        dg::evaluate<vector>
        (
            artificialDiffMassFluxExpr,
            cellI,
            &dgMesh
        );

    artificialDiffMassTerm.emplace
    (
        "artificialDiffusionMassTerm",
        dgFluxSolver::equationType::massTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        rhoG,
        tArtificialDiffMassFlux,
        fluxSolverMgr
    );

    artificialDiffMassTerm->updateFlux();
    massRes.addTerm(*artificialDiffMassTerm);
}
