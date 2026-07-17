std::optional<dgDiffusiveTerm<scalar, vector>>
    artificialDiffusionEnergyTerm;

if (artificialDiffusion)
{
    const auto artificialDiffusionEnergyFluxExpr =
       -dg::expr(muAVG)*dg::expr(SEG);

    tmp<GaussField<vector>> tArtificialDiffusionEnergyFlux =
        dg::evaluate<vector>
        (
            artificialDiffusionEnergyFluxExpr,
            cellI,
            &dgMesh
        );

    artificialDiffusionEnergyTerm.emplace
    (
        "artificialDiffusionEnergyTerm",
        dgFluxSolver::equationType::energyTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        EG,
        tArtificialDiffusionEnergyFlux,
        fluxSolverManager
    );

    artificialDiffusionEnergyTerm->updateFlux();
    energyResidual.addTerm(*artificialDiffusionEnergyTerm);
}
