//======================================================================//
//                    Total-energy conservation
//======================================================================//
//
//     d(rho Ec)/dt + div(rho U Ec)
//       = -div(qT) + Ek div(mD) - div(P U) - div(tauT.U)
//         + rho U.g
//
// with E storing rho*Ec in the code and
//
//     tauT = -mu*(gradU + gradU^T - 2/3 tr(gradU) I)
//          + mD (x) U + U (x) mD - 2/3 (mD.U) I,
//     qT   = -kappa grad(T) + mD e,
//     Ec   = e + Ek,
//     Ek   = 0.5*(U.U).
//
// In conservative form, including gravity,
//
//     d(E)/dt + div(E U + P U + tauT.U + qT)
//       = Ek div(mD) + rho U.g.
//
// Apply the product rule to the right-hand-side self-diffusion term:
//
//     Ek div(mD) = div(Ek mD) - mD.grad(Ek).
//
// Moving its divergence to the left-hand side gives
//
//     d(E)/dt + div(E U + P U + tauT.U + qT - Ek mD)
//       = -mD.grad(Ek) + rho U.g.
//
// The DG residual uses volume minus surface plus source:
//
//     R(F,S) = int_K F.grad(phi) dV - int_dK phi F^*.n dS
//            + int_K phi S dV.
//
// Thus the kinetic flux F = -Ek*mD contributes +div(Ek*mD) to
// the right-hand side. The remaining volume source must be -mD.grad(Ek):
//
//     R_kinetic = -int_K Ek*mD.grad(phi) dV
//                 + int_dK phi (Ek*mD)^*.n dS
//                 - int_K phi mD.grad(Ek) dV.
//
// Gravity contributes the total-energy source
//
//     S_E = rho U.g = rhoU.g.
//
// Assemble the convective energy flux
//
//     Fc_E = E U + P U.
const auto energyFluxExpr =
    (dg::expr(EG) + dg::expr(pG))*dg::expr(UG);

tmp<GaussField<vector>> tEnergyFlux =
    dg::evaluate<vector>(energyFluxExpr, cellI, &dgMesh);

dgConvectiveTerm<scalar, vector> energyConvTerm
(
    "energyConvTerm",
    dgFluxSolver::equationType::energyTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    EG,
    tEnergyFlux,
    fluxSolverManager
);

// Assemble the NSF molecular/thermal energy flux. Since
// tMomentumDiffFlux already contains the total momentum diffusive flux,
// including Franz-Durst self-diffusion when enabled, this term contains
// tauT.U directly:
//
//     F_E = tauT.U - kappa grad(T)
//
// When self-diffusion is active, add the heat/mass and conservative kinetic
// mass-diffusion fluxes before constructing the single energy diffusive term:
//
//     F_E,self = (e - Ek)*mD.
tmp<GaussField<vector>> tEnergyDiffFlux;

if (selfDiffusion)
{
    // Use the thermo model for e(T) instead of reconstructing it from
    // Ec - Ek.  This keeps the heat flux consistent with the active
    // caloric relation.
    tmp<GaussField<scalar>> tInternalEnergy =
        GaussField<scalar>::New(cellI, &dgMesh);

    thermo->energyModel().calcHe(cellI, TG, tInternalEnergy.ref());

    const auto kineticEnergyExpr =
        scalar(0.5)*(dg::expr(UG) & dg::expr(UG));

    const auto totalEnergyDiffFluxExpr =
        (dg::expr(tMomentumDiffFlux()) & dg::expr(UG))
      - dg::expr(kappaG)*dg::expr(gradTG)
      + (dg::expr(tInternalEnergy()) - kineticEnergyExpr)
       *dg::expr(tMassDiffFlux());

    tEnergyDiffFlux =
        dg::evaluate<vector>
        (
            totalEnergyDiffFluxExpr,
            cellI,
            &dgMesh
        );
}
else
{
    const auto energyDiffFluxExpr =
        (dg::expr(tMomentumDiffFlux()) & dg::expr(UG))
      - dg::expr(kappaG)*dg::expr(gradTG);

    tEnergyDiffFlux =
        dg::evaluate<vector>(energyDiffFluxExpr, cellI, &dgMesh);
}

dgDiffusiveTerm<scalar, vector> energyDiffTerm
(
    "energyDiffTerm",
    dgFluxSolver::equationType::energyTransport,
    dgFluxSolver::fluxType::diffusive,
    basisField,
    EG,
    tEnergyDiffFlux,
    fluxSolverManager
);

energyConvTerm.updateFlux();
energyDiffTerm.updateFlux();

/*
Foam::debugTools::writeDiffusiveFluxes
(
    timeDiscretization.stage(),
    cellI,
    dgMesh,
    momentumDiffTerm,
    energyDiffTerm
);
*/

dgResidual<scalar, vector> energyResidual(basisField);
energyResidual.addTerm(energyConvTerm);
energyResidual.addTerm(energyDiffTerm);

std::optional<dgSourceTerm<scalar>> kineticMassDiffCorrectionTerm;

if (selfDiffusion)
{
    const auto gradKineticEnergyExpr =
        dg::expr(UG) & dg::expr(gradUG);

    // Retain the correction expression with its contribution disabled.
    const auto kineticMassDiffCorrectionExpr =
        scalar(0)*(-(dg::expr(tMassDiffFlux()) & gradKineticEnergyExpr));

    tmp<GaussField<scalar>> tKineticMassDiffCorrection =
        dg::evaluate<scalar>
        (
            kineticMassDiffCorrectionExpr,
            cellI,
            &dgMesh
        );

    kineticMassDiffCorrectionTerm.emplace
    (
        "kineticMassDiffCorrectionTerm",
        basisField,
        tKineticMassDiffCorrection()
    );

    energyResidual.addTerm(*kineticMassDiffCorrectionTerm);
}

#include "addArtificialDiffusionEnergyTerm.H"

//     S_E = rhoU.g.
const auto energyGravitySourceExpr =
    dg::expr(rhoUG) & dg::uniform(g.value());

tmp<GaussField<scalar>> tEnergyGravitySource =
    dg::evaluate<scalar>(energyGravitySourceExpr, cellI, &dgMesh);

dgSourceTerm<scalar> energyGravitySourceTerm
(
    "energyGravitySourceTerm",
    basisField,
    tEnergyGravitySource()
);

energyResidual.addTerm(energyGravitySourceTerm);

energyResidual.calcResidual();

timeDiscretization.addResidual
(
    stateFields.conservative.E().name(),
    cellI,
    energyResidual.R()
);
