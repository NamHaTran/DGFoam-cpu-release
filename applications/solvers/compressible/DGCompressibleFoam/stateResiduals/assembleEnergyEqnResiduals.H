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
const auto EFluxExpr =
    (dg::expr(EG) + dg::expr(pG))*dg::expr(UG);

tmp<GaussField<vector>> tEFlux =
    dg::evaluate<vector>(EFluxExpr, cellI, &dgMesh);

dgConvectiveTerm<scalar, vector> EConvTerm
(
    "energyConvTerm",
    dgFluxSolver::equationType::energyTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    EG,
    tEFlux,
    fluxSolverMgr
);

// Assemble the NSF molecular/thermal energy flux. Since
// tMDiffFlux already contains the total momentum diffusive flux,
// including Franz-Durst self-diffusion when enabled, this term contains
// tauT.U directly:
//
//     F_E = tauT.U - kappa grad(T)
//
// When self-diffusion is active, add the heat/mass and conservative kinetic
// mass-diffusion fluxes before constructing the single energy diffusive term:
//
//     F_E,self = (e - Ek)*mD.
tmp<GaussField<vector>> tEDiffFlux;

if (selfDiff)
{
    // Use the thermo model for e(T) instead of reconstructing it from
    // Ec - Ek.  This keeps the heat flux consistent with the active
    // caloric relation.
    tmp<GaussField<scalar>> tInternalE =
        GaussField<scalar>::New(cellI, &dgMesh);

    thermo->energyModel().calcHe(cellI, TG, tInternalE.ref());

    const auto EkExpr =
        scalar(0.5)*(dg::expr(UG) & dg::expr(UG));

    const auto totalEDiffFluxExpr =
        (dg::expr(tMDiffFlux()) & dg::expr(UG))
      - dg::expr(kappaG)*dg::expr(gradTG)
      + (dg::expr(tInternalE()) - EkExpr)
       *dg::expr(tMDotD());

    tEDiffFlux =
        dg::evaluate<vector>
        (
            totalEDiffFluxExpr,
            cellI,
            &dgMesh
        );
}
else
{
    const auto EDiffFluxExpr =
        (dg::expr(tMDiffFlux()) & dg::expr(UG))
      - dg::expr(kappaG)*dg::expr(gradTG);

    tEDiffFlux =
        dg::evaluate<vector>(EDiffFluxExpr, cellI, &dgMesh);
}

dgDiffusiveTerm<scalar, vector> EDiffTerm
(
    "energyDiffTerm",
    dgFluxSolver::equationType::energyTransport,
    dgFluxSolver::fluxType::diffusive,
    basisField,
    EG,
    tEDiffFlux,
    fluxSolverMgr
);

EConvTerm.updateFlux();
EDiffTerm.updateFlux();

/*
Foam::debugTools::writeDiffusiveFluxes
(
    timeDisc.stage(),
    cellI,
    dgMesh,
    MDiffTerm,
    EDiffTerm
);
*/

dgResidual<scalar, vector> ERes(basisField);
ERes.addTerm(EConvTerm);
ERes.addTerm(EDiffTerm);

std::optional<dgSourceTerm<scalar>> kineticMassDiffCorrTerm;

if (selfDiff)
{
    const auto gradEkExpr =
        dg::expr(UG) & dg::expr(gradUG);

    // Retain the correction expression with its contribution disabled.
    const auto kineticMassDiffCorrExpr =
        scalar(0)*(-(dg::expr(tMDotD()) & gradEkExpr));

    tmp<GaussField<scalar>> tKineticMassDiffCorr =
        dg::evaluate<scalar>
        (
            kineticMassDiffCorrExpr,
            cellI,
            &dgMesh
        );

    kineticMassDiffCorrTerm.emplace
    (
        "kineticMassDiffCorrectionTerm",
        basisField,
        tKineticMassDiffCorr()
    );

    ERes.addTerm(*kineticMassDiffCorrTerm);
}

#include "addArtificialDiffusionEnergyTerm.H"

//     S_E = rhoU.g.
const auto EGravitySrcExpr =
    dg::expr(rhoUG) & dg::uniform(g.value());

tmp<GaussField<scalar>> tEGravitySrc =
    dg::evaluate<scalar>(EGravitySrcExpr, cellI, &dgMesh);

dgSourceTerm<scalar> EGravitySrcTerm
(
    "energyGravitySourceTerm",
    basisField,
    tEGravitySrc()
);

ERes.addTerm(EGravitySrcTerm);

ERes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.E().name(),
    cellI,
    ERes.R()
);
