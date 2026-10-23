//======================================================================//
//                    Total-energy conservation
//======================================================================//
//
// The full equation in Sambasivam's thesis, Eq. (3.64), contains
// +Ek*div(mD) on the right-hand side. This solver omits that entire term,
// following the shock calculations in Sec. 7.4, printed p. 151:
//
//     d(E)/dt + div((E + P)*U + tauT.U + qT) = rho U.g.
//
// Here E stores rho*Ec, Ec = e + Ek, and Ek = 0.5*(U.U). The retained
// molecular fluxes are
//
//     tauT = -mu*(gradU + gradU^T - 2/3 tr(gradU) I)
//          + mD (x) U + U (x) mD - 2/3 (mD.U) I,
//     qT   = -kappa grad(T) + e*mD.
//
// Since Ek*div(mD) = div(Ek*mD) - mD.grad(Ek), omitting the entire term
// requires removing BOTH the left-hand-side flux -Ek*mD and the
// right-hand-side source -mD.grad(Ek). Neither is assembled below.
// This is a model choice motivated by reported convergence behaviour,
// not an algebraic equivalence to the full energy equation.
// See docs/developer-guide-gpu/adding-self-diffusion.md for the derivation.
//
// The DG residual uses volume minus surface plus source:
//
//     R(F,S) = int_K F.grad(phi) dV - int_dK phi F^*.n dS
//            + int_K phi S dV,
//     S_E = rho U.g = rhoU.g.
//
// Assemble the convective energy flux
//
//     Fc_E = E U + P U.
const auto EFluxExpr =
    (dg::expr(EG) + dg::expr(pG))*dg::expr(UG);

tmp<GaussField<vector>> tEFlux =
    evaluateFlux(EFluxExpr, UG, energyFluxStorage);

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
// When self-diffusion is active, retain the internal-energy mass flux:
//
//     F_E,self = e*mD.
tmp<GaussField<vector>> tEDiffFlux;

if (selfDiff)
{
    // Use the thermo model for e(T) instead of reconstructing it from
    // Ec - Ek.  This keeps the heat flux consistent with the active
    // caloric relation.
    tmp<GaussField<scalar>> tInternalE =
        GaussField<scalar>::New(cellI, &dgMesh);

    thermo->energyModel().calcHe(cellI, TG, tInternalE.ref());

    const auto totalEDiffFluxExpr =
        (dg::expr(tMDiffFlux()) & dg::expr(UG))
      - dg::expr(viscousKappaG)*dg::expr(gradTG)
      + dg::expr(tInternalE())*dg::expr(tMDotD());

    tEDiffFlux =
        evaluateFlux(totalEDiffFluxExpr, UG, energyDiffFluxStorage);
}
else
{
    const auto EDiffFluxExpr =
        (dg::expr(tMDiffFlux()) & dg::expr(UG))
      - dg::expr(viscousKappaG)*dg::expr(gradTG);

    tEDiffFlux =
        evaluateFlux(EDiffFluxExpr, UG, energyDiffFluxStorage);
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

#include "addArtificialDiffusionEnergyTerm.H"

//     S_E = rhoU.g. Keep the optional term alive through assembly.
std::optional<dgSourceTerm<scalar>> EGravitySrcTerm;
if (hasGravity)
{
    const auto EGravitySrcExpr = dg::expr(rhoUG) & dg::uniform(g.value());
    EGravitySrcTerm.emplace
    (
        "energyGravitySourceTerm",
        basisField,
        dg::evaluateCell<scalar>(EGravitySrcExpr, cellI, &dgMesh)
    );
    ERes.addTerm(*EGravitySrcTerm);
}

ERes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.E().name(),
    cellI,
    ERes.R()
);
