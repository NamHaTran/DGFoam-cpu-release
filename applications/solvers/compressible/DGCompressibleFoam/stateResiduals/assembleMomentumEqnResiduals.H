//======================================================================//
//                      Momentum conservation
//======================================================================//
//
//     d(rhoU)/dt + div(Fc_m + Fd_m) = rho*g
//
// with
//
//     Fc_m = rhoU (x) U + pI,
//     Fd_m = tauT,
//     tauT = -tau + mD (x) U + U (x) mD - 2/3 (mD.U) I,
//     tau  = mu*(gradU + gradU^T - 2/3 tr(gradU) I).
//
// Assemble the convective/pressure momentum flux
//
//     Fc_m = rhoU (x) U + pI.
const auto MFluxExpr =
    dg::expr(rhoUG)*dg::expr(UG)
  + dg::expr(pG)*dg::uniform(symmTensor::I);

tmp<GaussField<tensor>> tMFlux =
    dg::evaluate<tensor>(MFluxExpr, cellI, &dgMesh);

dgConvectiveTerm<vector, tensor> MConvTerm
(
    "momentumConvTerm",
    dgFluxSolver::equationType::momentumTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    rhoUG,
    tMFlux,
    fluxSolverMgr
);

// Assemble the Newtonian viscous stress
//
//     tau = mu*(gradU + gradU^T - 2/3 tr(gradU) I).
//
// The conservative NSF diffusive flux uses -tau.  When Franz-Durst
// self-diffusion is enabled, add its molecular-momentum flux before
// constructing the single momentum diffusive term:
//
//     Fd_m = -tau + tau_mD,
//
// with
//
//     tau_mD = mD (x) U + U (x) mD - 2/3 (mD.U) I.
const auto tauExpr =
    dg::expr(viscousMuG)
   *(
        dg::expr(gradUG)
      + dg::T(dg::expr(gradUG))
      - scalar(2.0/3.0)
       *dg::tr(dg::expr(gradUG))
       *dg::uniform(symmTensor::I)
    );

tmp<GaussField<tensor>> tMDiffFlux;

if (selfDiff)
{
    const auto massMDiffFluxExpr =
        dg::expr(tMDotD())*dg::expr(UG)
      + dg::expr(UG)*dg::expr(tMDotD())
      - scalar(2.0/3.0)
       *(dg::expr(tMDotD()) & dg::expr(UG))
       *dg::uniform(symmTensor::I);

    const auto totalMDiffFluxExpr =
        -tauExpr + massMDiffFluxExpr;

    tMDiffFlux =
        dg::evaluate<tensor>
        (
            totalMDiffFluxExpr,
            cellI,
            &dgMesh
        );
}
else
{
    tMDiffFlux =
        dg::evaluate<tensor>
        (
            -tauExpr,
            cellI,
            &dgMesh
        );
}

dgDiffusiveTerm<vector, tensor> MDiffTerm
(
    "momentumDiffTerm",
    dgFluxSolver::equationType::momentumTransport,
    dgFluxSolver::fluxType::diffusive,
    basisField,
    rhoUG,
    tMDiffFlux,
    fluxSolverMgr
);

MConvTerm.updateFlux();

/*
Foam::debugTools::writeDiffusiveInputs
(
    timeDisc.stage(),
    cellI,
    dgMesh,
    gradPG,
    gradTG,
    gradUG,
    muG
);
*/

MDiffTerm.updateFlux();

dgResidual<vector, tensor> MRes(basisField);
MRes.addTerm(MConvTerm);
MRes.addTerm(MDiffTerm);

//     S_m = rho*g.
const auto MSrcExpr =
    dg::expr(rhoG)*dg::uniform(g.value());

tmp<GaussField<vector>> tMSrc =
    dg::evaluate<vector>(MSrcExpr, cellI, &dgMesh);

dgSourceTerm<vector> MSrcTerm
(
    "momentumSourceTerm",
    basisField,
    tMSrc()
);

MRes.addTerm(MSrcTerm);

#include "addArtificialDiffusionMomentumTerm.H"

MRes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.rhoU().name(),
    cellI,
    MRes.R()
);
