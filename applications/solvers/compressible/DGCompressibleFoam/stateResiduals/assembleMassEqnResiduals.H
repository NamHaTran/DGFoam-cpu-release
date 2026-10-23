//======================================================================//
//                         Mass conservation
//======================================================================//
//
//     d(rho)/dt + div(Fc_rho + Fd_rho) = 0
//
// with
//
//     Fc_rho = rho U,
//     Fd_rho = mD
//            = -mu*(grad(p)/p - 0.5*grad(T)/T).
//
// The pressure and temperature gradients were reconstructed by
// solveAuxiliaryEqn.H before this residual assembly.
massFluxStorage = rhoUG;
tmp<GaussField<vector>> tMassFlux;
tMassFlux.ref(massFluxStorage);

dgConvectiveTerm<scalar, vector> massConvTerm
(
    "massConvTerm",
    dgFluxSolver::equationType::massTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    rhoG,
    tMassFlux,
    fluxSolverMgr
);

massConvTerm.updateFlux();

dgResidual<scalar, vector> massRes(basisField);
massRes.addTerm(massConvTerm);

std::optional<dgDiffusiveTerm<scalar, vector>> selfDiffMassTerm;

if (selfDiff)
{
    // Franz-Durst self-diffusive mass flux mD is preassembled once per cell
    // in assembleStageResiduals.H and reused across mass/momentum/energy.
    selfDiffMassTerm.emplace
    (
        "selfDiffusionMassTerm",
        dgFluxSolver::equationType::massTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        rhoG,
        tMDotD,
        fluxSolverMgr
    );

    selfDiffMassTerm->updateFlux();
    massRes.addTerm(*selfDiffMassTerm);
}

#include "addArtificialDiffusionMassTerm.H"

massRes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.rho().name(),
    cellI,
    massRes.R()
);
