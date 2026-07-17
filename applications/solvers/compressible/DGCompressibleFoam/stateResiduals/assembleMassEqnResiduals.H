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
dgConvectiveTerm<scalar, vector> massConvTerm
(
    "massConvTerm",
    dgFluxSolver::equationType::massTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    rhoG,
    rhoUG,
    fluxSolverManager
);

massConvTerm.updateFlux();

dgResidual<scalar, vector> massResidual(basisField);
massResidual.addTerm(massConvTerm);

std::optional<dgDiffusiveTerm<scalar, vector>> selfDiffusionMassTerm;

if (selfDiffusion)
{
    // Franz-Durst self-diffusive mass flux mD is preassembled once per cell
    // in assembleStageResiduals.H and reused across mass/momentum/energy.
    selfDiffusionMassTerm.emplace
    (
        "selfDiffusionMassTerm",
        dgFluxSolver::equationType::massTransport,
        dgFluxSolver::fluxType::diffusive,
        basisField,
        rhoG,
        tMassDiffFlux,
        fluxSolverManager
    );

    selfDiffusionMassTerm->updateFlux();
    massResidual.addTerm(*selfDiffusionMassTerm);
}

#include "addArtificialDiffusionMassTerm.H"

massResidual.calcResidual();

timeDiscretization.addResidual
(
    stateFields.conservative.rho().name(),
    cellI,
    massResidual.R()
);
