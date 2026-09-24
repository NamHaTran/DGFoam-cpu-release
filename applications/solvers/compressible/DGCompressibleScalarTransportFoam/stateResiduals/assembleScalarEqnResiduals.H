// Passive conservative scalar:
//     d(rhos)/dt + div(rhos*U) = div(rho*D_s*grad(s)).
GaussField<scalar>& rhosG =
    stateFields.conservative.additionalFields().lookup<scalar>("rhos")
        .gaussFields()[cellI];

tmp<GaussField<vector>> tSFlux =
    dg::evaluate<vector>
    (
        dg::expr(rhosG)*dg::expr(UG),
        cellI,
        &dgMesh
    );

dgConvectiveTerm<scalar, vector> sConvTerm
(
    "scalarConvTerm",
    dgFluxSolver::equationType::scalarTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    rhosG,
    tSFlux,
    fluxSolverMgr
);
sConvTerm.updateFlux();

const GaussField<vector>& gradSG =
    stateFields.primitiveGrad.additionalFields().lookup<vector>("gradS")
        .gaussFields()[cellI];

tmp<GaussField<vector>> tSDiffFlux =
    dg::evaluate<vector>
    (
       -sD
       *dg::expr(rhoG)*dg::expr(gradSG),
        cellI,
        &dgMesh
    );

dgDiffusiveTerm<scalar, vector> sDiffTerm
(
    "scalarDiffTerm",
    dgFluxSolver::equationType::scalarTransport,
    dgFluxSolver::fluxType::diffusive,
    basisField,
    rhosG,
    tSDiffFlux,
    fluxSolverMgr
);
sDiffTerm.updateFlux();

dgResidual<scalar, vector> sRes(basisField);
sRes.addTerm(sConvTerm);
sRes.addTerm(sDiffTerm);
sRes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.additionalFields()
        .lookup<scalar>("rhos").name(),
    cellI,
    sRes.R()
);
