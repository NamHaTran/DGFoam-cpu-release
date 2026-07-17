// Passive conservative scalar:
//     d(rhos)/dt + div(rhos*U) = div(rho*D_s*grad(s)).
GaussField<scalar>& rhosG =
    stateFields.conservative.additionalFields().lookup<scalar>("rhos")
        .gaussFields()[cellI];

tmp<GaussField<vector>> tScalarFlux =
    dg::evaluate<vector>
    (
        dg::expr(rhosG)*dg::expr(UG),
        cellI,
        &dgMesh
    );

dgConvectiveTerm<scalar, vector> scalarConvTerm
(
    "scalarConvTerm",
    dgFluxSolver::equationType::scalarTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    rhosG,
    tScalarFlux,
    fluxSolverManager
);
scalarConvTerm.updateFlux();

const GaussField<vector>& gradSG =
    stateFields.primitiveGrad.additionalFields().lookup<vector>("gradS")
        .gaussFields()[cellI];

tmp<GaussField<vector>> tScalarDiffusiveFlux =
    dg::evaluate<vector>
    (
       -scalarDiffusivity
       *dg::expr(rhoG)*dg::expr(gradSG),
        cellI,
        &dgMesh
    );

dgDiffusiveTerm<scalar, vector> scalarDiffTerm
(
    "scalarDiffTerm",
    dgFluxSolver::equationType::scalarTransport,
    dgFluxSolver::fluxType::diffusive,
    basisField,
    rhosG,
    tScalarDiffusiveFlux,
    fluxSolverManager
);
scalarDiffTerm.updateFlux();

dgResidual<scalar, vector> scalarResidual(basisField);
scalarResidual.addTerm(scalarConvTerm);
scalarResidual.addTerm(scalarDiffTerm);
scalarResidual.calcResidual();

timeDiscretization.addResidual
(
    stateFields.conservative.additionalFields()
        .lookup<scalar>("rhos").name(),
    cellI,
    scalarResidual.R()
);
