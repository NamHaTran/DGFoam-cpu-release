// Passive-scalar conservative-to-primitive closure:
//
//     s = rhos/rho
const GaussField<scalar>& passiveRhoG =
    stateFields.conservative.rho().gaussFields()[cellI];
const GaussField<scalar>& passiveRhosG =
    stateFields.conservative.additionalFields().lookup<scalar>("rhos")
        .gaussFields()[cellI];
GaussField<scalar>& passiveSG =
    stateFields.primitive.additionalFields().lookup<scalar>("s")
        .gaussFields()[cellI];

dg::assign
(
    passiveSG,
    dg::expr(passiveRhosG)/dg::expr(passiveRhoG)
);

stateFields.primitive.additionalFields().lookup<scalar>("s")
    .updateMeanFieldCellIfPresent(cellI);
