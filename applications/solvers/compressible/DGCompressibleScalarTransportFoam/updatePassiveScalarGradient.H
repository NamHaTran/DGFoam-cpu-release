// Passive-scalar conservative-gradient-to-primitive-gradient closure:
//
//     grad(s) = (SRhos - s*SRho)/rho
const GaussField<scalar>& passiveGradientRhoG =
    stateFields.conservative.rho().gaussFields()[cellI];
const GaussField<scalar>& passiveGradientSG =
    stateFields.primitive.additionalFields().lookup<scalar>("s")
        .gaussFields()[cellI];
const GaussField<vector>& passiveSRhoG =
    stateFields.conservativeGrad.rho().gaussFields()[cellI];
const GaussField<vector>& passiveSRhosG =
    stateFields.conservativeGrad.additionalFields().lookup<vector>("SRhos")
        .gaussFields()[cellI];
GaussField<vector>& passiveGradSG =
    stateFields.primitiveGrad.additionalFields().lookup<vector>("gradS")
        .gaussFields()[cellI];

dg::assign
(
    passiveGradSG,
    (
        dg::expr(passiveSRhosG)
      - dg::expr(passiveGradientSG)*dg::expr(passiveSRhoG)
    )/dg::expr(passiveGradientRhoG)
);
