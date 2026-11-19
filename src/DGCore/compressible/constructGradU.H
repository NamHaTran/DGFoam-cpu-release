// Reconstruct the primitive velocity gradient from conservative gradients:
//
//     grad(U) = (grad(rhoU) - U grad(rho))/rho.
//
// Include inside a cell loop after cellI has been defined.
const GaussField<scalar>& rhoG =
    stateFields.conservative.rho().gaussFields()[cellI];
const GaussField<vector>& UG =
    stateFields.primitive.U().gaussFields()[cellI];
const GaussField<vector>& SRhoG =
    stateFields.conservativeGrad.rho().gaussFields()[cellI];
const auto tSRhoUG = stateFields.conservativeGrad.rhoU().gaussField(cellI);
const GaussField<tensor>& SRhoUG = tSRhoUG();

GaussField<tensor>& gradUG =
    stateFields.primitiveGrad.U().gaussFields()[cellI];

dg::assign
(
    gradUG,
    (
        dg::expr(SRhoUG)
      - dg::expr(UG)*dg::expr(SRhoG)
    )/dg::expr(rhoG)
);
