// Cell-local aliases for the Gauss fields of the Navier-Stokes-Fourier state.
// Include inside a cell loop after cellI has been defined.
GaussField<vector>& UG =
    stateFields.primitive.U().gaussFields()[cellI];
GaussField<scalar>& TG =
    stateFields.primitive.T().gaussFields()[cellI];
GaussField<scalar>& pG =
    stateFields.primitive.p().gaussFields()[cellI];

GaussField<scalar>& EG =
    stateFields.conservative.E().gaussFields()[cellI];
GaussField<scalar>& rhoG =
    stateFields.conservative.rho().gaussFields()[cellI];
GaussField<vector>& rhoUG =
    stateFields.conservative.rhoU().gaussFields()[cellI];

GaussField<vector>& SRhoG =
    stateFields.conservativeGrad.rho().gaussFields()[cellI];
GaussField<tensor>& SRhoUG =
    stateFields.conservativeGrad.rhoU().gaussFields()[cellI];
GaussField<vector>& SEG =
    stateFields.conservativeGrad.E().gaussFields()[cellI];

GaussField<tensor>& gradUG =
    stateFields.primitiveGrad.U().gaussFields()[cellI];
GaussField<vector>& gradPG =
    stateFields.primitiveGrad.p().gaussFields()[cellI];
GaussField<vector>& gradTG =
    stateFields.primitiveGrad.T().gaussFields()[cellI];

// Transport properties are cached by dgThermo during update/updateBC from
// the limited/clamped temperature field.
const GaussField<scalar>& muG =
    stateFields.thermophysical.mu().gaussFields()[cellI];
const GaussField<scalar>& kappaG =
    stateFields.thermophysical.kappa().gaussFields()[cellI];
