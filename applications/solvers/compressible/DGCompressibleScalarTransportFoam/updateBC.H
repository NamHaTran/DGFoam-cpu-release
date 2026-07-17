// For the current owner cell:
// 1. impose ghost conservative boundary data on rho/rhoU/E,
// 2. reconstruct primitive and thermo traces from that updated conservative
//    boundary state.
//
// This makes the compressible boundary manager the single source of truth for
// physical boundary conditions while still feeding U/p/T to the flux routines.
compressibleBC->update
(
    stateFields.conservative,
    stateFields.primitive,
    cellI
);

// Rebuild p/T/he/a/mu on the just-updated ghost conservative state so the
// boundary face traces used by DG fluxes are fully consistent.
thermo->updateBC(cellI);

GaussField<scalar>& rhoG =
    stateFields.conservative.rho().gaussFields()[cellI];
GaussField<scalar>& rhosG =
    stateFields.conservative.additionalFields().lookup<scalar>("rhos")
        .gaussFields()[cellI];
GaussField<scalar>& sG =
    stateFields.primitive.additionalFields().lookup<scalar>("s")
        .gaussFields()[cellI];
dg::assign(sG, dg::expr(rhosG)/dg::expr(rhoG));
