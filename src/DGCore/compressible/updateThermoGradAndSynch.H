// Synchronize reconstructed primitive gradients, complete the thermo/EOS
// gradient chain rules, and invalidate gradient-dependent cached state.
stateFields.primitiveGrad.synch();

forAll(mesh.cells(), cellI)
{
    thermo->updateGradient(cellI);
}

thermo->synchGradient();

// massProjection.writeResiduals(Info);
massProjection.clearResiduals();

#include "resetState.H"
