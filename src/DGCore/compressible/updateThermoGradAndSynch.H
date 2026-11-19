// Synchronize reconstructed primitive gradients, complete the thermo/EOS
// gradient chain rules, and invalidate gradient-dependent cached state.
stateFields.primitiveGrad.synch();

forAll(mesh.cells(), cellI)
{
    thermo->updateGradient(cellI);
}

thermo->synchGradient();

// Gradient DoFs also hold assembly residuals. Keep the projected values
// available to downstream consumers until the next auxiliary assembly.

#include "resetState.H"
