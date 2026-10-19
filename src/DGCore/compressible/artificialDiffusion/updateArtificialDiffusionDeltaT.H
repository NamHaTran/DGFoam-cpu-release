// Refresh artificial viscosity before evaluating its diffusive time-step
// restriction.
const bool artificialDiff = artificialDiffNonSmooth.enabled();

if (artificialDiff)
{
    artificialDiffNonSmooth.updateMuAV();
}

if (physicalDiffusion.enabled())
{
    // Fresh gradients are needed before the initial and every subsequent CFL estimate.
    // Do not clear stage residuals here: the time integrator is outside its loop.
    #include "synchPrimary.H"
    forAll(mesh.cells(), cellI)
    {
        #include "updateBC.H"
    }
    #include "resetState.H"
    #include "solveAuxiliaryEqn.H"
    physicalDiffusion.update
    (
        stateFields.conservative.rho(), stateFields.primitive.U(),
        stateFields.thermophysical.a(), stateFields.primitiveGrad.U()
    );
}
