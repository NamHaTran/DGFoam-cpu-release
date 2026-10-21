// Apply the explicit stage update to every conservative field once residuals
// are known, then rebuild the primitive/thermo data required by the next stage.
forAll(mesh.cells(), cellI)
{
    // updateStage() pulls the residual buffer for this cell and applies the
    // active explicit scheme (Euler, RK, SSPRK, ...) to rho/rhoU/E. The time
    // discretization driver selects either global deltaT or local pseudo-deltaT.
    timeDisc.updateStage(cellI);
}

// Every neighbour now owns the updated DoFs. Rebuild Gauss values and save
// the pre-limiter RK intermediates in a separate all-cell pass.
forAll(mesh.cells(), cellI)
{
    timeDisc.saveStageFields(cellI);
}

// Limit the updated conservative stage state before it is reused by the next
// stage. Limiters act on the conservative DG fields directly, so refresh the
// primitive and thermo fields afterwards.
limiterMgr.correct();

// The limiter modifies the authoritative conservative stage state, so
// synchronize rho/rhoU/E before rebuilding any primitive variables from it.
#include "synchConservative.H"

forAll(mesh.cells(), cellI)
{
    // The conservative thermo model reconstructs U as well as the thermal
    // fields from the synchronized stage state.
    thermo->update(cellI);
}

// he, a, and mu are thermo-owned fields, so thermo handles their processor
// synchronization internally after the cell-local reconstruction is complete.
thermo->synch();
// Primitive processor traces are exchanged by prepareStageFields.H before
// the next residual, or by updateMeanFields.H after the final stage.
