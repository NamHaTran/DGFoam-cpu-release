// Solve the LDG auxiliary-gradient block for the current explicit stage.
//
// The viscous Navier-Stokes-Fourier residual needs grad(U) and grad(T), but
// the time integrator advances conservative variables.  This include therefore
// does the gradient update in two layers:
//
// 1. Project conservative gradients with the local DG mass matrix:
//
//        SRho  = grad(rho)
//        SRhoU = grad(rhoU)
//        SE    = grad(E)
//
//    auxEqnResidual assembles the weak gradient equation
//
//        M S = - int_Omega C grad(phi) dV
//              + int_dOmega phi C* n dS
//
//    where C is rho, rhoU, or E.  Internal and processor faces use the
//    LDG-style central state C* = 0.5*(C- + C+).  Physical boundary faces use
//    the middle state already supplied by updateBC.H through
//    faceGaussField::midValues().
//
// 2. Rebuild primitive/thermal gradients from those conservative gradients.
//    In particular, gradU is not solved as an independent DoF field here; it
//    is reconstructed pointwise from SRho and SRhoU by the quotient rule:
//
//        grad(U) = (grad(rhoU) - U grad(rho))/rho.
//
//    thermo->updateGradient() then applies the energy/EOS chain rules to get
//    grad(T) and grad(p) from SRho, SE, and gradU.

/*
Foam::debugTools::writeAuxiliaryBoundaryMidState
(
    timeDiscretization.stage(),
    dgMesh,
    stateFields.conservative
);
*/

#include "solveConservativeGradientContext.H"

forAll(mesh.cells(), cellI)
{
    #include "constructGradU.H"
}

#include "updateThermoGradAndSynch.H"
