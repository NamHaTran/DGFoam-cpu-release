// Assemble the semi-discrete compressible Navier-Stokes-Fourier residual
// cell by cell.
//
// The conservative system is written in divergence/source form as
//
//     dQ/dt + div(Fc(Q) + Fd(Q, gradQ)) = S,
//
// with Q = (rho, rhoU, E).  This readable version builds the fluxes using
// dgExpr algebra on GaussField objects.  Equation-specific assembly lives in
// the three includes below:
//
//     mass     : convective + Franz-Durst mass diffusion
//     momentum : convective + viscous/mass-diffusive stress + gravity
//     energy   : convective + mechanical/thermal fluxes + volume sources
const bool selfDiffusion = thermo->selfDiffusion();
const scalar selfDiffCoeffScale = thermo->selfDiffCoeffScale();
#include "prepareArtificialDiffusion.H"

forAll(mesh.cells(), cellI)
{
    // dgBasisField exposes basis values/derivatives for the current cell and
    // is reused by every PDE term assembled on this cell.
    const Foam::dgBasisField& basisField = dgMesh.basisField(cellI);

    #include "accessGaussFields.H"
    #include "accessArtificialDiffusionGaussField.H"

    tmp<GaussField<vector>> tMassDiffFlux;

    if (selfDiffusion)
    {
        // Franz-Durst mass diffusion is preassembled once per cell and reused across all three PDEs
        const auto massDiffFluxExpr =
           -selfDiffCoeffScale*dg::expr(muG)
           *(
                dg::expr(gradPG)/dg::expr(pG)
              - scalar(0.5)*dg::expr(gradTG)/dg::expr(TG)
            );

        tMassDiffFlux =
            dg::evaluate<vector>(massDiffFluxExpr, cellI, &dgMesh);

        compressibleBC->correctFlux(tMassDiffFlux.ref());
    }

    #include "stateResiduals/assembleMassEqnResiduals.H"
    #include "stateResiduals/assembleMomentumEqnResiduals.H"
    #include "stateResiduals/assembleEnergyEqnResiduals.H"
    #include "stateResiduals/assembleScalarEqnResiduals.H"
}
