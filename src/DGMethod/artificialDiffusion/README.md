# CPU artificial diffusion

`dgArtificialDiffusionNonSmooth` implements the Laplacian `NonSmooth` shock
capturing model from the local Nektar++ reference. The CPU compressible solver
already assembles its conservative diffusion terms:

```
Q = (rho, rhoU, E)
dQ/dt + div(Fphysical) = div(muAV grad(Q))
muAV = activation * mu0 * max_cell(|U| + a) * h_min/max(p, 1)
```

`muAV` is a diffusivity (length squared per time), not an addition to the
dynamic molecular viscosity. `h_min` is the shortest mesh edge in the cell,
cached when the model is constructed. The mesh is assumed to remain fixed.

The density sensor reconstructs the highest `sensorOffset` modal shells and
compares their squared norm with the squared norm of the full density.
`sensorRatio Amplitude` takes the square root of that ratio before `log10`;
`sensorRatio Energy` takes `log10` of the ratio directly. The logarithm is
floored at machine epsilon. DGFoam retains its physical quadrature weights
and Jacobian for these L2 norms; the Nektar++ reference uses unweighted sums
over solution points, so sensor values need not be identical on mixed cells.

The activation is zero below `s0 - Kappa`, one above `s0 + Kappa`, and follows
a sine ramp between these limits, with
`s0 = Skappa - 4.25*log10(max(p, 2))`. Linear cells therefore use the same
threshold as quadratic cells. When `sensorOffset > p`, including `p = 0`,
activation is zero because no lower-order polynomial remains for comparison.
Changing the sensor ratio generally requires retuning `Skappa` and `Kappa`.

Enable the model in `constant/dgOptions`:

```
artificialDiffusion
{
    enabled       true;
    type          NonSmooth;
    mu0           1.0;
    Skappa       -1.0;
    Kappa         0.25;
    sensorOffset  1;
    sensorRatio   Amplitude;
    diffusiveCFL  0.25;
    report        false;
}
```

Configure the existing diffusive fluxes in `system/dgSchemes`, alongside
the physical convective and diffusive fluxes:

```
fluxSchemes
{
    fluxSolvers
    {
        // Keep the physical flux entries here as well.
        artificialDiffusionMassTermFlux      centralPenalty;
        artificialDiffusionMomentumTermFlux  centralPenalty;
        artificialDiffusionEnergyTermFlux    centralPenalty;
    }

    fluxSolversCoeffs
    {
        artificialDiffusionMassTermFluxCoeffs
        {
            diffCoef muAV;
            CIP      1.0;
        }
        artificialDiffusionMomentumTermFluxCoeffs
        {
            diffCoef muAV;
            CIP      1.0;
        }
        artificialDiffusionEnergyTermFluxCoeffs
        {
            diffCoef muAV;
            CIP      1.0;
        }
    }
}
```

The coefficient is refreshed for each stage. All cell coefficients are set
before assigning face traces directly, then processor traces are exchanged.
The coefficient field stores Gauss values without modal DoFs; no polynomial
interpolation or higher-order DoF output is needed.
Physical boundary traces take the interior coefficient. Conservative states
and gradients continue to use the solver's existing boundary conditions.
The local explicit diffusion time-step estimate includes coefficients from
neighbour traces, so an inactive cell adjoining a shocked cell receives a
diffusive restriction too. This estimate is applied when adaptive stepping
or local time stepping is enabled. `diffusiveCFL` must be chosen consistently
with the numerical flux and its penalty strength; it is not a universal
stability guarantee for arbitrary `CIP` or cell aspect ratio.

With no `artificialDiffusion` dictionary or `enabled false`, the model
contributes no residual. Existing cases retain the amplitude sensor by
default. Compared with the previous CPU model, enabled cases change at
linear order and when the shortest edge differs from `3*volume/totalArea`.

Reference implementation under
`/mnt/c/NAM/Works/referenceSourceCodes/nektar++/solvers/CompressibleFlowSolver/`:

- `ArtificialDiffusion/NonSmoothShockCapture.cpp`:
  `v_GetArtificialViscosity`, wave-speed and minimum-edge scaling.
- `ArtificialDiffusion/ArtificialDiffusion.cpp`:
  `GetFluxVector`, diffusion of every conservative variable with LDG.
- `Misc/VariableConverter.cpp`: `GetSensor` and `SetElmtMinHP`.
  DGFoam's `sensorRatio` corresponds to Nektar++ `ShockSensorRatio`.

This is the conservative Laplacian model, separate from Nektar++'s
`ShockCaptureType Physical` viscosity/stress model. DGFoam uses its existing
LDG gradient projection and selectable diffusive flux instead of copying
Nektar++'s diffusion operator.

The optional [Physical/Ducros model](dgArtificialDiffusionPhysical/README.md)
adds dynamic viscosity through stress and heat flux on both CPU and GPU.
