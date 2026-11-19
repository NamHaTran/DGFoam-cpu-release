# Solver Settings

This page explains the main runtime settings used by a DGFoam case. The examples use the `forwardStep` tutorial for `DGCompressibleFoam`.

Most solver settings are split between:

```text
system/controlDict
system/dgSchemes
constant/dgOptions
```

`controlDict` controls the run itself, `dgSchemes` controls DG discretization choices, and `dgOptions` controls optional stabilization models such as limiters and artificial diffusion.

---

## 1. `system/controlDict`

`controlDict` is the standard OpenFOAM run-control dictionary. In the `forwardStep` case:

```text
application     DGCompressibleFoam;

startFrom       latestTime;
startTime       0.0;

stopAt          endTime;
endTime         0.01;

deltaT          2e-6;

writeControl    adjustableRunTime;
writeInterval   0.0001;

runTimeModifiable true;

adjustTimeStep  true;
maxCo           1.5;
maxDeltaT       0.001;
```

The most important entries are:

| Entry | Meaning |
|---|---|
| `application` | Solver executable to run |
| `startFrom` | Start from `startTime`, `latestTime`, or another OpenFOAM start mode |
| `startTime` | Initial simulation time if `startFrom startTime` is used |
| `endTime` | Final simulation time |
| `deltaT` | Initial time step |
| `writeControl` | Output-time control mode |
| `writeInterval` | Output interval |
| `runTimeModifiable` | Allow dictionaries to be reread during the run where supported |
| `adjustTimeStep` | Allow the solver to adjust the time step |
| `maxCo` | Maximum Courant number used for explicit time-step estimation |
| `maxDeltaT` | Upper limit for the time step |

For explicit DG schemes, the stable time step decreases as the polynomial order increases. `DGCompressibleFoam` estimates the time step using a scaling proportional to:

```text
(pOrder + 1)^2
```

So increasing `pOrder` normally requires a smaller time step or a smaller `maxCo`.

### Function objects and mean fields

Fields created with persistent mean adapters expose registered OpenFOAM
volume fields named `rho_Mean`, `rhoU_Mean`, `E_Mean`, `U_Mean`, `T_Mean`
and `p_Mean`. These are spatial cell averages evaluated from the DG state;
DoF-backed means use the zeroth coefficient and Gauss-only primitive means use
volume quadrature. They carry physical dimensions and are not
time averages or separate time-advanced unknowns.

Use these exact names in standard field-reading OpenFOAM function objects:

```foam
functions
{
    meanExtrema
    {
        type            fieldMinMax;
        libs            (fieldFunctionObjects);
        fields          (rho_Mean U_Mean p_Mean T_Mean);
        executeControl  timeStep;
        executeInterval 1;
        writeControl    writeTime;
    }
}
```

CPU output preparation refreshes physical traces and synchronizes mean
adapters. GPU runs refresh host output initially and each step when `functions`
is present, as well as for scheduled/final writes. Only fields constructed
with a persistent mean adapter are available to function objects in memory.
Functions requiring OpenFOAM thermo/turbulence model objects still need an
appropriate DGFoam-aware implementation.

---

## 2. `system/dgSchemes`

`dgSchemes` contains DG-specific numerical settings. A compact example is:

```text
dgDiscretization
{
    pOrder      1;
}

ddtSchemes
{
    scheme                      SSPRK4;
    localTimeStepping           no;
    localTimeStepMaxRatio       20;
}

fluxSchemes
{
    fluxSolvers
    {
        massConvTermFlux        LaxFriedrichs;
        momentumConvTermFlux    LaxFriedrichs;
        energyConvTermFlux      LaxFriedrichs;
        momentumDiffTermFlux    central;
        energyDiffTermFlux      central;
    }
}
```

### Polynomial order

The polynomial order is set by:

```text
dgDiscretization
{
    pOrder      1;
}
```

`pOrder` controls the order of the local DG basis in each cell.

| `pOrder` | Meaning |
|---|---|
| `0` | Piecewise constant approximation |
| `1` | Linear approximation |
| `2` | Quadratic approximation |
| `3` | Cubic approximation |

Higher `pOrder` increases accuracy for smooth solutions, but also increases memory cost, computation cost, and time-step restriction.

DGFoam is designed so that `pOrder` can be changed during a restart workflow. For example, a user can run a case at a lower `pOrder`, stop the solver, increase `pOrder` in `system/dgSchemes`, and continue from `latestTime`. If the latest time directory does not contain the newly required higher-order DoF files, DGFoam initializes those new DoFs to zero. Conversely, when restarting from a higher `pOrder` to a lower `pOrder`, DGFoam reads only the DoFs required by the lower-order basis and discards the extra higher-order DoFs.

### Time integration

Time integration is selected in:

```text
ddtSchemes
{
    scheme                SSPRK4;
    localTimeStepping     no;
    localTimeStepMaxRatio 20;
}
```

Available explicit time schemes include:

| Dictionary name | Description |
|---|---|
| `Euler` | First-order explicit Euler |
| `RK4` | Classical fourth-order Runge-Kutta |
| `SSPRK2` | Two-stage second-order SSP Runge-Kutta |
| `SSPRK3` | Third-order SSP Runge-Kutta |
| `SSPRK4` | Five-stage fourth-order SSP Runge-Kutta |

For shock-dominated compressible cases, SSP schemes are often safer because they are designed to work well with nonlinear limiting.

`localTimeStepping` enables per-cell local time steps:

```text
localTimeStepping yes;
```

When local time stepping is enabled, `localTimeStepMaxRatio` limits the largest local step relative to the smallest local step. It must be at least `1`.

For physical unsteady simulations, global time stepping is usually preferred:

```text
localTimeStepping no;
```

For steady-state acceleration or pseudo-time marching, local time stepping can be useful.

---

## 3. Flux Schemes

The flux settings in this section describe the current `DGCompressibleFoam` flux configuration. Flux solvers are selected by equation term:

```text
fluxSchemes
{
    fluxSolvers
    {
        massConvTermFlux        LaxFriedrichs;
        momentumConvTermFlux    LaxFriedrichs;
        energyConvTermFlux      LaxFriedrichs;

        momentumDiffTermFlux    central;
        energyDiffTermFlux      central;
    }
}
```

The term names describe where the flux is used:

| Term | Equation part |
|---|---|
| `massConvTermFlux` | Convective mass flux |
| `momentumConvTermFlux` | Convective momentum flux |
| `energyConvTermFlux` | Convective energy flux |
| `momentumDiffTermFlux` | Diffusive momentum flux |
| `energyDiffTermFlux` | Diffusive energy flux |
| `artificialDiffusionMassTermFlux` | Artificial diffusion for mass |
| `artificialDiffusionMomentumTermFlux` | Artificial diffusion for momentum |
| `artificialDiffusionEnergyTermFlux` | Artificial diffusion for energy |

Available convective flux solvers include:

| Flux solver | Character | Robustness | Diffusivity | Typical use |
|---|---|---|---|---|
| `central` | Non-upwind arithmetic average | Low for hyperbolic shocks | Very low | Smooth problems, auxiliary equations, or cases with separate stabilization |
| `LaxFriedrichs` | Local Lax-Friedrichs/Rusanov flux | Very high | High | First stable baseline for compressible cases and strong shocks |
| `HLLE` | Two-wave approximate Riemann solver | Very high | Medium-high | Shock-dominated flows where robustness is more important than contact resolution |
| `HLLC` | Contact-resolving HLL-family solver | High | Medium | Compressible flows with shocks and contact/shear waves |
| `Roe` | Roe linearized approximate Riemann solver | Medium | Low-medium | Sharp contacts and waves after stability is established |
| `AUSM` | Mach-number splitting flux family | Medium-high | Medium | Compressible and hypersonic flows where Mach splitting is useful |
| `ExactToro` | Exact Toro-type Riemann solver | Medium | Low | Reference comparisons or simple perfect-gas Euler tests; more expensive than approximate solvers |

`central` is generally not suitable for convection-dominated compressible flow by itself. For a new shock case, start with `LaxFriedrichs` or `HLLE`, then try less diffusive choices such as `HLLC`, `Roe`, or `AUSM` once the case is stable.

Some flux solvers accept additional settings through `fluxSolversCoeffs`, placed beside the `fluxSolvers` subdictionary:

```text
fluxSchemes
{
    fluxSolvers
    {
        massConvTermFlux        HLLC;
        momentumConvTermFlux    HLLC;
        energyConvTermFlux      HLLC;
    }

    fluxSolversCoeffs
    {
        HLLCCoeffs
        {
            speedEstimate       roeEinfeldt;
        }
    }
}
```

For `HLLC` and `HLLE`, `speedEstimate` can be `davis` or `roeEinfeldt`. The default is `davis`, which is usually more dissipative and robust. `roeEinfeldt` is typically less diffusive.

For `AUSM`, use `AUSMCoeffs`:

```text
fluxSolversCoeffs
{
    AUSMCoeffs
    {
        variant             AUSM2;
        // Mco              0.01;   // used by AUSM3
    }
}
```

Available `variant` values are `AUSM0`, `AUSM1`, `AUSM2`, and `AUSM3`; the default is `AUSM2`.

For diffusive or artificial-diffusion terms, use a diffusive flux such as:

```text
centralPenalty
```

`centralPenalty` requires a diffusion-coefficient field name, and can also take a penalty coefficient:

```text
fluxSolversCoeffs
{
    centralPenaltyCoeffs
    {
        diffCoef            muAV;
        CIP                 1.0;
    }
}
```

For term-specific settings, use `<termName>Coeffs`, for example `momentumDiffTermFluxCoeffs`, instead of the shared `centralPenaltyCoeffs` block.

The `forwardStep` case defines artificial-diffusion flux entries even though the artificial-diffusion model is commented out in `constant/dgOptions`:

```text
artificialDiffusionMassTermFlux     centralPenalty;
artificialDiffusionMomentumTermFlux centralPenalty;
artificialDiffusionEnergyTermFlux   centralPenalty;
```

This makes it easy to enable artificial diffusion later without restructuring `dgSchemes`.

---

## 4. Term-specific Flux Coefficients

When several terms use the same flux solver but need different settings, use a term-specific coefficient dictionary named `<termName>Coeffs`:

```text
fluxSchemes
{
    fluxSolvers
    {
        artificialDiffusionMassTermFlux     centralPenalty;
        artificialDiffusionEnergyTermFlux   centralPenalty;
    }

    fluxSolversCoeffs
    {
        artificialDiffusionMassTermFluxCoeffs
        {
            diffCoef  muAV;
            CIP       5.0;
        }

        artificialDiffusionEnergyTermFluxCoeffs
        {
            diffCoef  muAV;
            CIP       5.0;
        }
    }
}
```

For `centralPenalty`, common entries are:

| Entry | Meaning |
|---|---|
| `diffCoef` | Name of the diffusion coefficient field, such as `muAV` |
| `CIP` | Penalty coefficient |

---

## 5. `constant/dgOptions`

`dgOptions` stores optional DG models. The most common entries are limiters and artificial diffusion.

### Positivity-preserving limiter

The `forwardStep` case enables a positivity-preserving limiter:

```text
limiters
{
    ppLimiter
    {
        type        positivityPreserving;
        report      true;
        density     rho;
        momentum    rhoU;
        energy      E;
        tolerance   1e-6;
        writeTheta  true;
        Tmin        200;
        Tmax        15000;
        rhoMin      1e-6;
        rhoMax      1000;
        magUMax     5e3;
    }
}
```

Important entries are:

| Entry | Meaning |
|---|---|
| `type` | Limiter type |
| `report` | Print limiter information |
| `density` | Conservative density field name |
| `momentum` | Conservative momentum field name |
| `energy` | Conservative energy field name |
| `tolerance` | Small positive tolerance |
| `writeTheta` | Write limiter factors such as `theta1` and `theta2` |
| `Tmin`, `Tmax` | Temperature bounds |
| `rhoMin`, `rhoMax` | Density bounds |
| `magUMax` | Velocity-magnitude bound |

For strong shocks, a positivity limiter is often important because it prevents nonphysical density or temperature values from destabilizing the computation.

### Artificial diffusion

Artificial diffusion can be configured in `constant/dgOptions`:

```text
artificialDiffusion
{
    enabled       true;
    type          NonSmooth;
    mu0           1.0e-4;
    sensorOffset  1;
    Skappa        -6.0;
    Kappa         0.25;
    diffusiveCFL  2.0;
    report        true;
}
```

Important entries are:

| Entry | Meaning |
|---|---|
| `enabled` | Turn artificial diffusion on or off |
| `type` | Artificial-diffusion model |
| `mu0` | Base artificial-viscosity scale |
| `sensorOffset` | Sensor offset parameter |
| `Skappa` | Sensor threshold parameter |
| `Kappa` | Sensor smoothing or activation parameter |
| `diffusiveCFL` | Time-step restriction for artificial diffusion |
| `report` | Print artificial-diffusion information |

When artificial diffusion is enabled, the solver also considers a diffusive time-step limit.

### Physical artificial diffusion

An alternative shock-capturing model adds dynamic viscosity and heat
conductivity to the physical diffusive fluxes:

```foam
artificialDiffusion
{
    enabled         true;
    type            Physical;
    sensor          Dilatation;
    mu0             0.1;
    ducros          true;
    ducrosEpsilon   1e-6;
    PrAV            0.72;
    diffusiveCFL    0.25;
    report          false;
}
```

`Physical` and `NonSmooth` are alternative selections. Physical adds no mass
flux and needs no `artificialDiffusion*TermFlux` entries; retain the physical
momentum/energy diffusive flux entries. The current model supports `constantCp`,
Dilatation sensing and smoothing Off. It stores a maximum viscosity per cell
and applies Ducros filtering to suppress activation in vortical flow.

With adaptive stepping or LTS, its stability estimate refreshes boundary
states and gradients before the initial and subsequent CFL calculations.
Output includes `muPhysicalAV`, `physicalShockSensor`, and `physicalDucros`.
`muPhysicalAV` is dynamic viscosity; NonSmooth's `muAV` is diffusivity.

### Residual monitoring and convergence

Optional steady convergence controls belong in `system/dgSolution`:

```foam
solutionControl
{
    tolerances
    {
        rho     1e-5;
        rhoU    (1e-6 1e-8 1e-5);
        E       1e-5;
    }
}
```

Vector tolerances require three components. The monitor samples stage-zero
spatial residuals before updating conservative DoFs, using the diagonal-mass
weighted norm divided by total volume. Each component is normalized by its
maximum over the first five samples, then that reference is fixed. A component
whose first nonzero sample occurs later initializes its reference then.

After warmup, every selected component must satisfy tolerance for 20 consecutive
samples. Without matching tolerances the solver only monitors. Convergence
forces a final write of the evaluated state before another RK update.

History is written to
`postProcessing/dgResiduals/<first-sample-time>/residuals.dat`. Normalization and
convergence state are saved in `<time>/uniform/dgResidualMonitorState` for
restart. CPU and GPU use the same host monitor and component ordering.

### Performance reports

For the base CPU/GPU solvers, `system/controlDict` can contain:

```foam
performanceReport
{
    enabled     true;
    warmupSteps 10;
    nSteps      100;
    nEq         5;
    file        performance.dat;
}
```

The measured window suppresses ordinary per-step logs and writes. The report
uses maximum rank wall time and the FLEXI-style performance index
`wallTime*nProcs/(nDofs*nSteps*nRKStages)`. GPU event time is diagnostic;
PID uses wall time. `nDofs` counts spatial DoFs, while `nEq` affects the reported
unknown count. This block is disabled when absent.

---

## 6. Practical Settings

For a robust starting point for shock-dominated compressible flow:

```text
dgDiscretization
{
    pOrder      1;
}

ddtSchemes
{
    scheme                SSPRK3;
    localTimeStepping     no;
}

fluxSchemes
{
    fluxSolvers
    {
        massConvTermFlux        LaxFriedrichs;
        momentumConvTermFlux    LaxFriedrichs;
        energyConvTermFlux      LaxFriedrichs;
        momentumDiffTermFlux    central;
        energyDiffTermFlux      central;
    }
}
```

Then tune the case in this order:

1. Start with a conservative `maxCo`.
2. Confirm the initial conservative fields are physically valid.
3. Enable the positivity-preserving limiter for shock or high-Mach cases.
4. Increase `pOrder` only after the lower-order case runs stably.
5. Try contact-resolving fluxes such as `HLLC`, `Roe`, or `AUSM` after the baseline case is working.
6. Add artificial diffusion if the solution contains unresolved oscillations near shocks or discontinuities.

---

## 7. Troubleshooting

Common symptoms and settings to check:

| Symptom | Check |
|---|---|
| Solver becomes unstable immediately | Initial `rho`, `rhoU`, and `E`; primitive state; thermophysical model |
| Negative density or temperature | Positivity limiter settings in `constant/dgOptions` |
| Time step is too large | Lower `maxCo`, lower `maxDeltaT`, or disable aggressive local time stepping |
| Time step is very small | Mesh size, wave speed, `pOrder`, artificial-diffusion strength |
| Excessive oscillations near shocks | Limiter, artificial diffusion, more dissipative flux |
| Contacts are too smeared | Try `HLLC`, `Roe`, or `AUSM` after stability is established |
| Runtime selection error for a flux or time scheme | Check the dictionary name and spelling in `system/dgSchemes` |
