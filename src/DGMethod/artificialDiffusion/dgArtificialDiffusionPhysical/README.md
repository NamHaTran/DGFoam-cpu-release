# Physical shock capturing with Ducros filtering

`Physical` adds artificial **dynamic** viscosity to Newtonian stress and
artificial heat conductivity to Fourier conduction. It contributes no mass
flux. The existing `NonSmooth` conservative Laplacian model remains available;
the two models are selected by the same `artificialDiffusion/type` entry and
are mutually exclusive.

Enable it in `constant/dgOptions`:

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

The block is optional and disabled by default. The first implementation
supports `constantCp`, `sensor Dilatation`, and `smoothing Off`. Modal sensing
and C0 smoothing are not implemented. No `artificialDiffusionMassTermFlux`,
`artificialDiffusionMomentumTermFlux`, or `artificialDiffusionEnergyTermFlux`
entries are needed for Physical. Keep the existing physical diffusive fluxes
configured, normally `central`; this change adds no new penalty formulation.
Model coefficients are read at construction; changing model type requires a
restart.

For each solution-volume and cell-interior face Gauss point:

```text
ell    = shortest_cell_edge / max(p, 1)
lambda = |U| + a
theta  = div(U)
sensor = ell * max(-theta, 0) / a

d      = ell * theta / lambda
w      = ell * curl(U) / lambda
D      = d^2 / (d^2 + |w|^2 + ducrosEpsilon^2)   [or 1 with ducros false]
muAV   = mu0 * rho * lambda * ell * sensor * D
```

The dimensionless regularizer follows the local wave-speed and length scales;
it is not an absolute dimensional floor on velocity gradients. Uniform flow,
expansion, and divergence-free shear/rotation produce zero artificial
viscosity. Ducros suppresses the viscosity in flow dominated by vorticity.
Invalid density, sound speed, gradients, or nonfinite coefficients are errors.

To reuse the existing DG coefficient synchronization and limit changes in the
solver, the maximum pointwise viscosity is retained as one constant per cell.
This differs from Nektar++'s pointwise Physical coefficient. Both CPU and GPU
use this same cell-maximum convention and the same shared numerical formulas.
The density-modal NonSmooth sensor and its parameters are unchanged.

On CPU the cell constants are assigned directly to volume and face Gauss
values after all cells have been updated, without modal DoFs or polynomial
interpolation. Processor traces are exchanged with `dgField::synch()`. Physical boundary
plus and middle traces take the interior value. Existing numerical fluxes
combine the two coefficient-weighted physical fluxes on internal faces. The
coefficient is recomputed after the auxiliary gradients at every RK stage.

```text
mu_eff    = mu_molecular    + muAV
kappa_eff = kappa_molecular + Cp * muAV / PrAV
```

Only the viscous-stress and heat-conduction expressions use these effective
values. Molecular `mu` and `kappa`, thermo reconstruction, slip/jump laws,
Franz-Durst mass self diffusion, and passive-scalar diffusivity are unchanged.
The existing positivity limiter is still needed.

When `adjustTimeStep` or local pseudo-time stepping is enabled, fresh boundary
states and gradients are also built before the first and each subsequent time
step estimate. The added restriction considers molecular plus artificial
transport, including both traces of every face:

```text
nu_max = max_over_volume_and_both_face_sides
         ( (4/3)*mu_eff/rho, kappa_eff/(rho*Cv) )
dt_diff = diffusiveCFL * shortest_cell_edge^2 / ((p+1)^4 * nu_max)
```

`diffusiveCFL` is a tunable explicit stability estimate, not a guarantee for
arbitrary geometry or penalty strength. Fixed time stepping remains under the
case's control. An inactive cell next to a shock still sees the neighbouring
coefficient in this estimate.

Both NSF CPU/GPU solvers and their passive-scalar variants use the model.
Disabled cases allocate no Physical fields or device buffers. On GPU the
sensor and time-step limits run in CUDA kernels. Three scalars per cell retain
the viscosity, sensor and Ducros maxima on the device. Fluxes and time-step
limits read the cell coefficient directly; face traces select the owner or
neighbour constant, with physical boundary traces taking the owner value.
No coefficient Gauss buffers, modal DoFs, host interpolation or host MPI exchange
are used on GPU. The GPU solver does not support processor boundaries.
Cell results are downloaded only when writing output. With `report true`,
CPU maxima are reported on each update and GPU maxima only at output events.

Output fields describe the most recent coefficient evaluation:

- `muPhysicalAV`: one artificial dynamic viscosity value per cell, Pa s; no DoF files.
- `physicalShockSensor`: maximum dimensionless compression sensor in the cell.
- `physicalDucros`: maximum Ducros factor in the cell, independently of the
  point that supplies the maximum viscosity.

Diagnostics are not restart state: all coefficients are recomputed from the
solution. `muPhysicalAV` is a standard volume field with dynamic-viscosity
dimensions, unlike NonSmooth's diffusivity in square metres per second.
Older DoF files already present in case time directories are not removed.

Reference: the local Nektar++ `CompressibleFlowSolver/Misc/VariableConverter.cpp`
(`GetMuAv`, `ApplyDucros`, `SetAv`) and
`EquationSystems/NavierStokesCFE.cpp` (`GetViscosityAndThermalCondFromTemp`).
Nektar++ uses the molecular Prandtl number for its added conductivity; `PrAV`
here is independently configurable and preserves the molecular conductivity.
