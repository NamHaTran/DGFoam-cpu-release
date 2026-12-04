# myRhoCentralFoam

Copied from the locally installed OpenFOAM v2512 solver:

```text
/home/namhtran/OpenFOAM/OpenFOAM-v2512/applications/solvers/compressible/rhoCentralFoam
```

The original time integration, central-upwind fluxes, thermodynamics, turbulence
and boundary treatment are retained. The added monitor evaluates the conservative
spatial RHS before the first conservative solve of each outer iteration. It does
not change the update formula or impose a convergence stopping condition.

## Build and run

Use an OpenFOAM v2512 environment, then build explicitly when desired:

```sh
cd OFCustomizedSolvers/myRhoCentralFoam
./Allwmake
```

The executable is installed as `$FOAM_USER_APPBIN/myRhoCentralFoam`.
Run an existing `rhoCentralFoam` case with:

```sh
myRhoCentralFoam
# or, after decomposing the case:
mpirun -np 4 myRhoCentralFoam -parallel
```

No additional case dictionary is required. Set `application myRhoCentralFoam;`
in `system/controlDict` when using scripts that read that entry.

The installed OpenFOAM `librhoCentralFoam` supplies the original boundary patch
classes. `BCs/` retains their source snapshot and provides the local fixed-rho
header. The top-level `Allwmake` builds only the customized executable; it does
not rebuild or overwrite the installed boundary library or stock solver.

## Spatial residual

For each conservative component `rho`, `rhoUx`, `rhoUy`, `rhoUz`, `rhoE`, write:

```text
V_K dq_K/dt = R_K
L_K = R_K / V_K
raw = sqrt(globalSum(V_K * L_K^2) / globalSum(V_K))
```

This is the finite-volume counterpart of DGFoam's mass-weighted residual:

```text
raw_DG = sqrt(globalSum(R_j^2 / massDiag_j) / globalVolume)
```

The spatial RHS is assembled from the existing fluxes and viscous operators:

```text
L_rho  = -div(phi)
L_rhoU = -div(phiUp) + laplacian(muEff, U) + div(tauMC)
L_rhoE = -div(phiEp) + div(sigmaDotU) + laplacian(alphaEff, e)
```

The momentum and thermal Laplacians are included only when the original solver
activates its viscous correction. The work flux is evaluated with the input
velocity, before the split update changes it. All monitor terms therefore use
one common state. Explicit monitor Laplacians select the same named spatial
schemes as the original implicit operators. No time derivative, physical time
step or local pseudo-time step is included in these residuals.

Raw residuals have the units of their conservative component per second. Vector
components are measured separately. MPI reductions include every rank; only the
master writes the history. Invalid values, nonpositive cell volumes and
non-finite reductions terminate with a diagnostic instead of reporting convergence.

## Normalization

Each component has an independent reference:

```text
reference = maximum raw residual over samples 1 through 5
normalized = raw / reference
```

During the first five samples the current running maximum is used and `warmup`
is `1`. After sample five, the reference is frozen and `warmup` is `0`.
Earlier history rows retain their then-current reference, exactly as in DGFoam's
online monitoring. Values above one are allowed and are never clipped.

A zero raw residual with a zero reference reports normalized zero. If a component
is zero throughout warmup, its first nonzero sample initializes its reference,
even after sample five. This matches the DGFoam monitor's behavior.

## History and restart

History is written and flushed once per iteration to:

```text
<case>/postProcessing/myRhoCentralFoamResiduals/<first-sample-time>/residuals.dat
```

This uses the `postProcessing` directory spelling used by DGFoam and OpenFOAM.
In parallel the file is written at the case root, outside `processor*/`.

The columns are:

| Columns | Contents |
| --- | --- |
| 1 | Cumulative residual sample/iteration number |
| 2 | Current solver simulation-time label |
| 3 | Global `deltaT` (not the per-cell pseudo-time step in LTS mode) |
| 4 | Cumulative solver CPU time in seconds, on the master rank |
| 5 | Cumulative elapsed wall time in seconds, on the master rank |
| 6–10 | Raw `rho`, `rhoUx`, `rhoUy`, `rhoUz`, `rhoE` residuals |
| 11–15 | Normalized residuals in the same order |
| 16–20 | Current normalization references in the same order |
| 21 | Warmup flag |

The sample precedes the conservative update; the time label is the current outer
loop label, as in DGFoam. CPU and wall times are cumulative within the current
solver process and restart from zero when the solver is restarted.

References, sample count and component ordering are saved automatically with
solution writes in:

```text
<time>/uniform/myRhoCentralFoamResidualState
```

In a decomposed case this dictionary is written in each processor's time folder.
Restart restores the references and continues an unfinished warmup, or retains
frozen references. History for a new solver process uses its first-sample time
directory. To deliberately start a new normalization, remove the monitor state
from the selected restart time (from every processor folder for a parallel case).

## Comparing with DGFoam

Use the same physical model, boundary conditions and initial state. Plot residuals
against outer iterations, physical/pseudo-time and elapsed wall time. Report the
mesh, DG order/number of unknowns, time schemes, CFL and MPI configuration: one
DG outer step can involve several residual evaluations, whereas this monitor
samples once per outer step.

The normalized residual compares relative decay from each solver's own startup
level. Equal normalized values do not imply equal absolute imbalance or solution
accuracy. Compare the raw norms as well, or use common physical reference scales
for a dimensionless absolute comparison.

Moving-mesh runs retain the original ALE face fluxes and use current cell volumes.
Their reported spatial RHS is the conservative moving-volume imbalance, not a
fixed-mesh steady residual. Compare steady convergence using stationary meshes.
Physically unsteady solutions need not have a spatial residual approaching zero.
The additional operator evaluations, reductions and history output add runtime
cost, which should be considered in timing comparisons.
