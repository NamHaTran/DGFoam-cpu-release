# Solver Structure

`DGCompressibleFoam` is the CPU density-based DG solver for the compressible
Navier–Stokes–Fourier equations. It advances `rho`, `rhoU`, and `E`, where `E`
is total energy per unit volume. Numerical workflow is shared through DGCore;
the application's equation adapter retains the mathematical definitions.

## 1. Source map

```text
applications/solvers/compressible/DGCompressibleFoam/
├── DGCompressibleFoam.C
├── createDGFields.H
├── solveAuxiliaryEqn.H
├── stateResiduals/
│   ├── assembleStageResiduals.H
│   ├── assembleMassEqnResiduals.H
│   ├── assembleMomentumEqnResiduals.H
│   └── assembleEnergyEqnResiduals.H
├── solver/
│   ├── dgCompressibleEquations.H
│   └── dgCompressibleEquations.C
├── derivedFunctionObjects/
├── Make/
├── CMakeLists.txt
├── Allwmake
└── Allwclean

src/DGCore/compressible/solver/
├── dgCompressibleSystem.H/.C
├── dgCompressibleEquationHooks.H
├── dgCompressibleStage.H
├── dgCompressibleStageI.H
├── dgCompressibleRunControl.H/.C
└── dgCompressibleRunControlI.H
```

`advanceStage.H` and `updateBC.H` remain in the application, but the base
executable now calls the shared stage methods. Do not use those retained
includes as the map of its active main loop.

## 2. Ownership and responsibilities

| Component | Responsibility |
|---|---|
| Main and `createDGFields.H` | Own mesh, fields, contexts, thermo and boundary manager with OpenFOAM registry lifetimes |
| `dgCompressibleSystem` | Reference that state; own numerical dictionaries, artificial diffusion, flux/limiter managers, time scheme and gradient projection |
| `dgCompressibleStage` | Synchronize state, prepare/advance stages, reconstruct output means and estimate CFL/LTS increments |
| `dgCompressibleRunControl` | Enter time/stage loops, monitor residuals, stop on convergence, report performance and write output |
| `dgCompressibleEquationHooks` | Default conservative BC and primitive/thermo reconstruction hooks |
| `dgCompressibleEquations` | Implement `updateGradients()` and `assembleResiduals()` using application equation files |

The shared stage uses templates to call the concrete equation adapter. Shared
code neither includes application equation files nor depends on their class.
Public system accessors return references to the existing objects.

## 3. Startup and registration

The main file enables `dgPostProcess.H`, then creates OpenFOAM time, `fvMesh`
and gravity, followed by `dgGeomMesh`. `createDGFields.H` creates the
conservative and primitive fields before constructing thermo, because thermo
looks them up in the object registry.

Host contexts group:

| Context | Core fields |
|---|---|
| Conservative | `rho`, `rhoU`, `E` |
| Conservative gradient | `SRho`, `SRhoU`, `SE` |
| Primitive | `rho`, `U`, `T`, `p` |
| Primitive gradient | `gradU`, `gradT`, `gradP` |
| Thermophysical | Thermo-owned caloric/acoustic/transport fields |

`dgCompressibleSystem` constructs its managers in dependency order. In
particular it registers the conservative context with `dgTimeDiscretization`
before creating and registering the gradient context with `dgMassProjection`.
Additional conservative fields are registered through their contexts.

The main then constructs `stage` and `equations`, estimates the initial time
step with `stage.updateDeltaT(equations)`, and constructs run control.

## 4. Active main loop

The base application's numerical loop is:

```cpp
while (control.loop())
{
    while (control.nextStage())
    {
        stage.prepare(equations);
        equations.updateGradients();
        equations.assembleResiduals();
        if (control.updateResiduals()) break;
        stage.advance(equations);
    }
    control.finishStep(stage, equations);
}
control.finalize();
```

With local time stepping, outer iterations use pseudo-time increments.
`control.updateResiduals()` can terminate before an RK update when the
assembled residual meets the convergence criterion.

## 5. Stage preparation

`stage.prepare(equations)` synchronizes primitive traces, then clears the
per-cell stage residuals and invokes `equations.updateBoundary(cellI)` for all
cells. It finally resets numerical-flux caches.

The default boundary hook updates conservative ghost/middle states through
`dgCompressibleBoundaryManager`, then reconstructs thermo boundary values.
Thus auxiliary gradients and physical fluxes see consistent boundary traces.

Physical boundary behavior is configured in `constant/boundaryConditions`.
Processor exchange is a separate synchronization operation.

## 6. Auxiliary gradients and compact storage

`dgCompressibleEquations::updateGradients()` binds references to the system
and includes `solveAuxiliaryEqn.H`. Its common projection helper is
`src/DGCore/compressible/generalheaders/solveConservativeGradientContext.H`.
For each conservative field C, it assembles

\[
M_K S_{C,K}=-\int_K C\nabla\phi\,dV
+\int_{\partial K}\phi C^*\mathbf n\,dS.
\]

The helper writes auxiliary residuals directly into gradient DoF storage.
`massProjection.solve(cellI, false)` applies the diagonal inverse mass in
place. A separate all-cell interpolation pass follows all-cell projection,
then conservative-gradient synchronization occurs. This keeps neighbour
traces consistent.

`SRho` retains Gauss data. `SRhoU` and `SE` normally retain only DoFs, with
Gauss communication storage on processor-adjacent cells. Consumers request
`gaussField(cellI)` and keep its temporary handle alive while expressions use
it. The projected gradients remain valid until the next auxiliary assembly.

Primitive gradients follow from conservative gradients and thermo chain rules.
For example, `gradU` follows from `SRhoU`, `SRho`, `rho` and `U`; it is not
computed by an OpenFOAM finite-volume gradient of `U_Mean`.

## 7. Physical equations and residual assembly

`assembleResiduals()` includes `stateResiduals/assembleStageResiduals.H`,
which selects physical/artificial diffusion and assembles mass, momentum and
energy contributions. The convention is

\[
\partial_t Q+\nabla\cdot(F_c+F_d)=S,\qquad
M\dot Q=R_{volume}-R_{surface}+R_{source}.
\]

The time scheme applies the inverse mass and RK coefficients later. Assembly
must not advance the conservative unknowns itself.

Edit `assembleMassEqnResiduals.H`, `assembleMomentumEqnResiduals.H`, or
`assembleEnergyEqnResiduals.H` to change physical equations. Generic DG
integration belongs in `src/DGMethod/dgPDETerms/`.

Optional self-diffusion changes the conservative fluxes without adding an RK
unknown. The current energy model omits the entire kinetic self-diffusion
volume source; see [Governing Equations](../theory/governing-equations.md).
`NonSmooth` adds conservative Laplacian diffusion, while `Physical` augments
viscosity/conductivity and applies Ducros filtering. They are different
artificial-diffusion models selected through `constant/dgOptions`.

## 8. Advancing the state

`stage.advance(equations)` preserves this order:

1. Update conservative DoFs for **all** cells with `timeDisc.updateStage()`.
2. Save stage fields for **all** cells with `timeDisc.saveStageFields()`.
3. Apply ordered limiters and synchronize conservative fields.
4. Reconstruct primitive/thermo fields for all cells through equation hooks.
5. Finish primitive synchronization.

Combining the first two passes cell by cell can interpolate faces from an
old neighbour state. Primitive reconstruction must use the limited state.
Only conservative unknowns participate in the explicit time scheme.

## 9. CFL and local time stepping

`stage.updateDeltaT(equations)` runs initially and after completed steps when
adaptive stepping or LTS is enabled. It computes cell candidates from the
current wave speed, characteristic size and `(p+1)^2` scaling, applies active
diffusion restrictions and `maxDeltaT`, then calls `timeDisc.setDeltaT()`.

Physical diffusion needs fresh gradients for its stability estimate. Therefore
`updateGradients()` must also work outside the RK loop, without depending on
an active stage or clearing its time-scheme residuals. Fixed global stepping
retains the `deltaT` configured in `controlDict`.

## 10. Output, convergence and reports

`finishStep()` first calls `stage.prepareOutput(equations)`: synchronize
primitives, refresh physical boundary traces, and synchronize registered mean
adapters. OpenFOAM function objects use names such as `U_Mean` and `p_Mean`.
These are spatial cell averages with physical dimensions.

On convergence, run control writes the evaluated state through `writeAndEnd()`
without another stage update. Otherwise it resets stage bookkeeping, estimates
the next step, ends performance timing and performs normal output unless quiet
performance mode suppresses it. `finalize()` completes the reports.

Residuals are measured from the assembled spatial residual, with independent
component references. They are not solution increments multiplied by deltaT.
See [Solver Settings](../user-guide/solver-settings.md).

## 11. Extending the solver

A new adapter can inherit `dgCompressibleEquationHooks`, supply gradient and
residual assembly, and override `updateBoundary(cellI)`,
`updatePrimitive(cellI)` or `finishPrimitiveUpdate()` for additional physics.
Register additional fields before manager construction. The conservative and
gradient contexts must pair extra fields at matching indices and types.

The existing CPU scalar example retains its include-based stage loop and
explicit scalar reconstruction. Use its additional-field setup as an example,
while choosing deliberately whether a new application uses the shared wrapper.
See [Add a New Solver](add-new-solver.md).

## 12. Build sources and reading order

The application's `Make/files` compiles its main and adapter plus
`dgCompressibleSystem.C` and `dgCompressibleRunControl.C` from DGCore. Stage
implementations are templates in headers. The local `Allwmake` builds derived
function objects before the executable.

Read the main, application adapter, shared system/stage/run-control files,
then the auxiliary and residual definitions. For the GPU equivalent, see
[Understanding gDGCompressibleFoam](../developer-guide-gpu/gDGCompressibleFoam-explanation.md).
