# Add a New Solver

Choose the existing application closest to the new equation system. The base
NSF solvers use shared workflow classes; the passive-scalar examples retain an
include-based loop with explicit additional-field reconstruction.

## 1. Starting points

| Starting application | Use |
|---|---|
| `DGCompressibleFoam` | CPU NSF equations with shared system/stage/run control |
| `gDGCompressibleFoam` | GPU NSF equations with shared device ownership/stage/run control |
| `DGCompressibleScalarTransportFoam` | CPU example adding a conservative scalar |
| `gDGCompressibleScalarTransportFoam` | GPU example adding a conservative scalar |

All are under `applications/solvers/compressible/`. Copy into a sibling
application directory and rename the executable/main file and build target.
Keep mathematical equations in the new application and reuse shared DGCore
workflow where its state hooks fit the new system.

## 2. CPU application layout

A base CPU derivative needs its main, `createDGFields.H`, an equation adapter,
auxiliary/residual definitions, `Make/files`, `Make/options`, and local build
and cleanup scripts. Keep derived function objects only when the new solver
uses them.

The current base adapter is
`DGCompressibleFoam/solver/dgCompressibleEquations.H/.C`. It inherits
`dgCompressibleEquationHooks` and supplies:

```cpp
void updateGradients();
void assembleResiduals();
```

A new adapter can override `updateBoundary(cellI)`,
`updatePrimitive(cellI)`, and `finishPrimitiveUpdate()` to reconstruct its
additional physical variables. Shared stage templates resolve these calls on
the concrete adapter without introducing virtual calls in cell loops.

## 3. CPU construction and loop

Create mesh/time, fields, contexts, thermo, BCs and gravity before constructing
the shared system:

```cpp
dgCompressibleSystem system
(
    runTime, mesh, dgMesh, stateFields, thermo(), compressibleBC(), g
);
dgCompressibleStage stage(system);
MyEquations equations(system);
stage.updateDeltaT(equations);
dgCompressibleRunControl control(system, "MyDGFoam");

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

This is the numerical part of a main program; retain the base application's
OpenFOAM setup, DG post-processing and field/model construction around it.
See [Solver Structure](solver-structure.md) for ownership and stage ordering.

## 4. Registering a new CPU unknown

For a passive scalar, distinguish four quantities:

| Quantity | Example | Role |
|---|---|---|
| Conservative unknown | `rhos = rho*s` | Own DoFs, read/write initial state, register with time scheme |
| Conservative gradient | `SRhos` | Own projected gradient DoFs, register for mass projection |
| Primitive variable | `s` | Reconstruct from `rhos/rho` |
| Primitive gradient | `gradS` | Reconstruct from `(SRhos - s*SRho)/rho` |

Use the existing scalar application's `createScalarFields.H` as the concrete
registration example. Add extra conservative/gradient fields at matching
context indices before constructing the system or interfaces. A conservative
scalar pairs with a vector gradient; a conservative vector pairs with a tensor
gradient. Registering a field enables common infrastructure; it does not define
its flux, source or primitive closure.

Give persistent mean adapters physical dimensions where appropriate.
The dimension metadata describes OpenFOAM means; it does not change DG
arithmetic or relabel modal backing fields.

## 5. Residuals, gradients and state reconstruction

Use the convention

\[
\partial_t Q+\nabla\cdot(F_c+F_d)=S,\qquad M\dot Q=R.
\]

A passive scalar has `Fc = rhos*U` and `Fd = -rho*Ds*gradS` in this convention.
Accumulate all terms into the residual of the registered conservative field.
Assembly and time advancement are separate operations.

The CPU gradient context helper projects registered core/additional fields.
It assembles into gradient DoFs and applies the diagonal mass inverse in place,
then performs interpolation after every cell is projected. `SRhoU` and `SE`
may have optional persistent Gauss storage; consumers must use
`gaussField(cellI)` and retain the temporary while expressions reference it.

Reconstruct extra primitive fields after the limiter has updated the
conservative state. Extend boundary hooks and synchronization for those fields
as well. The default thermo hooks only reconstruct the core NSF state.

Gradient assembly can also run before the first stage when Physical diffusion
needs gradients for CFL. It must not depend on an active RK residual slot.
A new diffusive equation needs its stability restriction checked explicitly;
field registration alone does not add that restriction.

## 6. CPU build registration

For a sibling application using the shared CPU workflow, adapt `Make/files`:

```make
MyDGFoam.C
../../../../src/DGCore/compressible/solver/dgCompressibleSystem.C
../../../../src/DGCore/compressible/solver/dgCompressibleRunControl.C
solver/MyEquations.C

EXE = $(DG_APPBIN)/MyDGFoam
```

Retain the base `Make/options` include/link dependencies, including the shared
solver include directory, and update application-specific dependencies.
The relative shared-source paths above assume the same directory depth as the
existing compressible applications.

Add the local build/clean scripts to
`applications/solvers/compressible/Allwmake` and `Allwclean` respectively.
`applications/Allwmake` already delegates through `solvers/Allwmake` to that
compressible dispatcher. Root builds enter through `AllwmakeCPU` or
`AllmakeAll cpu`.

## 7. GPU application structure

Use `gDGCompressibleFoam` for a new adapter-based solver. The shared classes in
`gSrc/DGCore/compressible/solver/` own interfaces, uploaded field packs, stage
control and output policy. The application adapter owns selected PDE-term
contexts and invokes its `.cu` mathematical kernels.

Create and register host fields before `gpuCompressibleInterface` enumerates
and uploads them. Obtain device views only after interface allocations exist.
Keep every owning interface alive while any view, kernel or GPU time driver
uses its storage.

The main stage order is:

```cpp
const auto gpuStage = gpuTimeDisc.beginStage(stageI);
gpu.updateBoundary();
equations.updateGradients();
equations.assembleResiduals(gpuStage);
if (control.updateResiduals()) break;
stage.advance(stageI);
gpu.updateThermo();
```

An extended solver must additionally interpolate/reconstruct its own variables
after advancement and before their next consumers. `gpu.updateThermo()` only
handles the core thermophysical state. The existing GPU scalar example shows
these extra passes in its explicit include-based loop; adopting the shared
wrapper requires retaining those operations deliberately.

## 8. GPU equation work and compact gradients

Use the term factory/`gpuPdeTermContext` to select numerical fluxes and own
reusable face workspaces. Integrate into `gpuStage.residual("fieldName")`.
Let the time driver manage stage residual slots and history.

The base NSF auxiliary launcher reuses `SRho`, `SRhoU`, and `SE` DoFs as
assembly buffers and applies inverse mass in place. It retains only `SRho`
Gauss storage; thermo interpolates the other conservative gradients directly
from DoFs. The current scalar extension separately allocates `SRhosRes` and
projects/interpolates `SRhos` for its scalar closure.

For extension details, see
[the GPU scalar guide](../developer-guide-gpu/gDGCompressibleScalarTransportFoam-explanation.md)
and [self-diffusion](../developer-guide-gpu/adding-self-diffusion.md).

## 9. GPU build registration

Copy the base application's `CMakeLists.txt`, rename the target, and list the
new main, adapter and equation sources. Retain shared GPU solver `.C` sources
when using that wrapper. Add the application subdirectory to
`applications/solvers/compressible/CMakeLists.txt`.

Build CPU prerequisites first, then select the GPU target with
`GPU_TARGETS=MyGpuDGFoam ./AllmakeGPU`. Perform GPU compilation outside the
sandbox under the project rules. Adding a CUDA source to a model manifest does
not automatically add it to CMake.

## 10. Case configuration and verification

Provide the new conservative initial fields, numerical flux choices, material
coefficients and additional boundary entries. For the scalar example, inspect
`constant/scalarTransportProperties` and boundary entries using the registered
name, such as `rhosValue` where supported by the selected BC.

Before a numerical run, check field/context pairing, component counts, source
registration and device-view lifetime. During validation, use a simple case
with known behavior: constant scalar preservation, prescribed advection, or
diffusion with a known solution. Compare CPU/GPU conservative modes when both
implementations exist, and verify restart/output of the additional fields.

Build and run only when requested by the user or the development workflow;
editing a solver does not itself authorize compilation under project rules.
