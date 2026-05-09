# Solver Structure

This page explains the structure of the main DGFoam solver executable and how it connects the DG mesh, DG fields, thermodynamics, numerical fluxes, residual assembly, and explicit time integration.

The current main solver is:

```text
applications/solvers/compressible/DGCompressibleFoam
```

`DGCompressibleFoam` is a density-based DG solver for the compressible Navier--Stokes--Fourier equations. The solved conservative variables are:

```text
rho    density
rhoU   momentum
E      total energy per unit volume
```

Primitive fields such as `U`, `p`, and `T` are reconstructed from the conservative fields and are mainly used for flux calculation, thermodynamic closure, boundary conditions, and output.

---

## 1. Directory layout

The solver directory has the following important structure:

```text
applications/solvers/compressible/DGCompressibleFoam/
├── DGCompressibleFoam.C
├── Make/
│   ├── files
│   └── options
├── createDGMesh.H
├── createDGFields.H
├── createConservativeFields.H
├── createPrimaryFields.H
├── readSolverSettings.H
├── calculateDeltaT.H
├── prepareStageFields.H
├── solveAuxiliaryEqn.H
├── advanceStage.H
├── synchConservative.H
├── synchPrimary.H
├── updateBC.H
├── resetState.H
├── dgPostProcess.H
├── derivedFunctionObjects/
├── stateResiduals/
│   ├── assembleStageResiduals.H
│   ├── assembleMassEqnResiduals.H
│   ├── assembleMomentumEqnResiduals.H
│   └── assembleEnergyEqnResiduals.H
└── testOperators/
```

The solver follows the common OpenFOAM style where the main `.C` file is kept short and the solver steps are split into include files.

This is useful for development because each include file corresponds to one stage of the algorithm:

| File | Main purpose |
|---|---|
| `DGCompressibleFoam.C` | Main program and time loop |
| `createDGMesh.H` | Build the DG geometry layer from `fvMesh` |
| `createDGFields.H` | Create conservative, primitive, gradient, thermo, and boundary objects |
| `readSolverSettings.H` | Read DG numerical settings and construct runtime-selected managers |
| `calculateDeltaT.H` | Estimate stable explicit time step |
| `prepareStageFields.H` | Prepare field states before each explicit stage |
| `solveAuxiliaryEqn.H` | Solve/project LDG auxiliary gradient equations |
| `stateResiduals/assembleStageResiduals.H` | Assemble mass, momentum, and energy residuals |
| `advanceStage.H` | Apply explicit RK/Euler stage update |
| `synchConservative.H` | Synchronize conservative fields across processor boundaries |
| `synchPrimary.H` | Synchronize primitive fields across processor boundaries |
| `updateBC.H` | Update physical boundary ghost states |
| `resetState.H` | Clear cached flux states before new residual assembly |
| `dgPostProcess.H` | Enable post-processing mode |

---

## 2. Build target

The solver is compiled as an executable into `$(DG_APPBIN)`.

```make
DGCompressibleFoam.C

EXE = $(DG_APPBIN)/DGCompressibleFoam
```

The solver links against the DGFoam libraries:

```make
-lDGMesh
-lDGCoreFields
-lDGMethod
-lDGFluidThermophysicalModels
```

It also links OpenFOAM libraries such as:

```make
-lfiniteVolume
-lmeshTools
```

So the solver itself should normally contain only high-level algorithm logic. Most reusable implementation should stay inside `src/` libraries.

When adding a new numerical method, do not directly hard-code it inside `DGCompressibleFoam.C` unless it is solver-specific. Prefer adding it to the proper library:

```text
src/DGMethod
src/DGCoreFields
src/thermophysicalModels
src/mesh
```

Then include and link it through `Make/options`.

---

## 3. Main solver flow

The main file `DGCompressibleFoam.C` follows this high-level flow:

```text
main()
|
|-- setRootCase
|-- createTime
|-- createMesh
|-- readGravitationalAcceleration
|
|-- createDGMesh
|-- createDGFields
|-- readSolverSettings
|-- calculateDeltaT
|
|-- while runTime.run()
|   |
|   |-- ++runTime
|   |
|   |-- while timeDiscretization.loop()
|   |   |
|   |   |-- prepareStageFields
|   |   |-- solveAuxiliaryEqn
|   |   |-- assembleStageResiduals
|   |   |-- advanceStage
|   |   |-- writeResiduals
|   |
|   |-- timeDiscretization.reset()
|   |-- calculateDeltaT
|   |-- runTime.write()
|   |-- printExecutionTime
|
|-- End
```

A useful mental model is:

```text
OpenFOAM database
    ↓
fvMesh
    ↓
dgGeomMesh
    ↓
dgField objects
    ↓
thermo + boundary + flux managers
    ↓
explicit stage loop
    ↓
residual assembly
    ↓
time update of conservative fields
```

---

## 4. OpenFOAM setup stage

The first part of the solver is still standard OpenFOAM infrastructure:

```cpp
#include "setRootCase.H"
#include "createTime.H"
#include "createMesh.H"
#include "readGravitationalAcceleration.H"
```

These files create:

| Object | Meaning |
|---|---|
| `runTime` | OpenFOAM time database from `system/controlDict` |
| `mesh` | Standard `fvMesh` read from `constant/polyMesh` |
| `g` | Gravitational acceleration field |

DGFoam does not replace OpenFOAM's mesh database. Instead, it builds a DG layer on top of the existing `fvMesh`.

---

## 5. DG mesh creation

The DG mesh is created by:

```cpp
#include "createDGMesh.H"
```

Inside this file:

```cpp
dgGeomMesh dgMesh(mesh);
```

`dgGeomMesh` is the bridge between OpenFOAM's `fvMesh` and the DG operators. It adds the data that a DG method needs but a normal FVM mesh does not store directly:

- DG cells
- DG faces
- reference-cell data
- basis values
- basis derivatives
- volume Gauss points
- face Gauss points
- Jacobians
- owner/neighbour face mapping
- cell-face connectivity
- polynomial order information

The solver should use `dgMesh` whenever it needs DG-specific geometry.

Typical examples:

```cpp
const dgBasisField& basisField = dgMesh.basisField(cellI);
```

or:

```cpp
dgMesh.pOrder()
```

Do not manually reconstruct DG geometry inside the solver. If a geometry-related quantity is missing, it should usually be added to the mesh layer, not assembled ad hoc inside the solver.

---

## 6. Field creation

The solver creates fields through:

```cpp
#include "createDGFields.H"
```

This file includes two field creation stages:

```cpp
#include "createConservativeFields.H"
#include "createPrimaryFields.H"
```

Then it creates the thermodynamic model and the boundary manager.

---

## 7. Conservative fields

The conservative fields are created in `createConservativeFields.H`.

```cpp
dgField rho;
dgField rhoU;
dgField E;
```

These are the real unknowns advanced by the time discretization.

| Field | Meaning | I/O |
|---|---|---|
| `rho` | Density | read/write |
| `rhoU` | Momentum | read/write |
| `E` | Total energy per unit volume | read/write |

They are created with `MUST_READ`, so the case must provide initial fields in the time directory.

The auxiliary conservative gradient fields are also created here:

```cpp
dgField SRho;
dgField SRhoU;
dgField SE;
```

These represent:

```text
SRho   = grad(rho)
SRhoU  = grad(rhoU)
SE     = grad(E)
```

They are used by the LDG/mass-projection step before the diffusive residual is assembled.

They are not directly time-advanced fields.

---

## 8. Primitive and gradient fields

Primitive fields are created in `createPrimaryFields.H`:

```cpp
dgField p;
dgField T;
dgField U;
```

These fields are reconstructed from the conservative variables.

| Field | Meaning | Main owner of values |
|---|---|---|
| `U` | Velocity | solver stage update |
| `p` | Pressure | thermo model |
| `T` | Temperature | thermo model |

Gradient fields are also created:

```cpp
dgField gradU;
dgField gradP;
dgField gradT;
```

These are derived fields. They are not independent solution variables.

A common source of bugs is modifying `rho`, `rhoU`, or `E` without refreshing `U`, `p`, `T`, and thermo properties afterwards.

After every conservative update, the solver must rebuild the primitive layer.

---

## 9. Thermodynamic model

After fields are created, the solver reads:

```text
constant/thermophysicalProperties
```

Then it constructs:

```cpp
autoPtr thermo = dgThermoConservative::New
(
    dgThermoTypeName,
    thermoDict,
    dgMesh
);
```

The thermo model connects conservative variables to primitive and material properties.

Typical thermo-owned or thermo-updated quantities include:

```text
p
T
he
a
gamma
mu
kappa
```

For the solver structure, the important rule is:

```text
rho, rhoU, E are authoritative.
Primitive and thermo fields must be reconstructed from them.
```

So the conservative fields are the source of truth. The primitive fields are derived state.

---

## 10. Boundary manager

The physical compressible boundary manager is created in `createDGFields.H`:

```cpp
autoPtr compressibleBC
(
    new dgCompressibleBoundaryManager
    (
        boundaryConditionsIO,
        thermo(),
        dgMesh
    )
);
```

It reads:

```text
constant/boundaryConditions
```

The boundary manager updates ghost states at boundary face Gauss points.

In this solver design, physical boundary conditions are not written directly inside each residual equation. Instead, the solver updates boundary states before flux assembly, then flux solvers can treat face data consistently.

This separation is important:

```text
boundaryConditions file
    ↓
dgCompressibleBoundaryManager
    ↓
face Gauss ghost states
    ↓
convective/diffusive flux assembly
```

When debugging boundary-related errors, check this order first:

1. Is `boundaryConditions` read correctly?
2. Does `updateBC.H` call the correct boundary manager logic?
3. Are conservative ghost states updated?
4. Are primitive ghost states reconstructed after conservative BC update?
5. Does the flux solver use the corrected face states?

---

## 11. Solver settings and runtime managers

The solver reads DG-specific numerical settings from:

```text
system/dgSchemes
```

This happens in:

```cpp
#include "readSolverSettings.H"
```

The following runtime managers are created:

```cpp
dgArtificialDiffusionNonSmooth artificialDiffusionNonSmooth;
dgFluxSolverManager fluxSolverManager;
dgLimiterManager limiterManager;
dgTimeDiscretization timeDiscretization;
dgMassProjection massProjection;
```

Their roles are:

| Object | Role |
|---|---|
| `dgArtificialDiffusionNonSmooth` | Computes artificial viscosity field `muAV` for non-smooth regions |
| `dgFluxSolverManager` | Selects numerical fluxes for equation terms |
| `dgLimiterManager` | Applies limiters after explicit stage updates |
| `dgTimeDiscretization` | Controls explicit stage loop and updates conservative fields |
| `dgMassProjection` | Projects auxiliary gradient fields for LDG/diffusive terms |

The conservative fields are registered into the time discretization object:

```cpp
timeDiscretization.registerField(rho);
timeDiscretization.registerField(rhoU);
timeDiscretization.registerField(E);
```

Only these fields are registered because only they are time-advanced.

The auxiliary gradient fields are registered into the mass projection object:

```cpp
massProjection.registerField(SRho);
massProjection.registerField(SRhoU);
massProjection.registerField(SE);
```

They are solved/projected each stage, but they are not advanced by the time integrator.

---

## 12. Time-step calculation

The solver calls:

```cpp
#include "calculateDeltaT.H"
```

before the time loop and again at the end of each physical time step.

The purpose is to estimate a stable explicit time step from the current DG state.

For explicit DG schemes, this step is important because stability depends on:

- local wave speed
- velocity magnitude
- cell size
- polynomial order
- viscous/diffusive contribution
- selected CFL-like coefficient

The actual formula should stay inside the time-step calculation logic or the DG method layer, not inside the main solver body.

---

## 13. Outer time loop

The main physical time loop is:

```cpp
while (runTime.run())
{
    ++runTime;

    while (timeDiscretization.loop())
    {
        ...
    }

    timeDiscretization.reset();
    #include "calculateDeltaT.H"
    runTime.write();
    runTime.printExecutionTime(Info);
}
```

Each outer loop is one physical time step.

The solver increments `runTime`, executes all explicit stages for that time step, resets stage bookkeeping, computes the next time step, and writes output when required by `controlDict`.

---

## 14. Inner explicit stage loop

The inner loop is controlled by:

```cpp
while (timeDiscretization.loop())
```

This loop supports different explicit schemes such as Euler or Runge--Kutta-type methods.

The solver body does not need to know the exact number of stages. That information is handled by `dgTimeDiscretization`.

Each stage follows this order:

```text
prepareStageFields
solveAuxiliaryEqn
assembleStageResiduals
advanceStage
writeResiduals
```

This order should not be changed casually.

---

## 15. Stage preparation

Stage preparation is handled by:

```cpp
#include "prepareStageFields.H"
```

The purpose is to make the current stage state consistent before residual assembly.

The file does three important things:

1. Synchronize primitive fields on processor boundaries.
2. Clear residual buffers for each cell.
3. Update physical boundary conditions.
4. Reset cached flux states.

Conceptually:

```text
current stage conservative state
    ↓
synchronize primitive fields
    ↓
clear old residuals
    ↓
update boundary ghost states
    ↓
clear flux caches
    ↓
ready for new residual assembly
```

This is necessary because residuals are recomputed from scratch at every explicit stage.

---

## 16. Auxiliary equation solve

The solver calls:

```cpp
#include "solveAuxiliaryEqn.H"
```

This step projects conservative gradients:

```text
SRho  = grad(rho)
SRhoU = grad(rhoU)
SE    = grad(E)
```

These projected gradients are later used to reconstruct primitive gradients and diffusive fluxes.

For Navier--Stokes--Fourier, diffusive terms require gradients such as:

```text
grad(U)
grad(T)
grad(p)
```

The solver stores conservative gradients first, then derives primitive/thermo gradients from them.

This design keeps the conservative formulation central while still allowing viscous stress and heat conduction to be computed in primitive variables.

---

## 17. Residual assembly

Residual assembly is handled by:

```cpp
#include "stateResiduals/assembleStageResiduals.H"
```

This file loops over all cells:

```cpp
forAll(mesh.cells(), cellI)
{
    const dgBasisField& basisField = dgMesh.basisField(cellI);

    GaussField& UG = U.gaussFields()[cellI];
    GaussField& TG = T.gaussFields()[cellI];
    GaussField& pG = p.gaussFields()[cellI];
    ...

    #include "stateResiduals/assembleMassEqnResiduals.H"
    #include "stateResiduals/assembleMomentumEqnResiduals.H"
    #include "stateResiduals/assembleEnergyEqnResiduals.H"
}
```

The residual for each equation is split into separate include files:

| File | Equation |
|---|---|
| `assembleMassEqnResiduals.H` | Continuity equation |
| `assembleMomentumEqnResiduals.H` | Momentum equation |
| `assembleEnergyEqnResiduals.H` | Total energy equation |

This split is useful because the full compressible residual is large. Keeping mass, momentum, and energy separated makes the solver easier to debug.

---

## 18. Cell-local GaussField access pattern

Inside residual assembly, the solver usually extracts cell-local Gauss fields first:

```cpp
GaussField& rhoG = rho.gaussFields()[cellI];
GaussField& rhoUG = rhoU.gaussFields()[cellI];
GaussField& EG = E.gaussFields()[cellI];
```

Then it extracts primitive and gradient fields:

```cpp
GaussField& UG = U.gaussFields()[cellI];
GaussField& pG = p.gaussFields()[cellI];
GaussField& TG = T.gaussFields()[cellI];

GaussField& gradUG = gradU.gaussFields()[cellI];
GaussField& gradPG = gradP.gaussFields()[cellI];
GaussField& gradTG = gradT.gaussFields()[cellI];
```

This pattern is important for performance and readability.

Instead of repeatedly writing:

```cpp
rho.gaussFields()[cellI]
```

many times, the code creates a short local reference.

Because these are references, modifications directly affect the original field data.

Be careful with this distinction:

```cpp
GaussField& rhoG = rho.gaussFields()[cellI];   // reference, modifies original
GaussField  rhoG = rho.gaussFields()[cellI];   // copy, does not modify original
```

For solver development, this is one of the most important C++ details to avoid hidden bugs.

---

## 19. Self-diffusion and artificial diffusion flags

At the beginning of residual assembly, the solver checks optional models:

```cpp
const bool selfDiffusion = thermo->selfDiffusion();
const scalar selfDiffCoeffScale = thermo->selfDiffCoeffScale();
const bool artificialDiffusion = artificialDiffusionNonSmooth.enabled();
```

If artificial diffusion is enabled, the solver updates `muAV`:

```cpp
const dgField& muAV = artificialDiffusion
    ? artificialDiffusionNonSmooth.updateMuAV()
    : artificialDiffusionNonSmooth.muAV();
```

If self-diffusion is enabled, the mass-diffusion flux is computed once per cell and reused by the mass, momentum, and energy equations.

This is a good pattern:

```text
compute shared physical flux once
    ↓
correct boundary contribution
    ↓
reuse in related residual equations
```

It avoids repeating the same expression in multiple equation files.

---

## 20. Advancing one explicit stage

After residuals are assembled, the solver calls:

```cpp
#include "advanceStage.H"
```

The core stage update is:

```cpp
forAll(mesh.cells(), cellI)
{
    timeDiscretization.updateStage(cellI);
}
```

`dgTimeDiscretization` applies the selected explicit scheme to the registered conservative fields:

```text
rho
rhoU
E
```

After the conservative state is updated, the limiter is applied:

```cpp
limiterManager.correct();
```

Then conservative fields are synchronized:

```cpp
#include "synchConservative.H"
```

Finally, primitive fields and thermo properties are reconstructed.

For velocity:

```cpp
U = rhoU / rho
```

For thermo quantities:

```cpp
thermo->update(cellI);
```

After all cells are updated:

```cpp
thermo->synch();
```

This order is important:

```text
update conservative fields
    ↓
limit conservative fields
    ↓
synchronize conservative fields
    ↓
recompute U
    ↓
recompute thermo fields
    ↓
synchronize thermo-owned fields
```

Do not update primitive fields before the limiter, because the limiter can change the conservative state.

---

## 21. Output and restart behavior

The conservative fields are created with `AUTO_WRITE`:

```text
rho
rhoU
E
```

Primitive fields are also written:

```text
p
T
U
```

The auxiliary and gradient fields are usually created with `NO_WRITE`:

```text
SRho
SRhoU
SE
gradU
gradP
gradT
```

This means restart is based mainly on conservative fields.

For a clean restart, make sure the written time directory contains valid:

```text
rho
rhoU
E
```

Then the primitive fields can be reconstructed again from the conservative fields and thermo model.

---

## 22. How to add a new compressible solver

A recommended workflow is:

1. Copy the existing solver directory.
2. Rename the executable in `Make/files`.
3. Keep the standard setup files unchanged at first.
4. Modify residual assembly only after the copied solver runs.
5. Move reusable code into `src/` once the new logic stabilizes.

Example:

```text
applications/solvers/compressible/MyDGSolver
```

Edit `Make/files`:

```make
MyDGSolver.C

EXE = $(DG_APPBIN)/MyDGSolver
```

Edit the main `.C` file name accordingly.

Do not start by rewriting the full time loop. First keep the same loop and only change the equation-specific residual terms.

---

## 23. How to add a new equation term

For a new source, flux, or correction term, choose the correct location:

| New feature | Recommended location |
|---|---|
| Equation-specific source term | `stateResiduals/assemble...Residuals.H` or `src/DGMethod/dgSourceTerm` |
| New numerical flux | `src/DGMethod/dgFluxSolvers` |
| New diffusive operator | `src/DGMethod/dgDiffusiveTerm` |
| New thermodynamic property | `src/thermophysicalModels` |
| New field algebra operation | `src/DGCoreFields` or `src/math` |
| New boundary condition | `src/DGMethod/dgBoundaryFields` |
| New limiter | `src/DGMethod/dgLimiters` |

The solver should assemble the equation, but the reusable numerical method should live in the library layer.

A good rule is:

```text
If another solver can reuse it, do not keep it only inside DGCompressibleFoam.
```

---

## 24. How to debug the solver flow

When a case fails, debug in this order:

### 24.1 Check field initialization

Make sure the required conservative fields exist:

```text
0/rho
0/rhoU
0/E
```

If the solver fails before entering the time loop, the problem is often in:

```text
createConservativeFields.H
createPrimaryFields.H
thermophysicalProperties
boundaryConditions
```

### 24.2 Check DG mesh construction

If the error appears during `createDGMesh.H`, inspect:

```text
dgGeomMesh
dgGeomCell
dgGeomFace
reference cell/face data
face orientation
pOrder
```

Typical symptoms:

- wrong Gauss point locations
- negative or inconsistent Jacobian
- face owner/neighbour mismatch
- wrong face position mapping

### 24.3 Check boundary update

If the solution becomes unstable near boundaries, inspect:

```text
prepareStageFields.H
updateBC.H
dgCompressibleBoundaryManager
boundaryConditions
```

Check whether conservative and primitive boundary states are consistent.

### 24.4 Check auxiliary gradient solve

If viscous terms are wrong but inviscid terms look reasonable, inspect:

```text
solveAuxiliaryEqn.H
dgMassProjection
SRho, SRhoU, SE
gradU, gradP, gradT
```

### 24.5 Check residual assembly

If instability starts inside the domain, inspect:

```text
stateResiduals/assembleStageResiduals.H
assembleMassEqnResiduals.H
assembleMomentumEqnResiduals.H
assembleEnergyEqnResiduals.H
```

Print cell-local values at one selected cell first. Avoid printing all cells.

### 24.6 Check stage update

If residuals look correct but fields become wrong after update, inspect:

```text
advanceStage.H
dgTimeDiscretization
limiterManager.correct()
synchConservative.H
thermo->update(cellI)
```

A common issue is using stale primitive fields after the conservative state has changed.

---

## 25. Developer checklist before modifying the solver

Before changing `DGCompressibleFoam`, check these questions:

1. Am I changing physics, numerics, field storage, or mesh geometry?
2. Should this change live in the solver or in a reusable `src/` library?
3. Does the change modify conservative fields?
4. If yes, where are primitive and thermo fields reconstructed?
5. Does the change require new boundary behavior?
6. Does the change need processor synchronization?
7. Does the change affect residuals before or after limiters?
8. Does the change need a new entry in `dgSchemes`, `dgOptions`, or `thermophysicalProperties`?
9. Does the change affect restart files?
10. Can the change be tested on a 1-cell or very small mesh first?

---

## 26. Important ordering rules

These rules are easy to break during development.

### Rule 1: Conservative fields are the solved state

```text
rho, rhoU, E
```

are the authoritative solution variables.

### Rule 2: Primitive fields must be refreshed after conservative updates

After changing conservative fields, update:

```text
U, p, T, thermo properties
```

### Rule 3: Boundary states must be updated before residual assembly

Fluxes require valid left/right states at face Gauss points.

### Rule 4: Residuals are recomputed every explicit stage

Do not accidentally reuse residuals from a previous stage.

### Rule 5: Limiters act before primitive reconstruction

The limiter modifies conservative fields, so primitive fields must be computed after limiting.

### Rule 6: Parallel synchronization must follow ownership of data

Synchronize conservative fields after conservative updates. Synchronize primitive or thermo fields after reconstruction.

---

## 27. Suggested reading order for new developers

For someone modifying the solver for the first time, the recommended order is:

1. `DGCompressibleFoam.C`
2. `createDGMesh.H`
3. `createConservativeFields.H`
4. `createPrimaryFields.H`
5. `createDGFields.H`
6. `readSolverSettings.H`
7. `prepareStageFields.H`
8. `solveAuxiliaryEqn.H`
9. `stateResiduals/assembleStageResiduals.H`
10. `stateResiduals/assembleMassEqnResiduals.H`
11. `stateResiduals/assembleMomentumEqnResiduals.H`
12. `stateResiduals/assembleEnergyEqnResiduals.H`
13. `advanceStage.H`
14. `dgTimeDiscretization` in `src/DGMethod`
15. `dgFluxSolverManager` and flux solvers in `src/DGMethod`
16. `dgThermoConservative` in `src/thermophysicalModels`

This order follows the runtime execution path and is usually easier than reading the libraries first.

---

## 28. Summary

`DGCompressibleFoam` is intentionally structured as a high-level driver. It does not directly own most low-level algorithms. Instead, it coordinates the main objects:

```text
dgGeomMesh
    provides DG geometry

dgField
    stores conservative, primitive, and derived DG fields

dgThermoConservative
    reconstructs primitive and thermo properties from conservative fields

dgCompressibleBoundaryManager
    updates boundary ghost states

dgFluxSolverManager
    selects numerical fluxes

dgMassProjection
    projects auxiliary gradients

dgTimeDiscretization
    controls explicit stages and updates conservative fields

dgLimiterManager
    stabilizes updated conservative fields
```

The most important development principle is:

```text
Keep the solver as the readable algorithm driver.
Keep reusable numerical methods inside src/ libraries.
```

This makes the code easier to maintain, easier to document, and easier to refactor later for GPU-oriented backends.
