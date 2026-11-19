# DG method modules

This page explains the source modules that implement the numerical method layer of DGFoam.
It is written for developers who want to modify the solver, add a numerical flux, add a limiter, or change the time integration logic.

The main source directory is:

```text
src/DGMethod
```

The library target is:

```text
$(DG_LIBBIN)/libDGMethod
```

In the current structure, `libDGMethod` contains boundary-condition classes, flux solvers, artificial diffusion, limiters, time schemes, mass projection, and the main DG PDE-term interfaces.

---

## 1. Position of `DGMethod` in the solver architecture

`DGMethod` is the numerical-method layer between the field storage layer and the solver application.

A simplified view is:

```text
DGCompressibleFoam
        |
        v
DGCoreFields
        |
        |  stores DoF, cell Gauss values, face Gauss values
        v
DGMethod
        |
        |  computes fluxes, sources, residuals, limiters, time update
        v
thermophysicalModels / mesh / math
```

The solver should not directly implement every numerical detail. Instead, the solver should create fields, call the method modules, and let each module handle one part of the discretization.

Typical responsibilities are:

| Layer | Responsibility |
|---|---|
| `mesh` | Geometry, cells, faces, Gauss points, Jacobians |
| `DGCoreFields` | DoF fields, cell Gauss fields, face Gauss fields, boundary Gauss fields |
| `math` | Basis functions, tensor/scalar operations, helper math functions |
| `DGMethod` | PDE terms, numerical fluxes, residual assembly, limiters, artificial diffusion, time schemes |
| `DGCore/compressible/solver` | Shared base solver system, stage/CFL and run control |
| solver application | Field initialization, equation adapter, physical flux/source definitions |

---

The base CPU/GPU solver loops are orchestrated by shared classes in
`src/DGCore/compressible/solver/` and `gSrc/DGCore/compressible/solver/`.
Application adapters supply gradients and physical residual assembly. This
keeps numerical managers reusable without moving PDE definitions into DGCore.
See [Solver Structure](solver-structure.md).

Auxiliary projection now reuses conservative-gradient DoFs as residual storage
and applies diagonal inverse mass in place. Basis-gradient contractions use
shared reference derivatives and compact Jacobian transforms. These storage
choices preserve the LDG weak form described below.

## 2. Directory map

Current `src/DGMethod` contains these main modules:

```text
src/DGMethod
├── Make
├── artificialDiffusion
│   ├── dgArtificialDiffusionNonSmooth
│   └── dgArtificialDiffusionPhysical
├── dgBoundaryFields
│   ├── dgGeneralBoundaryFields
│   └── dgCompressibleBoundaryFields
├── dgFluxSolvers
│   ├── dgFluxSolver
│   ├── convectiveFluxSolver
│   └── diffusiveFluxSolver
├── dgLimiters
│   ├── dgLimiter
│   ├── dgLimiterManager
│   ├── basic
│   └── troubleCellDetectors
├── dgMassProjection
│   └── dgMassProjection
├── dgPDETerms
│   ├── auxEqnResidual
│   ├── dgPDETerm
│   ├── dgConvectiveTerm
│   ├── dgDiffusiveTerm
│   ├── dgGradProjectionTerm
│   ├── dgResidual
│   └── dgSourceTerm
└── dgTimeDiscretization
    ├── PIDReport
    ├── dgResidualMonitor
    ├── dgTimeDiscretization
    ├── dgTimeScheme
    └── dgTimeSchemes
```

The most important developer entry points are:

| Task | Start from |
|---|---|
| Understand residual assembly | `dgPDETerms/dgResidual` |
| Add a convective numerical flux | `dgFluxSolvers/convectiveFluxSolver` |
| Add a diffusive numerical flux | `dgFluxSolvers/diffusiveFluxSolver` |
| Add a source contribution | `dgPDETerms/dgSourceTerm` |
| Add a limiter | `dgLimiters` |
| Add a time scheme | `dgTimeDiscretization/dgTimeSchemes` |
| Add a compressible boundary condition | `dgBoundaryFields/dgCompressibleBoundaryFields` |

---

## 3. `dgPDETerms`: common PDE-term abstraction

Directory:

```text
src/DGMethod/dgPDETerms
```

This module defines how a mathematical term in a PDE is represented before residual integration.

For example, in a conservation law:

\[
\frac{\partial U}{\partial t}
+ \nabla \cdot F_c(U)
- \nabla \cdot F_v(U, \nabla U)
= S
\]

DGFoam separates the terms into:

| Mathematical term | DGFoam module |
|---|---|
| Convective flux `F_c` | `dgConvectiveTerm` |
| Diffusive/viscous flux `F_v` | `dgDiffusiveTerm` |
| Source term `S` | `dgSourceTerm` |
| Common residual integration | `dgResidual` |
| Auxiliary gradient/projection equation | `dgGradProjectionTerm`, `auxEqnResidual` |

The important design idea is:

> A PDE term provides a flux field or a source field. `dgResidual` performs the common DG integration.

This keeps the residual assembly code reusable for different equations.

---

## 4. `dgPDETerm`: base interface for PDE terms

Path:

```text
src/DGMethod/dgPDETerms/dgPDETerm/dgPDETerm.H
```

`dgPDETerm<UType, FType>` is the common polymorphic interface used by residual assembly.

Important type parameters:

| Template parameter | Meaning | Example |
|---|---|---|
| `UType` | Type of the conserved variable/residual entry | `scalar`, `vector` |
| `FType` | Type of the flux integrated with `grad(phi)` | `vector`, `tensor` |

Typical combinations are:

```cpp
UType = scalar, FType = vector
UType = vector, FType = tensor
```

Important methods:

```cpp
virtual bool isConvection() const;
virtual bool isDiffusion() const;
virtual bool isSource() const;
virtual void updateFlux();
virtual const GaussField<FType>* fluxFieldPtr() const;
virtual const cellGaussField<UType>* sourceFieldPtr() const;
```

Meaning:

| Method | Role |
|---|---|
| `isConvection()` | Diagnostic flag for convective terms |
| `isDiffusion()` | Diagnostic flag for diffusive terms |
| `isSource()` | Diagnostic flag for source terms |
| `updateFlux()` | Updates face numerical fluxes for flux-like terms |
| `fluxFieldPtr()` | Gives `dgResidual` access to a Gauss flux field |
| `sourceFieldPtr()` | Gives `dgResidual` access to a cell source field |

Developer note:

`dgPDETerm` is intentionally non-owning at the residual level. A residual object stores references or pointers to term objects. Therefore, concrete term objects must stay alive until the residual calculation finishes.

A safe usage pattern is:

```cpp
// Create concrete terms in a scope that remains valid
// while residual.calcResidual() is called.
dgConvectiveTerm<scalar, vector> convTerm(...);
dgSourceTerm<scalar, vector> sourceTerm(...);

residual.addTerm(convTerm);
residual.addTerm(sourceTerm);
residual.calcResidual(...);
```

A risky pattern is:

```cpp
// Do not create a temporary term and store only its address.
residual.addTerm(dgConvectiveTerm<scalar, vector>(...));  // risky
```

---

## 5. `dgConvectiveTerm`

Path:

```text
src/DGMethod/dgPDETerms/dgConvectiveTerm
```

`dgConvectiveTerm` represents a convective PDE contribution.

Its main job is not to integrate the residual directly. Its job is to:

1. hold or reference the solution field at Gauss points,
2. hold the convective flux field,
3. select the correct numerical flux solver,
4. update the face numerical flux,
5. expose the flux field to `dgResidual`.

Important internal data:

| Member | Meaning |
|---|---|
| `termName_` | Name of the PDE term, used to select the flux solver |
| `eqnType_` | Equation category, such as mass, momentum, energy, scalar |
| `fluxType_` | Required flux type for this term |
| `cellID_` | Owner cell index |
| `basis_` | Basis data for the owner cell |
| `U_` | Solution field evaluated at Gauss points |
| `F_` | Convective flux field at cell/face Gauss points |
| `fluxSolver_` | Flux solver manager |
| `termFluxSolver_` | Selected flux solver for this term |

Important operation:

```cpp
void updateFlux();
```

Conceptually, this calls the selected flux solver to compute the face flux:

```text
left/right face states  --->  numerical flux solver  --->  F* at face Gauss points
```

The face flux is then stored inside the face part of `F_`.

Developer note:

When you modify convective flux behavior, first identify whether the change belongs in:

| Change type | Correct place |
|---|---|
| Change physical flux expression | Solver-side field construction or equation module |
| Change Riemann/numerical flux | `dgFluxSolvers/convectiveFluxSolver` |
| Change how flux is integrated | `dgResidual` |
| Change boundary face state | `dgBoundaryFields` |

Do not put a new Riemann solver directly inside `dgConvectiveTerm`. `dgConvectiveTerm` should stay as a wrapper around flux update and residual exposure.

---

## 6. `dgDiffusiveTerm`

Path:

```text
src/DGMethod/dgPDETerms/dgDiffusiveTerm
```

`dgDiffusiveTerm` represents a diffusive or viscous PDE contribution.

It has a structure similar to `dgConvectiveTerm`, but the meaning of the flux is different.

Examples of diffusive terms include:

```text
viscous stress contribution
heat conduction contribution
mass diffusion contribution
artificial diffusion contribution
```

Important internal data:

| Member | Meaning |
|---|---|
| `termName_` | Name of the diffusive term |
| `eqnType_` | Equation type tag |
| `fluxType_` | Required flux type |
| `cellID_` | Owner cell index |
| `basis_` | Basis field of the owner cell |
| `U_` | State field at Gauss points |
| `F_` | Diffusive flux field |
| `fluxSolver_` | Flux solver manager |
| `termFluxSolver_` | Selected diffusive flux solver |

The current design mirrors the convective term design:

```text
state/gradient data  --->  diffusive flux solver  --->  diffusive numerical face flux
```

Developer note:

For DG viscous terms, be careful to distinguish three different layers:

| Layer | Example responsibility |
|---|---|
| Gradient/projection layer | Compute or project `grad(U)` |
| Physical flux layer | Build viscous stress, heat flux, mass diffusion flux |
| Numerical flux layer | Compute interface diffusive flux and penalty contribution |

A bug in a viscous DG method often comes from mixing these layers.

---

## 7. `dgSourceTerm`

Path:

```text
src/DGMethod/dgPDETerms/dgSourceTerm
```

`dgSourceTerm` represents a volume source contribution.

Unlike convective and diffusive terms, a source term does not need face numerical flux. It exposes a `cellGaussField<UType>` through `sourceFieldPtr()`.

Conceptual integration:

\[
R_i^{source} = \int_K \phi_i S \, dV
\]

Developer note:

Use `dgSourceTerm` for terms that are naturally cell-volume terms, such as:

```text
gravity source
chemical source
relaxation source
manufactured-solution source
body-force source
```

Do not convert a true source term into a fake flux term unless the mathematical formulation requires it.

---

## 8. `dgResidual`: common residual integration

Path:

```text
src/DGMethod/dgPDETerms/dgResidual
```

`dgResidual` is the central assembly object for one equation on one cell or a group of cells, depending on usage in the solver.

Its main role is to collect PDE terms and compute the residual contribution by applying the DG weak form.

Conceptually, for a conservation-law term:

\[
R_i
= -\int_K \nabla \phi_i \cdot F \, dV
+ \int_{\partial K} \phi_i F^* \cdot n \, dS
+ \int_K \phi_i S \, dV
\]

The exact sign convention depends on how the residual and time update are defined in the code. When modifying the implementation, check the current convention before changing signs.

Expected workflow:

```text
1. Create residual object
2. Add convective/diffusive/source terms
3. For flux terms, call updateFlux()
4. Integrate volume flux terms
5. Integrate surface numerical flux terms
6. Integrate source terms
7. Store residual into the target residual field
```

Developer note:

If the solution becomes unstable after adding a new term, debug in this order:

1. Check cell Gauss flux values.
2. Check face numerical flux values.
3. Check owner/neighbour orientation.
4. Check sign of surface integral.
5. Check source sign.
6. Check mass matrix projection or inverse mass operation.
7. Check time-step stability.

---

## 9. `dgGradProjectionTerm` and auxiliary residuals

Paths:

```text
src/DGMethod/dgPDETerms/dgGradProjectionTerm
src/DGMethod/dgPDETerms/auxEqnResidual
```

These modules are used for auxiliary equations, especially when a gradient-like quantity must be projected into a DG field before being used by the physical flux.

This is important for viscous terms because many viscous fluxes require gradients:

```text
U  --->  grad(U)  --->  viscous flux  --->  residual
```

The auxiliary equation generally has its own residual-like assembly path. This avoids hard-coding gradient recovery directly inside the viscous flux term.

Developer note:

When adding a new viscous model, do not immediately edit `dgDiffusiveTerm`. First check whether the required gradient or auxiliary variable already exists. If not, add or modify the auxiliary projection stage.

---

## 10. `dgFluxSolvers`: numerical interface fluxes

Directory:

```text
src/DGMethod/dgFluxSolvers
```

This module computes numerical fluxes at DG faces.

It has three main parts:

```text
dgFluxSolvers
├── dgFluxSolver
├── convectiveFluxSolver
└── diffusiveFluxSolver
```

### 10.1 `dgFluxSolver`

Path:

```text
src/DGMethod/dgFluxSolvers/dgFluxSolver
```

This is the base and manager layer for numerical flux solvers.

Important files compiled into `libDGMethod` include:

```text
dgFluxSolver.C
dgFluxSolverManager.C
```

The manager selects a concrete flux solver from the term name and flux type.

A typical selection key is built from the PDE term name:

```cpp
termName_ + "Flux"
```

For example, a term named `rho` may request something like:

```text
rhoFlux
```

The exact dictionary naming should be checked in the solver case setup.

### 10.2 Convective flux solvers

Path:

```text
src/DGMethod/dgFluxSolvers/convectiveFluxSolver
```

Currently compiled convective flux solvers include:

```text
approximateRiemannFluxSolver/contactResolvingSchemes/HLLC/dgHLLCFluxSolver.C
approximateRiemannFluxSolver/contactResolvingSchemes/HLLE/dgHLLEFluxSolver.C
approximateRiemannFluxSolver/contactResolvingSchemes/AUSM/dgAUSMFluxSolver.C
approximateRiemannFluxSolver/contactResolvingSchemes/Roe/dgRoeFluxSolver.C
approximateRiemannFluxSolver/centralSchemes/LaxFriedrichs/dgLaxFriedrichsFluxSolver.C
approximateRiemannFluxSolver/centralSchemes/central/dgCentralFluxSolver.C
exactRiemannFluxSolver/ExactToro/dgExactToroFluxSolver.C
```

These solvers receive face states and return numerical convective fluxes.

Use this module when you want to add:

```text
Rusanov flux
HLL flux variant
AUSM variant
Roe entropy fix
low-dissipation central flux
problem-specific exact Riemann flux
```

Developer checklist for a new convective flux solver:

1. Create a new folder under `convectiveFluxSolver`.
2. Derive the new class from the correct base flux solver class.
3. Implement the face-flux computation function.
4. Register the class using the same runtime-selection mechanism as existing flux solvers.
5. Add the `.C` file to `src/DGMethod/Make/files`.
6. Rebuild `libDGMethod`.
7. Add the flux name to the case dictionary.
8. Test first with a 1D or 2D simple case.

### 10.3 Diffusive flux solvers

Path:

```text
src/DGMethod/dgFluxSolvers/diffusiveFluxSolver
```

Currently compiled diffusive flux solver:

```text
diffusiveFluxSolver/centralPenalty/dgCentralPenaltyFluxSolver.C
```

This module is responsible for numerical treatment of diffusive face terms. In DG methods, diffusive terms usually need a penalty or interface-stabilization mechanism.

Developer checklist for a new diffusive flux solver:

1. Define the mathematical interface formula first.
2. Identify which data are required: `U`, `grad(U)`, neighbour value, penalty coefficient, normal vector, face size.
3. Implement the numerical flux calculation.
4. Confirm owner/neighbour sign convention.
5. Add the file to `Make/files`.
6. Validate on a pure diffusion problem before testing full Navier-Stokes.

---

## 11. `dgBoundaryFields`: DG boundary state processing

Directory:

```text
src/DGMethod/dgBoundaryFields
```

Boundary fields provide the outside/plus-side state used by the face flux solver.

The directory is separated into:

```text
dgGeneralBoundaryFields
dgCompressibleBoundaryFields
```

### 11.1 General boundary fields

Compiled general boundary classes include:

```text
dgGeneralBoundaryField
dgGeneralFixedValueBoundaryField
dgGeneralInletOutletBoundaryField
dgGeneralSymmetryBoundaryField
dgGeneralZeroGradientBoundaryField
```

These are generic boundary processors. They are useful for field types that do not need compressible-flow-specific thermodynamic coupling.

### 11.2 Compressible boundary fields

Compiled compressible boundary classes include:

```text
dgCompressibleBoundaryField
dgCompressibleBoundaryManager
dgCompressibleAdiabaticWallBoundaryField
dgCompressibleFixedValueBoundaryField
dgCompressibleIsothermoWallBoundaryField
dgCompressiblePressureOutflowBoundaryField
dgCompressiblePressureMachTemperatureBoundaryField
dgCompressibleRiemannInvariantBoundaryField
dgCompressibleSlipWallBoundaryField
dgCompressibleSymmetryBoundaryField
dgCompressibleZeroGradientBoundaryField
```

Derived rarefied-flow-related boundary modules include:

```text
dgCompressibleUSlipTJumpBoundaryField
dgCompressibleMachInletKnudsenOutletCouplingBoundaryField
velocitySlip/Maxwell/dgCompressibleMaxwellVelocitySlip.C
temperatureJump/Smoluchowski/dgCompressibleSmoluchowskiTemperatureJump.C
```

Developer note:

Boundary fields should update boundary/face states. They should not directly assemble residuals.

If a wall flux is wrong, the bug may be in one of three places:

| Symptom | Likely place |
|---|---|
| Wrong outside state | Boundary field |
| Correct outside state but wrong interface flux | Flux solver |
| Correct flux but wrong residual sign | Residual integration |

---

## 12. `dgLimiters`: limiting and troubled-cell detection

Directory:

```text
src/DGMethod/dgLimiters
```

The limiter module is used to stabilize high-order DG solutions near discontinuities, shocks, or strong gradients.

Compiled limiter-related files include:

```text
dgLimiter/dgLimiter.C
dgLimiterManager/dgLimiterManager.C
basic/meanValueLimiter/meanValueLimiter.C
basic/positivityPreservingLimiter/positivityPreservingLimiter.C
troubleCellDetectors/troubleCellDetector/troubleCellDetector.C
troubleCellDetectors/basic/KXRCF/KXRCF.C
troubleCellDetectors/basic/PerssonPeraire/PerssonPeraire.C
troubleCellDetectors/basic/TVBMinmod/TVBMinmod.C
```

The design separates two ideas:

| Component | Role |
|---|---|
| Troubled-cell detector | Decide where limiting is needed |
| Limiter | Modify the DG representation in selected cells |
| Limiter manager | Select and apply limiter objects |

This separation is important because the same limiter can be paired with different detectors.

Developer checklist for a new detector:

1. Derive from the detector base class.
2. Implement the indicator calculation.
3. Return a boolean or marker for troubled cells.
4. Register it.
5. Add the `.C` file to `Make/files`.
6. Test on a shock case and on a smooth case.

Developer checklist for a new limiter:

1. Decide which DoFs are modified.
2. Preserve the cell mean unless the method intentionally changes it.
3. Keep positivity constraints if the variable requires positivity.
4. Avoid modifying boundary states directly; update fields first, then regenerate Gauss/face values.
5. Recompute derived fields after limiting if required.

Important warning:

A limiter can hide a flux or boundary bug by adding numerical dissipation. Always validate a new flux without limiter first on a simple smooth problem, then enable limiter for discontinuous cases.

---

## 13. `artificialDiffusion`

Directory:

```text
src/DGMethod/artificialDiffusion
```

Currently compiled module:

```text
artificialDiffusion/dgArtificialDiffusionNonSmooth/dgArtificialDiffusionNonSmooth.C
```

Artificial diffusion is used to add extra stabilization in non-smooth regions.

Conceptually:

```text
solution field  --->  non-smooth indicator  --->  artificial diffusion coefficient  --->  added diffusive flux/source
```

Developer note:

Artificial diffusion should be treated as a numerical stabilization term. It should be documented clearly when it is active because it changes the effective PDE being solved.

For validation, compare:

1. no limiter, no artificial diffusion,
2. limiter only,
3. artificial diffusion only,
4. limiter + artificial diffusion.

This makes it easier to identify the source of dissipation.

---

## 14. `dgTimeDiscretization`: time integration

Directory:

```text
src/DGMethod/dgTimeDiscretization
```

This module controls how the residual is used to update the conservative variables in time.

Main directories:

```text
dgTimeDiscretization/dgTimeScheme
dgTimeDiscretization/dgTimeDiscretization
dgTimeDiscretization/dgTimeSchemes
```

Compiled time schemes include:

```text
EulerTimeScheme/dgEulerTimeScheme.C
RK4TimeScheme/dgRK4TimeScheme.C
SSPRK2/dgSSPRK2TimeScheme.C
SSPRK3/dgSSPRK3TimeScheme.C
SSPRK4/dgSSPRK4TimeScheme.C
```

Typical responsibilities:

| Class/module | Role |
|---|---|
| `dgTimeScheme` | Base interface for time schemes |
| `dgTimeDiscretization` | Manager/controller for time update |
| `dgEulerTimeScheme` | First-order explicit Euler update |
| `dgRK4TimeScheme` | Classical four-stage Runge-Kutta update |
| `dgSSPRK*TimeScheme` | Strong-stability-preserving RK schemes |

Developer checklist for a new time scheme:

1. Create a new folder under `dgTimeSchemes`.
2. Derive from `dgTimeScheme`.
3. Implement the stage update logic.
4. Ensure residuals are recomputed at the correct stages.
5. Ensure boundary conditions and derived fields are updated at each required stage.
6. Register the scheme.
7. Add the `.C` file to `Make/files`.
8. Validate with a simple ODE-like manufactured case before full CFD cases.

Important warning:

For explicit DG methods, time-step stability is strongly linked to:

```text
cell size
polynomial order
wave speed
viscosity/diffusion
penalty coefficient
limiter/artificial diffusion
```

If a new scheme becomes unstable, do not assume the scheme is wrong first. Check the CFL condition and residual sign convention.

---

## 15. `dgMassProjection`

Directory:

```text
src/DGMethod/dgMassProjection
```

Compiled file:

```text
dgMassProjection/dgMassProjection/dgMassProjection.C
```

This module handles projection through the DG mass matrix.

In DG, after residual integration, the semi-discrete update usually has the form:

\[
M \frac{dU}{dt} = R
\]

Therefore, the solver must apply the inverse mass matrix or an equivalent projection:

\[
\frac{dU}{dt} = M^{-1} R
\]

Developer note:

If low-order modes are correct but high-order modes look wrong, inspect:

1. mass matrix construction,
2. inverse mass application,
3. basis ordering,
4. DoF ordering,
5. cell-type-specific quadrature.

Mass projection bugs often look like:

```text
correct cell mean
wrong high-order shape
unstable high-order modes
unexpected asymmetry between similar cells
```

---

## 16. Typical solver call flow

A simplified explicit DG time step looks like this:

```text
1. Read or update conservative DoF fields
2. Evaluate conservative fields at cell Gauss points
3. Update primitive/thermodynamic fields
4. Update boundary Gauss states
5. Build physical flux fields at cell Gauss points
6. Create PDE terms
7. For each flux term:
       update face numerical flux
8. Assemble residual through dgResidual
9. Apply mass projection / inverse mass operation
10. Apply time scheme update
11. Apply limiter or artificial diffusion if configured
12. Recompute derived fields
13. Write output if needed
```

The exact order in the solver may differ, but this is the conceptual dependency chain.

Most developer bugs come from breaking this dependency chain. For example:

```text
limiter modifies DoFs
but Gauss values are not recomputed
then flux is computed from stale face values
```

or:

```text
boundary condition is updated before primitive variables are refreshed
then wall/inlet state uses old pressure or temperature
```

---

## 17. How to add a new convective flux solver

Use this workflow:

### Step 1: Choose the correct location

```text
src/DGMethod/dgFluxSolvers/convectiveFluxSolver/...
```

For example:

```text
convectiveFluxSolver/approximateRiemannFluxSolver/contactResolvingSchemes/MyFlux
```

### Step 2: Follow an existing solver

For a compressible flux, start from one of:

```text
dgHLLCFluxSolver
dgHLLEFluxSolver
dgAUSMFluxSolver
dgRoeFluxSolver
dgLaxFriedrichsFluxSolver
dgCentralFluxSolver
dgExactToroFluxSolver
```

Copying the structure is safer than writing from zero because registration and dictionary selection must match the existing runtime-selection pattern.

### Step 3: Implement only the flux formula

The new class should compute:

```text
F*(UL, UR, n)
```

It should not:

```text
assemble residual
update time
modify DoFs
apply limiter
```

### Step 4: Register and compile

Add the `.C` file to:

```text
src/DGMethod/Make/files
```

Then rebuild:

```bash
wmake libso src/DGMethod
```

or run the project-level build script if that is the normal workflow.

### Step 5: Validate

Recommended validation order:

1. 1D Sod shock tube.
2. 1D smooth advection or isentropic wave.
3. 2D supersonic flow with simple geometry.
4. Full target case.

---

## 18. How to add a new limiter

Use this workflow:

### Step 1: Decide what the limiter changes

A limiter may modify:

```text
high-order DoFs only
all DoFs with mean preservation
primitive variables
conservative variables
```

For conservation laws, preserving the cell mean is usually important.

### Step 2: Add the class

Use:

```text
src/DGMethod/dgLimiters/basic
```

or create a new subdirectory if it is a special limiter family.

### Step 3: Add detector if needed

If the limiter needs a new smoothness indicator, add it under:

```text
src/DGMethod/dgLimiters/troubleCellDetectors/basic
```

### Step 4: Update `Make/files`

Add both limiter and detector `.C` files if required.

### Step 5: Test carefully

Test with:

```text
smooth flow: limiter should not destroy order of accuracy
shock flow: limiter should suppress oscillation
contact discontinuity: limiter should not over-diffuse too much
near-wall flow: limiter should not break boundary state reconstruction
```

---

## 19. How to add a new time scheme

Use this workflow:

### Step 1: Create a new scheme folder

```text
src/DGMethod/dgTimeDiscretization/dgTimeSchemes/MyScheme
```

### Step 2: Follow existing schemes

Use one of these as a template:

```text
dgEulerTimeScheme
dgRK4TimeScheme
dgSSPRK2TimeScheme
dgSSPRK3TimeScheme
dgSSPRK4TimeScheme
```

### Step 3: Implement stage logic

For each stage, confirm whether the following must be updated:

```text
conservative DoFs
primitive variables
thermodynamic fields
boundary fields
flux fields
residual fields
limiter/artificial diffusion
```

### Step 4: Register, compile, and select from dictionary

Add `.C` to `Make/files`, rebuild `libDGMethod`, then select the new scheme in the case dictionary.

---

## 20. Debugging guide

### 20.1 Residual becomes `nan`

Check:

1. density and pressure positivity,
2. temperature positivity,
3. face state from boundary condition,
4. wave speed in flux solver,
5. division by density or sound speed,
6. limiter order of application,
7. CFL number.

### 20.2 Cell mean looks correct but high-order modes are wrong

Check:

1. basis function ordering,
2. mass matrix or inverse mass matrix,
3. Gauss integration order,
4. DoF-to-Gauss interpolation,
5. limiter modifying high-order DoFs incorrectly.

### 20.3 Shock result is too diffusive

Check:

1. selected numerical flux,
2. limiter strength,
3. artificial diffusion coefficient,
4. troubled-cell detector sensitivity,
5. polynomial order,
6. mesh resolution.

### 20.4 Boundary result is wrong

Check:

1. boundary patch type in case dictionary,
2. boundary field runtime selection,
3. plus-side face values,
4. face normal direction,
5. flux solver using owner/neighbour state correctly,
6. surface integral sign.

### 20.5 Parallel result differs from serial result

Check:

1. processor boundary field update,
2. owner/neighbour mapping across processor patches,
3. face Gauss ordering,
4. ghost/remote state synchronization,
5. reduction operations in limiter or artificial diffusion.

---

## 21. Developer rules for modifying `DGMethod`

### Keep modules separated

Do not mix responsibilities:

| Do not do this | Better design |
|---|---|
| Put Riemann solver code inside residual assembly | Add a flux solver |
| Put limiter logic inside flux solver | Add or modify limiter module |
| Put boundary-state logic inside time scheme | Update boundary field before residual |
| Put time-stage logic inside PDE term | Add a time scheme |
| Put physical model constants inside generic residual code | Keep them in model/solver layer |

### Preserve field update order

After modifying DoFs, always check whether these must be refreshed:

```text
cell Gauss values
face Gauss values
primitive fields
thermodynamic fields
boundary states
flux fields
residual fields
```

### Keep source ownership clear

Many method objects store references or pointers to fields. Before storing a pointer/reference, check:

```text
Who owns the object?
How long does it live?
Can it be modified while the method object uses it?
Is it safe in multi-stage time integration?
```

### Add new `.C` files to `Make/files`

A common build error is creating a new class but forgetting to add the source file to:

```text
src/DGMethod/Make/files
```

### Validate one layer at a time

Recommended validation order:

```text
basis and Gauss interpolation
mass projection
volume flux
face flux
residual sign
time update
boundary condition
limiter/artificial diffusion
full coupled equation
```

---

## 22. Recommended reading order for developers

For a new developer, read the modules in this order:

1. `dgPDETerms/dgPDETerm`
2. `dgPDETerms/dgConvectiveTerm`
3. `dgPDETerms/dgDiffusiveTerm`
4. `dgPDETerms/dgSourceTerm`
5. `dgPDETerms/dgResidual`
6. `dgFluxSolvers/dgFluxSolver`
7. One simple convective flux solver, such as central or Lax-Friedrichs
8. One contact-resolving flux solver, such as HLLC or Roe
9. `dgTimeDiscretization/dgTimeScheme`
10. One time scheme, such as Euler or SSPRK3
11. `dgLimiters/dgLimiter`
12. `dgBoundaryFields/dgCompressibleBoundaryFields`

This reading order follows the runtime dependency from PDE-term abstraction to actual solver behavior.

---

## 23. Summary

`DGMethod` is the numerical core of DGFoam.

The most important design points are:

- `dgPDETerm` defines a common interface for flux and source terms.
- `dgConvectiveTerm` and `dgDiffusiveTerm` expose flux fields to residual assembly.
- `dgSourceTerm` exposes volume source fields.
- `dgResidual` performs the common DG weak-form integration.
- `dgFluxSolvers` compute numerical face fluxes.
- `dgBoundaryFields` prepare boundary face states.
- `dgLimiters` and `artificialDiffusion` stabilize high-order solutions.
- `dgTimeDiscretization` updates the solution in time.
- `dgMassProjection` handles the mass-matrix side of the DG semi-discrete system.

When extending DGFoam, the safest rule is:

> Add new behavior in the module that owns that numerical responsibility, then keep the residual assembly and field storage layers as generic as possible.
