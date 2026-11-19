# DGCompressibleFoam: a developer's guide to the CPU solver

This guide explains how the executable in this directory constructs its objects,
advances the compressible Navier–Stokes–Fourier (NSF) equations, and connects a
mathematical equation to the DG implementation. It assumes familiarity with C++,
object-oriented programming, and the continuous NSF equations. Familiarity with
OpenFOAM or the DGFoam class hierarchy is not required.

The entry point is [DGCompressibleFoam.C](DGCompressibleFoam.C). Read this guide
alongside that file: its short stage loop is the outline of the whole algorithm.
The descriptions below follow the current CPU implementation, including its
optional self-diffusion and shock-capturing branches.

## 1. What the solver advances

The independent, time-dependent variables are

$$
Q=(\rho,\rho\mathbf U,E),\qquad
E=\rho\left(e+\frac12|\mathbf U|^2\right).
$$

`rhoU` is momentum per unit volume. `E` is **total energy per unit volume**, not
specific internal energy or specific total energy. The velocity `U`, temperature
`T`, and pressure `p` are reconstructed from this conservative state through the
thermo model. They are not independently advanced by Runge–Kutta (RK).

The code uses the convention

$$
\partial_t Q+\nabla\cdot(F_c+F_d)=S.
$$

With self-diffusion and shock-capturing additions disabled, the fluxes are:

| Equation | Convective flux $F_c$ | Diffusive flux $F_d$ | Volume source $S$ |
| --- | --- | --- | --- |
| Mass | $\rho\mathbf U$ | $0$ | $0$ |
| Momentum | $\rho\mathbf U\otimes\mathbf U+pI$ | $-\tau$ | $\rho\mathbf g$ |
| Total energy | $(E+p)\mathbf U$ | $-\tau\cdot\mathbf U-\kappa\nabla T$ | $\rho\mathbf U\cdot\mathbf g$ |

Here

$$
\tau=\mu\left(\nabla\mathbf U+(\nabla\mathbf U)^T
-\frac23\operatorname{tr}(\nabla\mathbf U)I\right).
$$

Diffusive fluxes are on the **left-hand side**. For example, a term
$+\nabla\cdot(D\nabla q)$ on the right-hand side of a continuous equation must
be implemented as $F_d=-D\nabla q$.

### 1.1 From a PDE to a DG residual

Within a cell $K$, the DG approximation is a polynomial:

$$
Q_h(\mathbf x,t)=\sum_j Q_{K,j}(t)\phi_{K,j}(\mathbf x).
$$

The coefficients $Q_{K,j}$ are the degrees of freedom (DoFs). Multiplying the PDE
by a test/basis function and integrating the flux divergence by parts gives

$$
M_K\frac{dQ_K}{dt}=R_K,
\qquad (M_K)_{ij}=\int_K\phi_i\phi_j\,dV,
$$

$$
(R_K)_i=
\int_K F\cdot\nabla\phi_i\,dV
-\int_{\partial K}\phi_i\widehat F_n\,dS
+\int_K\phi_i S\,dV.
$$

$\widehat F_n$ is the numerical outward normal flux, obtained from face states
and the selected numerical flux scheme. The polynomial can be discontinuous
between cells, so evaluating a physical flux at the owner state alone does not
supply the internal-face coupling.

The implementation separates three operations:

1. Equation code constructs physical flux and source values at quadrature points.
2. PDE term objects and `dgResidual` calculate numerical face fluxes and integrals.
3. The time scheme applies the mass inverse and its stage formula to the DoFs.

Consequently, residual assembly must not multiply its result by `deltaT` or apply
the mass inverse a second time. This implementation uses the stored cell mass
matrix diagonal in its local mass operations; it does not solve a global coupled
implicit NSF matrix.

## 2. Source map and the actual execution path

| File or directory | Purpose |
| --- | --- |
| [DGCompressibleFoam.C](DGCompressibleFoam.C) | Initialization and the outer time/inner stage loops |
| [createDGFields.H](createDGFields.H) | Creates fields, field contexts, thermo, and physical boundary manager |
| [solver/dgCompressibleEquations.H](solver/dgCompressibleEquations.H) | Declares the application equation adapter |
| [solver/dgCompressibleEquations.C](solver/dgCompressibleEquations.C) | Binds shared resources to the equation implementation headers |
| [solveAuxiliaryEqn.H](solveAuxiliaryEqn.H) | Conservative-gradient projection and primitive-gradient reconstruction |
| [stateResiduals/assembleStageResiduals.H](stateResiduals/assembleStageResiduals.H) | Allocates flux workspace, prepares diffusion models, and visits cells |
| [stateResiduals/assembleMassEqnResiduals.H](stateResiduals/assembleMassEqnResiduals.H) | Mass fluxes and residual |
| [stateResiduals/assembleMomentumEqnResiduals.H](stateResiduals/assembleMomentumEqnResiduals.H) | Momentum fluxes, stress, and gravity |
| [stateResiduals/assembleEnergyEqnResiduals.H](stateResiduals/assembleEnergyEqnResiduals.H) | Energy fluxes, heat conduction, and gravitational work |
| [Make/files](Make/files), [Make/options](Make/options) | Translation units, include paths, and linked libraries |
| [derivedFunctionObjects/](derivedFunctionObjects/) | DG output-related function-object implementations |

Shared coordination classes live in
[`src/DGCore/compressible/solver`](../../../../src/DGCore/compressible/solver/).
Shared field creation, gradient, and diffusion headers live under
[`src/DGCore/compressible`](../../../../src/DGCore/compressible/).

An OpenFOAM solver often includes executable statements from a `.H` file inside
`main()`, a method, or a cell loop. Such an include is textual C++ insertion. It
can create local variables and use variables from the surrounding scope; it is
not necessarily a class declaration or a separately callable function.

For example, `dgCompressibleEquations::assembleResiduals()` defines references
named `mesh`, `stateFields`, and `timeDisc`, then includes
`assembleStageResiduals.H`. That header opens a cell loop and includes the three
equation headers. Those nested headers therefore see the same `cellI`, basis,
Gauss aliases, and scratch fields.

The local [advanceStage.H](advanceStage.H) documents an include-based equivalent
of the update sequence, but the current `main()` calls `stage.advance()`, whose
implementation is in `dgCompressibleStageI.H`. Similarly, stage boundary updates
use `dgCompressibleEquationHooks::updateBoundary()`. The local
[updateBC.H](updateBC.H) is used by the initialization/output include path and
expresses the same core boundary operations. Follow the calls from `main()` when
determining which implementation to modify.

## 3. The data model: mesh, fields, and contexts

### 3.1 Mesh and basis objects

| Class | What it provides to this solver |
| --- | --- |
| `Time` | Case time database, time index, global `deltaT`, write scheduling, and function-object lifecycle |
| `fvMesh` | OpenFOAM mesh topology, patches, and the object registry used to find named fields/models |
| `dgGeomMesh` | DG cells/faces, reference-element information, quadrature, mappings, and basis access built on `fvMesh` |
| `dgGeomCell`, `dgGeomFace` | Cell/face geometry and integration metrics, including characteristic cell size and mass data |
| `dgBasisField` | Basis values and physical volume derivatives for one cell's integration operators |

`createDGMesh.H` constructs `dgGeomMesh dgMesh(mesh)`. The polynomial order is
read from `system/dgSchemes`, under `dgDiscretization/pOrder`. Equation code gets
its basis through `dgMesh.basisField(cellI)`; it does not build its own quadrature
or manually transform reference gradients to physical coordinates.

### 3.2 Whole-mesh fields and cell-local values

The important storage layers are:

```text
dgField<Type>                       one physical variable on the whole mesh
  ├─ DoFs, when enabled             polynomial coefficients for each cell
  ├─ GaussField<Type>               quadrature values associated with a cell
  │    ├─ cellGaussField<Type>      interior quadrature values
  │    └─ faceGaussField<Type>      face traces, boundary states, flux storage
  └─ optional mean/FVM adapters     output and OpenFOAM function-object access
```

This is a conceptual hierarchy: some fields reconstruct their Gauss values on
demand instead of keeping full resident storage for every cell.

Typical access patterns are:

```cpp
auto& rhoField = stateFields.conservative.rho(); // whole mesh
const auto& rhoG = rhoField.gaussFields()[cellI]; // one cell's Gauss data
const auto& rhoCell = rhoG.cellField();          // interior values
const auto& rhoFace = rhoG.faceField();          // face values
const auto& rhoDof = rhoField.dof()[cellI].dof(); // polynomial coefficients
```

`Type` is the value type: `scalar`, `vector`, or `tensor`. A momentum equation
has a vector unknown and a tensor divergence flux, whereas a scalar conservation
law has a scalar unknown and a vector divergence flux.

DoFs are authoritative for evolved fields. Gauss values are evaluations of those
DoFs, not another independent set of RK unknowns. If DoFs change, any stored Gauss
values and neighbour traces needed downstream must be refreshed.

Face storage distinguishes:

| Trace | Meaning |
| --- | --- |
| `minus` | Value approached from the current cell |
| `plus` | Neighbour-cell value, remote processor value, or physical-boundary ghost state |
| `mid` | Boundary state supplied by the physical boundary model and used for prescribed boundary operations |

At internal faces, both cells contribute to the numerical flux. At processor
faces, `synch()` exchanges the corresponding traces. A physical boundary model
supplies boundary data rather than receiving it from an adjacent cell.

### 3.3 Which fields must exist?

The two shared headers included by `createDGFields.H` create:

| Group | C++ declarations | DoFs? | Updated by |
| --- | --- | --- | --- |
| Conservative | `dgField<scalar> rho, E`; `dgField<vector> rhoU` | Yes | Explicit time scheme, then limiters |
| Conservative gradients | `dgField<vector> SRho, SE`; `dgField<tensor> SRhoU` | Yes | Auxiliary mass projection each gradient evaluation |
| Primitive | `dgField<vector> U`; `dgField<scalar> T, p` | No | Conservative thermo reconstruction |
| Primitive gradients | `dgField<tensor> gradU`; `dgField<vector> gradT, gradP` | No | Quotient rule and thermo/EOS gradient relations |
| Thermophysical | Thermo-owned fields such as `he`, `a`, `mu`, `kappa` | Derived Gauss data | Thermo model and transport/caloric relations |

The conservative fields are `MUST_READ`/`AUTO_WRITE`. Primitive fields are
`NO_READ`/`AUTO_WRITE`; their initial values are calculated rather than read as
independent initial conditions. Gradient fields are `NO_READ`/`NO_WRITE`.

The conservative constructor arguments following `dgMesh` specify dimensions for
mean adapters and enable DoFs, mean values, and FVM adapters. Primitive fields
retain Gauss/mean/FVM data without enabling DoFs. Do not copy a constructor's
boolean flags without checking the intended storage requirements.

`SRhoU` and `SE` use deferred Gauss reconstruction. Their projected DoFs remain
available, and consumers use `gaussField(cellI)` to request values. For example:

```cpp
const auto tGradient =
    stateFields.conservativeGrad.E().gaussField(cellI);
const GaussField<vector>& SEG = tGradient();
```

Keep the temporary handle alive while using `SEG`; a reference to the result of
a destroyed temporary can dangle. `SRho` uses resident Gauss storage in this setup.

### 3.4 Field contexts are views, not copies

The application groups the fields as follows:

```cpp
dgConsFieldCtxt consFields(rho, rhoU, E);
dgConsGradFieldCtext consGradFields(SRho, SRhoU, SE);
dgPrimFieldCtext primFields(rho, U, T, p);
dgPrimGradFieldCtext primGradFields(gradU, gradT, gradP);

// After thermo construction:
const dgThermoFieldCtext& thermophysicalFields = thermo->fields();
dgCompressibleStateContext stateFields
{
    consFields,
    consGradFields,
    primFields,
    primGradFields,
    thermophysicalFields
};
```

The spelling of each type above matches the code. These contexts hold non-owning
references and provide a common interface to algorithms. Creating a context does
not allocate a second solution, calculate a gradient, or evolve a field. All
referenced fields and contexts must outlive their consumers.

Additional fields can be registered in the contexts. Their stable context IDs
pair a conservative variable with its gradient, or a primitive variable with its
gradient. This is separate from OpenFOAM's name-based object registry.

## 4. The objects that coordinate the solver

After field/model creation, `main()` constructs:

```cpp
dgCompressibleSystem system
(
    runTime, mesh, dgMesh, stateFields, thermo(), compressibleBC(), g
);
dgCompressibleStage stage(system);
dgCompressibleEquations equations(system);
stage.updateDeltaT(equations);
dgCompressibleRunControl control(system, "DGCompressibleFoam");
```

| Class | Responsibility and ownership |
| --- | --- |
| `dgCompressibleSystem` | References caller-owned time, mesh, contexts, thermo, BC manager, and gravity; owns numerical managers |
| `dgCompressibleStage` | References `system`; imposes the ordering of preparation, update, synchronization, output preparation, and CFL calculation |
| `dgCompressibleEquationHooks` | References `system`; supplies default boundary and primitive reconstruction operations |
| `dgCompressibleEquations` | Inherits those hooks; implements this application's `updateGradients()` and `assembleResiduals()` |
| `dgCompressibleRunControl` | References `system`; drives time/stage loops, residual reporting, stopping, writes, and performance reporting |

The equation adapter is the place where application physics enters the shared
workflow. Stage methods are templates on the concrete equation type: they call
methods such as `equations.updateBoundary(cellI)` without virtual dispatch per
cell. Defining a matching method in a derived adapter specializes that hook.
There is no need to put NSF flux expressions into the generic run controller.

### 4.1 Managers owned by `system`

The constructor creates these in dependency order:

| Object/type | Role |
| --- | --- |
| `IOdictionary dgSchemesDict_` | Reads numerical choices from `system/dgSchemes` |
| `dgArtificialDiffusionNonSmooth` | Computes optional non-smooth shock-capturing viscosity and its time-step restriction |
| `dgArtificialDiffusionPhysical` | Computes optional Physical shock-capturing transport additions and its time-step restriction |
| `dgFluxSolverManager` | Selects and manages numerical face-flux solvers for named PDE terms |
| `dgLimiterManager` | Creates configured limiters and applies them in order to the updated state |
| `dgTimeDiscretization` | Owns the selected explicit time-scheme object, registered evolved fields, stage history, residual buffers, and residual monitor |
| `dgMassProjection` | Registers auxiliary-gradient fields and applies their local mass projection |

It then calls `timeDisc_.registerFields(state.conservative)` and registers
`state.conservativeGrad` with mass projection. Gradient fields are therefore
solved algebraically and are not accidentally included among the RK unknowns.

### 4.2 C++ and OpenFOAM conventions used here

`IOobject` supplies a registry name, time/constant directory, registry, and read/
write policy. Named registration allows a model to retrieve existing fields via
`lookupObject`, so construction order and field names are part of the interface.

`IOdictionary` reads an OpenFOAM dictionary. The factory
`dgThermoConservative::New(...)` selects a registered implementation at runtime;
EOS, caloric, transport, flux, limiter, and time-scheme implementations have
corresponding selection mechanisms. A new model implementation generally needs
runtime registration and build integration as well as its class definition.

`autoPtr<T>` owns an object. Here `thermo()` or `compressibleBC()` obtains a
reference to the owned object; `thermo->method()` calls through the pointer.
`tmp<T>` is an OpenFOAM temporary/borrowed handle. It can own a result or refer to
existing scratch storage, so its lifetime and that of the referenced storage
matter. `forAll(container, i)` is the usual OpenFOAM indexed-loop macro.

## 5. Initialization, in execution order

1. **Enable DG post-processing and open the case.** `dgPostProcess.H` is included
   before `setRootCase.H`; the normal solver then prints the DGFoam banner.
2. **Create the time database and OpenFOAM mesh.** `createTime.H` and
   `createMesh.H` supply `runTime` and `mesh`. The gravity include supplies `g`.
3. **Construct `dgMesh`.** Geometry, basis, quadrature, and mappings are available
   before any DG field is constructed.
4. **Create conservative and auxiliary fields.** `rho`, `rhoU`, `E`, `SRho`,
   `SRhoU`, and `SE` are registered before thermo tries to find them.
5. **Create primitive and primitive-gradient fields.** `U`, `T`, `p`, `gradU`,
   `gradT`, and `gradP` must also exist before thermo construction.
6. **Create the field contexts.** They refer to the already constructed fields.
7. **Read `constant/thermophysicalProperties` and create thermo.** The type comes
   from `dgThermo/type`. The conservative thermo constructor looks up the named
   DG fields and initializes derived state. Its thermophysical context is then
   attached to `stateFields`.
8. **Read `constant/boundaryConditions` and create
   `dgCompressibleBoundaryManager`.** It uses thermo and DG patch geometry to
   construct the physical boundary models.
9. **Refresh initial boundary and mean fields.** `updateMeanFields.H` prepares
   consistent traces and registered OpenFOAM adapters, also supporting the DG
   post-processing path.
10. **Construct `system`, `stage`, and `equations`.** The system registers evolved
    fields with the time driver and auxiliary fields with projection.
11. **Estimate the initial time step when required.** Adaptive stepping or local
    time stepping uses the initial reconstructed state. Fixed-step operation
    retains `controlDict`'s `deltaT`.
12. **Construct run control and enter the loops.**

Moving thermo before the required fields is not a harmless refactor: its registry
lookups would fail. Moving additional field registration after `system`
construction would leave those fields out of its initial registration pass.

## 6. One time step, stage by stage

The executable uses this sequence:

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

```mermaid
flowchart TD
    A[Current conservative DoFs] --> B[Gauss values and reconstructed thermo]
    B --> C[Prepare stage: synchronize, update BCs, clear residuals]
    C --> D[Project conservative gradients]
    D --> E[Reconstruct primitive gradients]
    E --> F[Build fluxes and assemble residuals]
    F --> G{Converged?}
    G -- No --> H[RK update of all conservative DoFs]
    H --> I[Interpolate all cells and save RK history]
    I --> J[Limit and synchronize conservative state]
    J --> B
    G -- Yes --> K[Prepare output, write final state, stop]
```

The diagram shows the stage data dependency. The outer loop also handles
end-of-step output, stage reset, and selection of the next time step.

### 6.1 Entering a step and selecting a stage

`control.loop()` checks `runTime.run()`, starts performance timing, sets residual
history reporting according to quiet mode, increments `runTime`, and prints time
information when enabled.

`control.nextStage()` delegates to `dgTimeDiscretization::loop()`. On the first
call for a step, it selects stage zero and saves the old solution on all cells.
Later calls select the next stage until the configured stage count is exhausted.
The selected scheme determines the actual Euler/RK/SSPRK formulas.

### 6.2 Preparing the current stage

`dgCompressibleStage::prepare()`:

1. Synchronizes the primitive context's processor traces.
2. Clears the time driver's residual buffers for each cell.
3. Calls `equations.updateBoundary(cellI)` for each cell.
4. Resets numerical flux caches.

The inherited boundary hook first calls the compressible boundary manager with
conservative and primitive contexts, then calls `thermo.updateBC(cellI)` to
reconstruct thermal/transport traces from the updated ghost conservative state.
This supplies consistent boundary inputs before gradient or flux evaluation.

Clearing residuals prevents accumulation from an earlier stage. Resetting flux
caches prevents a flux scheme from reusing intermediate states computed from an
older solution.

### 6.3 Updating gradients

`equations.updateGradients()` includes `solveAuxiliaryEqn.H`. Its first operation
is the shared `solveConservativeGradientContext.H` procedure:

$$
S_\rho=\nabla\rho,\qquad S_{\rho U}=\nabla(\rho\mathbf U),
\qquad S_E=\nabla E.
$$

The weak auxiliary equation is

$$
M_K S_K=-\int_K Q\nabla\phi\,dV
+\int_{\partial K}\phi Q^*\mathbf n\,dS.
$$

`auxEqnResidual<scalar>` handles scalar conservative variables and vector
gradients. `auxEqnResidual<vector>` handles vector conservative variables and
tensor gradients. Interior/processor faces use the central state
$Q^*=(Q^-+Q^+)/2$; physical boundary faces use the supplied `mid` values.

The implementation deliberately uses separate whole-mesh passes:

1. Clear projection residual storage and assemble the auxiliary right-hand sides.
2. Call `massProjection.solve(cellI, false)` on every cell, deferring interpolation.
3. Interpolate projected gradient fields on every cell, then synchronize them.

The auxiliary residuals are assembled directly into gradient DoF storage; local
mass projection divides that storage by the mass diagonal in place. Projected
values remain valid until the next auxiliary assembly clears them.

Next, `constructGradU.H` applies the quotient rule at Gauss points:

$$
\nabla\mathbf U=
\frac{S_{\rho U}-\mathbf U\otimes S_\rho}{\rho}.
$$

`updateThermoGradAndSynch.H` synchronizes primitive-gradient traces, calls
`thermo.updateGradient(cellI)` across the mesh, synchronizes the resulting
`gradP`/`gradT`, and resets flux caches. The thermo implementation supplies the
energy/EOS chain rules and physical-boundary gradient treatment. `gradU`, `gradT`,
and `gradP` are derived quantities, not separate time-dependent equations.

### 6.4 Assembling the conservation residuals

`equations.assembleResiduals()` binds system resources and includes
`assembleStageResiduals.H`. Before visiting cells, that header prepares reusable
flux storage and updates enabled diffusion models. For each cell it:

1. Gets the `dgBasisField` for that cell.
2. Includes `accessGaussFields.H` to bind aliases such as `rhoG`, `rhoUG`, `EG`,
   `UG`, `TG`, `pG`, `gradUG`, `gradTG`, `gradPG`, `muG`, and `kappaG`.
3. Prepares effective viscous/thermal coefficients if Physical diffusion is active.
4. Computes the self-diffusive mass flux once if enabled.
5. Assembles mass, then momentum, then energy residuals.

The order of the equation includes matters: the energy implementation reuses
`tMDiffFlux`, the total momentum diffusive flux constructed in the momentum
implementation. Each residual is submitted using the corresponding conservative
field's name to `timeDisc.addResidual(...)`.

At this point the residual buffers contain $R_K$. The solution DoFs have not yet
been advanced.

### 6.5 Checking convergence

`control.updateResiduals()` asks the time driver to sample/report residuals and
returns its convergence decision. The monitor samples stage-zero residuals;
calling it at every stage does not mean that each stage becomes an independent
convergence sample. Normalized residuals measure the configured iteration
criterion, not error against an exact solution.

If convergence is detected, the executable breaks before `stage.advance()` and
keeps the state whose residual was just evaluated. End-of-step handling writes
that state and stops. Configuration details are documented in
[the residual monitor guide](../../../../src/DGMethod/dgTimeDiscretization/dgResidualMonitor/README.md).

### 6.6 Advancing and limiting the state

`dgCompressibleStage::advance()` performs:

1. `timeDisc.updateStage(cellI)` for **all cells**. The selected scheme applies
   its stage formula and the global or local time increment to registered fields.
2. `timeDisc.saveStageFields(cellI)` for **all cells**. This interpolates updated
   DoFs to Gauss values and saves the scheme's intermediate history before limiting.
3. `system.limiters().correct()` on the updated conservative state.
4. Synchronization of the conservative context after limiting.
5. `equations.updatePrimitive(cellI)` for all cells; the default calls thermo.
6. `equations.finishPrimitiveUpdate()`; the default synchronizes thermo-owned
   `he`, `a`, `mu`, and `kappa` traces.

The two initial all-cell passes must remain separate. Interpolating a cell's face
immediately after updating only that cell can read old neighbour DoFs and mix RK
stages. The auxiliary-gradient projection uses the same separation principle.

Primitive processor traces are synchronized during the next preparation/output
pass. The next gradient evaluation also rebuilds gradients for the new stage;
the previous gradients must not be treated as current after an RK update.

For the `rhoBasedConservative` implementation, primitive reconstruction follows

$$
\mathbf U=\frac{\rho\mathbf U}{\rho},\qquad
e=\frac E\rho-\frac12|\mathbf U|^2,
$$

then obtains temperature through the active energy/EOS relation, applies its
temperature controls, and computes pressure, sound speed, viscosity, and thermal
conductivity. The choice of EOS/caloric/transport models belongs to thermo rather
than to the stage controller. Read
[rhoBasedConservative.C](../../../../src/thermophysicalModels/thermoConservativeType/rhoBasedConservative/rhoBasedConservative.C)
when changing those relations.

### 6.7 Finishing the step

`control.finishStep(stage, equations)` first refreshes physical boundary traces
and mean/FVM adapters through `stage.prepareOutput()`.

If converged, it finalizes reporting and calls `writeAndEnd()` for the final
state. Otherwise it resets stage bookkeeping, calculates the next time step when
required, ends step timing, and performs scheduled writes/execution-time output
when quiet mode is disabled. The ordinary `runTime.write()` call is inside that
quiet-mode condition; convergence writing has its own explicit path.

Mean/FVM adapters let OpenFOAM output and function objects inspect the completed
DG solution. They do not replace the high-order conservative DoFs used by the
solver or provide an independent restart state for those polynomials.

## 7. Reading and writing equation code

### 7.1 Expression algebra at Gauss points

The energy convective flux is constructed as:

```cpp
const auto EFluxExpr =
    (dg::expr(EG) + dg::expr(pG))*dg::expr(UG);

tmp<GaussField<vector>> tEFlux =
    evaluateFlux(EFluxExpr, UG, energyFluxStorage);
```

`dg::expr` builds a lazy expression from a field. `dg::assign` or `dg::evaluate`
executes it at Gauss points. `evaluateFlux` is a local lambda in
`prepareFluxWorkspace.H`: it refreshes storage geometry/trace metadata from a
prototype, assigns the expression, and returns a borrowed `tmp` handle. Storage
is reused across cells after the current cell's terms have been destroyed.

| Syntax | Meaning |
| --- | --- |
| `+`, `-`, `/` | Pointwise arithmetic |
| `scalar * vector` | Scalar multiplication |
| `vector * vector` | Dyadic product yielding a tensor |
| `&` | Dot product or tensor contraction, depending on types |
| `dg::T(expr)`, `dg::tr(expr)` | Tensor transpose and trace |
| `dg::uniform(value)` | Constant value embedded in a field expression |
| `dg::evaluate<Type>(expr, cellI, &dgMesh)` | Materialize cell and face Gauss values |
| `dg::evaluateCell<Type>(expr, cellI, &dgMesh)` | Materialize interior Gauss values, suitable for a volume source |

A flux must provide the traces consumed by its term, including physical-boundary
`mid` values. Evaluating only interior values is appropriate for a volume source,
but is insufficient for a flux that needs a surface contribution.

### 7.2 Physical flux, numerical flux, and residual objects

The energy implementation then creates:

```cpp
dgConvectiveTerm<scalar, vector> EConvTerm
(
    "energyConvTerm",
    dgFluxSolver::equationType::energyTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    EG,
    tEFlux,
    fluxSolverMgr
);
EConvTerm.updateFlux();
```

The constructor binds the equation category, owner basis, conservative Gauss
state, physical flux, and numerical flux manager. `updateFlux()` fills numerical
face flux storage. Internal and processor faces use the selected flux solver.
Convective physical boundaries use either the Riemann approach or prescribed
boundary flux according to the boundary model; diffusive physical boundaries use
the flux evaluated at the boundary `mid` state. Thus physical BC handling is more
specific than simply averaging every pair of traces.

`dgDiffusiveTerm<scalar, vector>` provides the corresponding diffusion term;
momentum uses `<vector, tensor>`. A `dgSourceTerm<scalar>` or
`dgSourceTerm<vector>` supplies a volume source without a face flux.

Assembly is then structurally:

```cpp
dgResidual<scalar, vector> ERes(basisField);
ERes.addTerm(EConvTerm);
ERes.addTerm(EDiffTerm);
// Add enabled diffusion and source terms here, before calcResidual().
ERes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.E().name(),
    cellI,
    ERes.R()
);
```

`dgResidual` owns the assembled list of DoF residual values, but stores
**non-owning pointers** to added terms. Every term must remain alive until
`calcResidual()` completes. This explains the function-scope `std::optional`
objects used for conditional gravity/diffusion terms: a term created only inside
an `if` block would otherwise be destroyed too early.

The current compact assembler accepts at most **five terms per residual**. If an
extension would exceed that capacity, combine compatible contributions or change
the assembler deliberately; adding another `addTerm()` is not sufficient.

### 7.3 Term names are configuration keys

Flux terms request a solver using `termName + "Flux"`. For example,
`"energyConvTerm"` maps to
`fluxSchemes/fluxSolvers/energyConvTermFlux` in `system/dgSchemes`.

A configuration fragment is:

```foam
fluxSchemes
{
    fluxSolvers
    {
        massConvTermFlux       ExactToro;
        momentumConvTermFlux   ExactToro;
        energyConvTermFlux     ExactToro;
        momentumDiffTermFlux   central;
        energyDiffTermFlux     central;
    }
}
```

This fragment only illustrates the base flux selection; enabled additional terms
may need their own entries and coefficients. The manager also supports
`defaultConvective` and `defaultDiffusive` fallbacks. A single `default` entry is
rejected. Renaming a term can change configuration lookup and scheme coefficient
selection, even when its mathematical expression is unchanged.

An `equationType` is also significant: a coupled compressible Riemann solver may
use it to choose mass, momentum, or energy components. A new scalar transport
law needs an appropriate supported flux path rather than an arbitrary NSF
category copied from another equation.

## 8. Optional physics and stabilization

### 8.1 Franz–Durst self-diffusion

When `thermo->selfDiffusion()` is enabled, the solver computes once per cell:

$$
\mathbf m_D=-c_D\mu\left(\frac{\nabla p}{p}
-\frac12\frac{\nabla T}{T}\right),
$$

$$
\tau_D=\mathbf m_D\otimes\mathbf U+\mathbf U\otimes\mathbf m_D
-\frac23(\mathbf m_D\cdot\mathbf U)I.
$$

The coefficient scale $c_D$ comes from `thermo->selfDiffCoeffScale()`. The enabled
branch requires `mixture/selfDiffusion/D0` in the thermophysical dictionary.
The diffusive fluxes become

$$
F_{d,\rho}=\mathbf m_D,\qquad
F_{d,\rho U}=-\tau+\tau_D,\qquad
F_{d,E}=F_{d,\rho U}\cdot\mathbf U-\kappa\nabla T+e\mathbf m_D.
$$

The internal energy in $e\mathbf m_D$ is evaluated by the thermo energy model
using `calcHe`, keeping it consistent with the caloric relation.

The current energy equation intentionally omits the entire term
$E_k\nabla\cdot\mathbf m_D$, where $E_k=|\mathbf U|^2/2$. It contains neither
the left-side flux $-E_k\mathbf m_D$ nor the corresponding right-side source
$-\mathbf m_D\cdot\nabla E_k$. This is a model choice, not an algebraically
equivalent rearrangement of the full equation. Read the comment in
[assembleEnergyEqnResiduals.H](stateResiduals/assembleEnergyEqnResiduals.H) before
altering it.

### 8.2 Two diffusion-based stabilization paths

The NonSmooth model adds separate conservative diffusive flux terms:

$$
F_{\mathrm{AV},Q}=-\mu_{\mathrm{AV}}\nabla Q
\quad\text{for }Q=\rho,\rho\mathbf U,E.
$$

The Physical model instead supplies effective coefficients for viscous stress and
heat conduction:

$$
\mu_{\mathrm{eff}}=\mu+\mu_{\mathrm{AV}},\qquad
\kappa_{\mathrm{eff}}=\kappa+
\frac{C_p}{\mathrm{Pr}_{\mathrm{AV}}}\mu_{\mathrm{AV}}.
$$

The equation aliases `viscousMuG` and `viscousKappaG` select those effective values
when enabled. Molecular `muG` and `kappaG` remain available separately; notably,
self-diffusion uses molecular viscosity. Do not overwrite thermo's transport
fields just to add stabilization: slip/jump BCs and other consumers can require
the molecular values.

Limiters are another operation: they modify the updated conservative polynomial
after RK advancement. A limiter is not a replacement for the diffusive flux or
its time-step restriction.

## 9. Time-step selection and case inputs

When `adjustTimeStep` or local time stepping is enabled, `stage.updateDeltaT()`
starts from the convective estimate

$$
\Delta t_K=\frac{\mathrm{maxCo}\,h_K}
{(p+1)^2\max_{\text{interior Gauss points}}(a+|\mathbf U|)}.
$$

Here $p$ is the polynomial order, not pressure. The method then applies the
enabled NonSmooth/Physical diffusion restrictions and `maxDeltaT`. Physical
diffusion evaluation can require fresh gradients, so time-step selection can
call `equations.updateGradients()` outside the RK stage loop, including before
the first step. A gradient hook must not assume that a current stage residual has
just been cleared or assembled.

Without local time stepping, the driver selects a common global minimum.
With local time stepping, it maintains cell pseudo-time increments and caps their
ratio using `localTimeStepMaxRatio`; the OpenFOAM time increment is still managed
by the driver. Such iterations should not be interpreted as a transient solution
with one shared physical time increment. New explicit physics may require an
additional stability bound beyond the currently implemented estimates.

| Case input | Consumer and purpose |
| --- | --- |
| `constant/polyMesh/` | OpenFOAM/DG mesh geometry and topology |
| `system/controlDict` | Time range, `deltaT`, adaptive controls, output, function objects, and reporting settings |
| `system/dgSchemes` → `dgDiscretization` | `dgGeomMesh`: polynomial order |
| `system/dgSchemes` → `ddtSchemes` | Time driver: `scheme`, `localTimeStepping`, `localTimeStepMaxRatio` |
| `system/dgSchemes` → `ddtSchemeCoeffs` | Optional scheme-specific coefficient dictionaries |
| `system/dgSchemes` → `fluxSchemes` | Numerical flux selection and coefficients |
| `constant/thermophysicalProperties` | Conservative thermo type, EOS, caloric/energy/transport models, self-diffusion choices |
| `constant/boundaryConditions` | Physical compressible boundary models and their parameters |
| `constant/dgOptions` | Limiter configuration and applicable stabilization options |
| `system/dgSolution` | Residual convergence controls when configured |
| Starting time directory | Conservative DG DoF initial/restart fields |

DG fields use mode files such as `rho_dof0`, `rhoU_dof0`, and `E_dof0`, together
with the required higher modes. A set of ordinary primitive FVM fields alone is
not the conservative DG initial condition expected here. See
[the dgField documentation](../../../../src/DGCoreFields/fields/dgField/README.md)
for field I/O, and use an existing compatible DG case as a starting point.

The [forward-step case](../../../../tutorials/DGCompressibleFoam/forwardStep/)
provides concrete dictionaries. Configuration must cover every enabled branch;
the base flux fragment above is not a complete case.

## 10. How to modify or extend this solver

### 10.1 Change an existing flux

For a change to momentum stress, start in
`stateResiduals/assembleMomentumEqnResiduals.H`. Modify the Gauss expression that
constructs `tMDiffFlux`, preserving the left-side flux sign convention. Energy
already contracts that flux with velocity, so assess whether the modified stress
requires corresponding energy work or additional heat terms.

If the formula uses a new gradient, add its computation before residual assembly.
If it introduces a new time-step restriction or new boundary data, extend those
paths too. A correct interior expression alone does not define a complete DG
operator.

### 10.2 Add a volume source to an existing equation

For example, to add a prescribed volumetric heating rate $H$ to the energy
equation, place the following pattern before `ERes.calcResidual()`:

```cpp
// H is a scalar already supplied by your model/dictionary, in energy/(volume*time).
const auto heatExpr = dg::uniform(H);
dgSourceTerm<scalar> heatingTerm
(
    "energyHeatingSourceTerm",
    basisField,
    dg::evaluateCell<scalar>(heatExpr, cellI, &dgMesh)
);
ERes.addTerm(heatingTerm);
```

This is an insertion example, not a standalone file: `H`, `cellI`, `dgMesh`,
`basisField`, and `ERes` must exist in the surrounding scope. Read model parameters
outside the cell loop. The source has the sign of the right-hand side; no face
flux entry or `updateFlux()` is needed. Keep the source object alive until the
residual is calculated, respect the five-term capacity, and consider source
stiffness when choosing explicit time stepping.

### 10.3 Add another conservative equation

For a transported scalar $s$, a common choice is to evolve $\rho s$:

$$
\partial_t(\rho s)+\nabla\cdot(\rho s\mathbf U-\rho D\nabla s)=S_s.
$$

The existing
[DGCompressibleScalarTransportFoam](../DGCompressibleScalarTransportFoam/README.md)
is a concrete CPU example of extending the NSF field contexts. A complete
extension requires the following connected pieces:

1. **Declare the fields.** For this example, create `dgField<scalar> rhos` with
   DoFs, `dgField<vector> SRhos` for its projected gradient, a derived scalar
   field `s`, and a derived vector field `gradS`. Give the evolved field a valid
   initial/restart I/O policy.
2. **Register additional context fields before constructing `system`.** The
   existing API uses matching IDs:

   ```cpp
   const label rhosId = consFields.registerField(rhos);
   consGradFields.registerField(rhosId, SRhos);
   const label sId = primFields.registerField(s);
   primGradFields.registerField(sId, gradS);
   ```

   The time driver's conservative registration pass then includes `rhos`.
   The generic gradient projection pairs it with `SRhos` by the registered ID.
3. **Reconstruct the primitive.** Supply $s=(\rho s)/\rho$ initially, after every
   limited stage update, and on updated boundaries. Core thermo only knows the
   NSF primitives; field registration does not teach it this new relation.
4. **Reconstruct its gradient.** After the conservative projections, use
   $\nabla s=(S_{\rho s}-sS_\rho)/\rho$, then synchronize the necessary traces.
5. **Define boundary behavior.** Supply consistent additional conservative,
   primitive, and gradient boundary data. Check whether the existing boundary
   model supports the new field rather than assuming the core NSF hook covers it.
6. **Assemble its equation.** Construct convective/diffusive/source terms, choose
   a supported scalar-transport numerical flux, and submit its residual under
   `rhos.name()`.
7. **Integrate limiting, stability, and output.** Decide how limiters handle the
   additional variable, account for its diffusion/source time scale, and create
   output adapters only when required. Add all initial mode files and numerical
   configuration entries.

A dedicated equation adapter derived from `dgCompressibleEquationHooks` can
provide `updateGradients()` and `assembleResiduals()`, and specialize
`updateBoundary(cellI)`, `updatePrimitive(cellI)`, and `finishPrimitiveUpdate()`.
Call the base hook where the core NSF work is still needed. The generic
`dgCompressibleStage` templates can then operate on that concrete adapter.

This is a suitable extension point when retaining the same core NSF state and
explicit workflow. Replacing NSF with an unrelated system, adding implicit
coupling, or changing the fundamental time-update contract can require a different
system/stage design.

### 10.4 Create a separate application

Use this directory or the scalar-transport application as a structural reference.
Choose a distinct executable name in `Make/files`, list every new `.C` translation
unit, and retain the shared coordination translation units required by the
application. `Make/options` supplies shared-header search paths and libraries;
headers containing equation statements are included into their enclosing `.C`
translation units, not listed as independent source files.

The current executable links OpenFOAM `finiteVolume`/`meshTools` and DGFoam's
registry, mesh, field, DG method, and thermophysical libraries. A new class that
is not header-only must be built into the application or an appropriate library.
A runtime-selected model also needs its selection-table registration available
in the linked code.

If a changed CPU class has a GPU interface, assess the corresponding declarations,
configuration, and transfer path under `gSrc` when maintaining CPU/GPU parity.
The GPU application is separate from this executable; see
[gDGCompressibleFoam](../gDGCompressibleFoam/README.md).

## 11. Implementation checks for future changes

Before considering an equation extension complete, trace one stage and verify:

- Every evolved field has DoFs, is registered before the time driver is used,
  and receives a residual under the same field name.
- Every required gradient has a projection or reconstruction, compatible value
  type, matching context ID, and valid boundary/processor traces.
- Flux signs match `dQ/dt + div(Fc + Fd) = S`; sources enter the volume integral
  with the right-side sign.
- All fluxes have interior and face values, and all applicable named numerical
  flux schemes and coefficients exist in the case.
- Residual term objects and borrowed Gauss temporaries outlive their consumers;
  each residual stays within its supported term count.
- All-cell DoF updates precede all-cell interpolation, and limiting precedes
  primitive/thermo reconstruction.
- Model coupling is consistent across mass, momentum, and energy, including
  mechanical work, heat transfer, and enabled self-diffusion terms.
- The time-step estimate accounts for the new explicit mechanism.
- Initial/restart fields and output represent the intended conservative state.

For later implementation work, useful numerical checks include preservation of a
uniform state, conservation in a closed/periodic domain without sources, a smooth
solution under mesh/order refinement, and a boundary-focused case for any new
boundary model. Use checks that exercise the changed operator and its coupling.

## 12. Suggested source-reading order

1. [DGCompressibleFoam.C](DGCompressibleFoam.C): identify initialization and the stage loop.
2. [createDGFields.H](createDGFields.H): identify fields, contexts, and construction dependencies.
3. [dgCompressibleSystem.H](../../../../src/DGCore/compressible/solver/dgCompressibleSystem.H) and
   [its constructor](../../../../src/DGCore/compressible/solver/dgCompressibleSystem.C): identify ownership and registration.
4. [dgCompressibleStageI.H](../../../../src/DGCore/compressible/solver/dgCompressibleStageI.H) and
   [dgCompressibleEquationHooks.H](../../../../src/DGCore/compressible/solver/dgCompressibleEquationHooks.H): follow state transitions and synchronization.
5. [dgCompressibleEquations.C](solver/dgCompressibleEquations.C) and
   [solveAuxiliaryEqn.H](solveAuxiliaryEqn.H): follow the auxiliary-gradient path.
6. [assembleStageResiduals.H](stateResiduals/assembleStageResiduals.H) and the three
   equation headers: map each mathematical term to an expression and residual.
7. [dgResidual.H](../../../../src/DGMethod/dgPDETerms/dgResidual/dgResidual.H),
   [dgConvectiveTermI.H](../../../../src/DGMethod/dgPDETerms/dgConvectiveTerm/dgConvectiveTermI.H), and
   [dgDiffusiveTermI.H](../../../../src/DGMethod/dgPDETerms/dgDiffusiveTerm/dgDiffusiveTermI.H): inspect integration and face-flux behavior.
8. [dgTimeDiscretization.H](../../../../src/DGMethod/dgTimeDiscretization/dgTimeDiscretization/dgTimeDiscretization.H)
   and the selected scheme under
   [dgTimeSchemes](../../../../src/DGMethod/dgTimeDiscretization/dgTimeSchemes/): inspect the exact stage formula and mass operation.

After this pass, you should be able to follow an evolved coefficient from its
initial mode file through reconstruction, boundary treatment, auxiliary
projection, flux integration, time advancement, limiting, and output, and identify
which class or equation header owns each operation.
