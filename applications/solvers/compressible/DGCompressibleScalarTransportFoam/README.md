# Adding scalar transport to DGCompressibleFoam

This solver demonstrates how to extend the compressible Navier–Stokes–Fourier
(NSF) system with a conservative scalar transport equation. The goal of this
guide is to explain the equation and every connection needed to turn
`DGCompressibleFoam` into a new solver that advances both the flow and a scalar.
It assumes familiarity with C++, object-oriented programming, and the NSF
equations.

Read the [DGCompressibleFoam developer guide](../DGCompressibleFoam/README.md)
for the underlying mesh, field, residual, and Runge–Kutta (RK) machinery. This
guide concentrates on the added transport equation and the implementation changes
relative to the NSF solver.

## 1. The transport equation

Let $s$ be a dimensionless scalar carried by a compressible fluid, such as a
passive concentration or marker. The conservative transported quantity is

$$
q_s=\rho s.
$$

The equation implemented by this solver is

$$
\frac{\partial(\rho s)}{\partial t}
+\nabla\cdot(\rho s\mathbf U)
=\nabla\cdot(\rho D_s\nabla s).
$$

| Quantity | Meaning | Name in the code |
| --- | --- | --- |
| $\rho$ | Fluid density from the NSF system | `rho` |
| $\mathbf U$ | Fluid velocity reconstructed from momentum/density | `U` |
| $s$ | Scalar per unit mass; dimensionless in this example | `s` |
| $q_s=\rho s$ | Scalar amount per unit volume | `rhos` |
| $D_s$ | Scalar diffusivity, with units of length squared per time | `sD` |

The advection term carries scalar with the fluid. The diffusive flux relative to
that motion is $-\rho D_s\nabla s$. In a general extension, a volumetric source
$S_s$ can be added to the right-hand side, but the current scalar residual does
not include one.

When ordinary mass continuity
$\partial_t\rho+\nabla\cdot(\rho\mathbf U)=0$ holds, the equation can also be
written as

$$
\rho\left(\partial_t s+\mathbf U\cdot\nabla s\right)
=\nabla\cdot(\rho D_s\nabla s).
$$

This equivalence uses that particular continuity equation. If NSF self-diffusion
adds a mass flux to continuity, its effect on the scalar model must be considered
separately; the current scalar residual still uses only the fluxes shown above.
It does not automatically add scalar transport by the self-diffusive mass flux.

### 1.1 Why evolve `rhos` instead of `s`?

The conservative form describes the balance of scalar amount in a cell:

$$
\frac{d}{dt}\int_K\rho s\,dV
=-\int_{\partial K}
\left(\rho s\mathbf U-\rho D_s\nabla s\right)\cdot\mathbf n\,dS.
$$

Evolving `rhos` lets the same conservative DG and RK machinery used for
`rho`, `rhoU`, and `E` handle the new equation. `s` is recovered from the current
conservative state by division by density. Advancing both `s` and `rhos`
independently would introduce redundant unknowns and could violate their relation.

The complete evolved state becomes

$$
Q=(\rho,\rho\mathbf U,E,\rho s).
$$

The scalar is passive: the flow provides density and velocity, but `s` does not
change pressure, temperature, viscosity, or the NSF residuals. A species fraction
with composition-dependent thermodynamics, or a reacting scalar that releases
heat, requires additional model coupling beyond this example.

### 1.2 Flux signs and the DG equation

DGFoam writes conservation laws as

$$
\partial_t q+\nabla\cdot(F_c+F_d)=S.
$$

For this equation,

$$
F_{c,s}=q_s\mathbf U,\qquad
F_{d,s}=-\rho D_s\nabla s,\qquad S_s=0.
$$

The minus sign in the diffusive flux is essential because diffusion has been
moved to the left-hand side.

In each cell, the DG polynomial is

$$
(q_s)_h(\mathbf x,t)=\sum_j(q_s)_{K,j}(t)\phi_j(\mathbf x).
$$

Its semi-discrete equation is

$$
M_K\frac{d(q_s)_K}{dt}=R_{s,K},
$$

$$
(R_{s,K})_i=
\int_K(F_{c,s}+F_{d,s})\cdot\nabla\phi_i\,dV
-\int_{\partial K}\phi_i\widehat F_{s,n}\,dS.
$$

The equation code supplies physical flux values at Gauss points. PDE terms
calculate numerical face fluxes, `dgResidual` performs the integrals, and the
time scheme applies the mass inverse and stage formula. Residual assembly itself
must not multiply by `deltaT`, divide by the mass matrix, or update the DoFs.

## 2. What must be added to the NSF solver?

Adding one equation requires four fields, two reconstruction relations, a scalar
residual, and connections to initialization, boundary treatment, time integration,
and case configuration.

| Added field | C++ type | Has DoFs? | Task |
| --- | --- | --- | --- |
| `rhos` | `dgField<scalar>` | Yes | Independent conservative unknown advanced by RK |
| `SRhos` | `dgField<vector>` | Yes | Auxiliary DG projection of `grad(rhos)`; not advanced by RK |
| `s` | `dgField<scalar>` | No | Primitive scalar reconstructed at Gauss points |
| `gradS` | `dgField<vector>` | No | Primitive gradient used by the diffusive flux |

The relevant classes already exist:

| Class or interface | How the extension uses it |
| --- | --- |
| `dgField<Type>` | Stores each new whole-mesh variable and its enabled DoF/Gauss/mean data |
| `dgConsFieldCtxt`, `dgConsGradFieldCtext` | Register `rhos` and its matching projected gradient |
| `dgPrimFieldCtext`, `dgPrimGradFieldCtext` | Register `s` and its matching derived gradient |
| `dgCompressibleStateContext` | Exposes all NSF and additional field groups to shared algorithms |
| `dgTimeDiscretization` | Registers and advances the extended conservative state |
| `auxEqnResidual`, `dgMassProjection` | Project the additional conservative gradient |
| `dgCompressibleBoundaryManager` | Applies boundary models to additional conservative traces |
| `dgConvectiveTerm<scalar, vector>` | Supplies scalar convection with a selected numerical face flux |
| `dgDiffusiveTerm<scalar, vector>` | Supplies scalar diffusion with a selected numerical face flux |
| `dgResidual<scalar, vector>` | Integrates the scalar terms into a DoF residual |

A new RK algorithm, mesh class, or thermo class is not required for this passive
scalar. Registering fields makes the existing infrastructure aware of them;
application code must still define their physical relations and equation.

## 3. Create and register the additional fields

### 3.1 Conservative and auxiliary fields

[createAdditionalConservativeFields.H](createAdditionalConservativeFields.H)
creates `rhos` with `MUST_READ`/`AUTO_WRITE` and enables its DoFs and mean data.
The scalar is dimensionless, so `rhos` uses `dimDensity` for its mean-field
dimensions. `SRhos` has DoFs but uses `NO_READ`/`NO_WRITE` because it is solved
algebraically from the current state.

`SRhos` is not an independent physical evolution equation. Its coefficients
represent an auxiliary gradient projection recomputed before flux assembly.

### 3.2 Derived fields

[createAdditionalPrimitiveFields.H](createAdditionalPrimitiveFields.H) creates
`s` with `dimless`, `NO_READ`/`AUTO_WRITE`, and no DoFs. It also creates `gradS`
without DoFs and with `NO_READ`/`NO_WRITE`.

Like the NSF primitives, these fields contain Gauss values needed for evaluating
physics. They are not extra RK unknowns. If the transported scalar has units,
change the dimensions consistently rather than copying `dimless` and
`dimDensity` unchanged.

### 3.3 Extend the field contexts before constructing numerical managers

[createDGFields.H](createDGFields.H) first creates the NSF fields and the four
additional fields. It then extends the NSF contexts through their public API:

```cpp
const label rhosFieldId = consFields.registerField(rhos);
consGradFields.registerField(rhosFieldId, SRhos);

const label sFieldId = primFields.registerField(s);
primGradFields.registerField(sFieldId, gradS);
```

Use the same returned ID for a variable and its gradient. The conservative and
primitive IDs belong to their respective context groups; the code does not
require `rhosFieldId` to equal `sFieldId`.

Registration must happen before the numerical drivers register their fields:

```cpp
timeDisc.registerFields(stateFields.conservative);
massProjection.registerFields(stateFields.conservativeGrad);
```

Those calls are in the shared `readSolverSettings.H` used by this application.
They include additional registered fields, so RK now advances `rhos`, and
projection handles `SRhos`. Do not register `s`, `gradS`, or `SRhos` as evolved
conservative variables.

The contexts store references, not copies. Keep their referenced fields alive
for the whole solve. Named lookup such as
`additionalFields().lookup<scalar>("rhos")` must agree with the registered field's
name and value type.

## 4. Reconstruct the primitive scalar

[updatePassiveScalarPrimitive.H](updatePassiveScalarPrimitive.H) evaluates

$$
s=\frac{q_s}{\rho}.
$$

Its core operation is:

```cpp
dg::assign
(
    passiveSG,
    dg::expr(passiveRhosG)/dg::expr(passiveRhoG)
);
```

The aliases refer to `GaussField<scalar>` objects for `s`, `rhos`, and `rho` in
the current cell. Assignment updates the supported interior and face traces.
The header also updates the scalar mean adapter when present.

This relation must be evaluated at all points where the authoritative
conservative state changes or its boundary traces are replaced:

| Location | Why reconstruction is needed |
| --- | --- |
| `createDGFields.H` | Initialize `s` from the initial `rhos` and `rho` |
| `updateBC.H` | Rebuild `s` from updated conservative ghost and boundary-middle states |
| `advanceStage.H` | Rebuild `s` after the RK update, limiting, and conservative synchronization |

Core thermo reconstructs `U`, `T`, and `p`; it does not know that a user-added
field named `s` must equal `rhos/rho`. Field registration alone cannot supply this
closure.

If a limiter changes `rho`, the primitive scalar must be reconstructed even if
that limiter leaves `rhos` untouched. A flow limiter also does not automatically
enforce bounds such as $0\le s\le1$.

## 5. Project the conservative gradient and reconstruct `gradS`

The scalar diffusive flux needs $\nabla s$. The generic DG projection first
calculates

$$
S_{q_s}=\nabla q_s,
$$

using the same auxiliary equation as the NSF conservative gradients:

$$
M_K(S_{q_s})_K=
-\int_K q_s\nabla\phi\,dV
+\int_{\partial K}\phi q_s^*\mathbf n\,dS.
$$

The shared `solveConservativeGradientContext.H` walks registered additional
conservative/gradient pairs. Registering `rhos` and `SRhos` with matching IDs is
therefore enough to include this projection; a separate scalar gradient integral
need not be written.

After projection, apply the quotient rule:

$$
\nabla s=\frac{S_{q_s}-sS_\rho}{\rho}.
$$

[updatePassiveScalarGradient.H](updatePassiveScalarGradient.H) implements it as:

```cpp
dg::assign
(
    passiveGradSG,
    (
        dg::expr(passiveSRhosG)
      - dg::expr(passiveSG)*dg::expr(passiveSRhoG)
    )/dg::expr(passiveGradRhoG)
);
```

[solveAuxiliaryEqn.H](solveAuxiliaryEqn.H) includes this operation after the
conservative projection, alongside velocity-gradient reconstruction. The shared
primitive-gradient synchronization also includes registered `gradS`.

Projection uses separate all-cell assembly, solve, and interpolation passes so
neighbour traces see projected coefficients from the same state. Retain that
ordering when adding more gradients.

### 5.1 Physical boundary gradients

After calculating `gradS`, `updatePassiveScalarGradient.H` visits physical,
non-processor faces and calls the active model's
`updateAdditionalGradFieldStates(...)`. This supplies ghost and physical-middle
gradient traces. The scalar diffusive term directly consumes the middle trace at
a physical boundary, so this part of the header is part of the operator.

The boundary manager separately dispatches registered additional conservative
fields by name through `updateAdditionalFieldStates(...)`. The scalar
`updateBC.H` then rebuilds `s` from the resulting `rhos/rho` traces.

Boundary support must match the intended scalar physics. For a prescribed scalar
$s_b$, the boundary conservative relation is $(\rho s)_b=\rho_b s_b$; copying an
interior `rhos` value is not generally equivalent when boundary density changes.
An impermeable scalar boundary requires the intended normal scalar flux,
including its diffusion condition. Inspect or extend the chosen boundary model
rather than assuming an NSF wall/inlet condition defines the desired scalar
condition automatically.

## 6. Assemble the transport residual

The complete scalar implementation is in
[stateResiduals/assembleScalarEqnResiduals.H](stateResiduals/assembleScalarEqnResiduals.H).
It is included inside the cell loop, after the three NSF equations.

### 6.1 Convective flux

The header looks up `rhosG` and evaluates

```cpp
tmp<GaussField<vector>> tSFlux = dg::evaluate<vector>
(
    dg::expr(rhosG)*dg::expr(UG),
    cellI,
    &dgMesh
);
```

It then creates:

```cpp
dgConvectiveTerm<scalar, vector> sConvTerm
(
    "scalarConvTerm",
    dgFluxSolver::equationType::scalarTransport,
    dgFluxSolver::fluxType::convective,
    basisField,
    rhosG,
    tSFlux,
    fluxSolverMgr
);
sConvTerm.updateFlux();
```

The template types describe a scalar unknown with a vector divergence flux.
`equationType::scalarTransport` identifies the additional transport law to the
numerical flux solver; it should not be replaced with `massTransport` merely
because both unknowns are scalars.

### 6.2 Diffusive flux

The primitive-gradient context supplies `gradSG`, and the physical flux is

```cpp
tmp<GaussField<vector>> tSDiffFlux = dg::evaluate<vector>
(
    -sD*dg::expr(rhoG)*dg::expr(gradSG),
    cellI,
    &dgMesh
);
```

A `dgDiffusiveTerm<scalar, vector>` named `"scalarDiffTerm"` wraps that flux,
using the same `scalarTransport` equation category and `fluxType::diffusive`.
Its `updateFlux()` computes the required face contributions.

Both `dg::evaluate` calls materialize interior and face values. Using only
interior evaluation for these fluxes would omit data needed by the surface
integral.

### 6.3 Submit the residual to the correct evolved field

```cpp
dgResidual<scalar, vector> sRes(basisField);
sRes.addTerm(sConvTerm);
sRes.addTerm(sDiffTerm);
sRes.calcResidual();

timeDisc.addResidual
(
    stateFields.conservative.additionalFields()
        .lookup<scalar>("rhos").name(),
    cellI,
    sRes.R()
);
```

The residual belongs to **`rhos`**, not `s`. `addResidual` accumulates its DoF
values into the current stage buffer; the subsequent time update advances every
registered conservative field.

`dgResidual` keeps non-owning term pointers. Keep all added terms alive until
`calcResidual()` finishes. Its current capacity is five terms per residual.

### 6.4 Add a source if the new model requires one

For a modified equation with right-hand side $S_s$, evaluate a scalar volume
source, wrap it in `dgSourceTerm<scalar>`, and add it before `calcResidual()`:

```cpp
// scalarSourceExpr must represent a source for the conservative variable rhos.
dgSourceTerm<scalar> scalarSourceTerm
(
    "scalarSourceTerm",
    basisField,
    dg::evaluateCell<scalar>(scalarSourceExpr, cellI, &dgMesh)
);
sRes.addTerm(scalarSourceTerm);
```

This is an insertion pattern; the source expression must be defined by the new
model. A production rate per unit mass must be multiplied by `rho` to become a
volumetric source for `rhos`. No numerical face-flux entry is needed for a volume
source. A stiff reaction source may require a different time treatment from the
explicit update used here.

## 7. Connect the new equation to the stage lifecycle

The existing scalar executable follows this include-based sequence:

```text
createDGFields.H
  NSF fields + additional fields + context registration
  thermo + boundary manager
  initial s reconstruction + scalar transport properties

readSolverSettings.H
  numerical managers
  register conservative fields and conservative gradients

for each outer step:
  for each explicit stage:
    prepareStageFields.H
      synchronize primitives, clear residuals, update BCs, reset flux caches
    solveAuxiliaryEqn.H
      project NSF gradients and SRhos; reconstruct gradS
    stateResiduals/assembleStageResiduals.H
      assemble mass, momentum, energy, then scalar residual
    residual monitoring and convergence check
    advanceStage.H
      update all conservative DoFs, including rhos
      interpolate/save stage state on all cells
      limit and synchronize conservative fields
      reconstruct thermo and s; synchronize derived fields
  refresh boundary/mean output fields
  handle convergence, reset stages, estimate next deltaT, write
```

`timeDisc.updateStage(cellI)` must run on all cells before the separate
`timeDisc.saveStageFields(cellI)` pass. Combining these operations in a single
cell loop can interpolate a face from new owner coefficients and old neighbour
coefficients. The added scalar must obey the same synchronization contract as
the original NSF variables.

## 8. Building a new solver from DGCompressibleFoam

### 8.1 Distinguish the two current application structures

The current [DGCompressibleFoam.C](../DGCompressibleFoam/DGCompressibleFoam.C)
uses `dgCompressibleSystem`, `dgCompressibleStage`, an equation adapter, and
`dgCompressibleRunControl`. The scalar application in this directory currently
uses executable include blocks and local numerical managers. It does not inherit
from the NSF executable or use its four coordination objects.

Both structures use the same field contexts, time driver, projection, PDE terms,
and NSF equation headers. The scalar solver obtains the base NSF residual headers
through the include path in [Make/options](Make/options). The application-local
stage residual header additionally includes `assembleScalarEqnResiduals.H`.

This distinction matters when starting from the current NSF application: adding
an include to an old `advanceStage.H` is insufficient if the executable actually
calls `stage.advance(equations)`.

### 8.2 Use the existing include-based scalar solver as the new application

For the structure implemented here:

1. Create a new application directory and choose its executable name. Preserve
   the normal case/time/mesh initialization from the NSF application.
2. Add the four scalar fields and context registration from sections 3–5.
3. Read the scalar parameters and reconstruct the initial primitive scalar.
4. Use `readSolverSettings.H` to create numerical managers and register the full
   conservative and conservative-gradient contexts.
5. Use a local `updateBC.H` that retains NSF boundary/thermo work and reconstructs
   the scalar after conservative boundary updates.
6. Extend the auxiliary include with scalar-gradient reconstruction and its
   physical boundary treatment.
7. Extend the stage residual cell loop with the scalar residual header, keeping
   NSF residual assembly in its existing order.
8. Extend the stage update with scalar reconstruction after conservative
   advancement/limiting, then synchronize the primitive context.
9. Add case fields, numerical flux entries, and transport coefficients.
10. Update the executable/build metadata to match the new application.

The files in this directory are the concrete implementation of those steps.
No change to the shared RK stage formula is needed.

### 8.3 Retain the current NSF object-based structure instead

To extend the current `DGCompressibleFoam` structure directly, keep its shared
system/stage/run-control loop and introduce a scalar-aware equation adapter.
The integration points are:

| Integration point | Required extension |
| --- | --- |
| Field creation before `system` construction | Create/register `rhos`, `SRhos`, `s`, `gradS`; read `sD`; reconstruct initial `s` |
| Equation adapter data | Retain access to the scalar diffusivity/model and extended state |
| `updateBoundary(cellI)` | Perform the NSF boundary hook, then reconstruct scalar boundary traces |
| `updatePrimitive(cellI)` | Perform NSF thermo reconstruction, then reconstruct `s` |
| `finishPrimitiveUpdate()` | Retain thermo synchronization and exchange added primitive traces as needed |
| `updateGradients()` | Use generic conservative projection, add `gradS` reconstruction/BC treatment, then synchronize gradients |
| `assembleResiduals()` | Retain NSF assembly and additionally submit the scalar residual for every cell |
| Time-step estimation | Include a scalar diffusion restriction when required |

A derived adapter can reuse `dgCompressibleEquations` or the default
`dgCompressibleEquationHooks`, depending on how much NSF equation implementation
it shares. The stage calls concrete adapter methods through templates, so matching
boundary/primitive methods can specialize the behavior without adding a virtual
call inside every cell operation.

The shared `dgCompressibleSystem` constructor already registers additional
conservative fields and gradients from the extended contexts. It does not
reconstruct `s` or assemble the new equation. Those remain the adapter's job.
The scalar headers in this directory expect local names such as `cellI`,
`stateFields`, `dgMesh`, and `compressibleBC`; bind the necessary references inside
adapter methods if reusing those include bodies.

Do not implement scalar support only in `assembleResiduals()`: output boundary
refreshes and diffusion-related time-step estimates can call other hooks outside
the normal residual loop. All hooks must preserve consistent additional state.

## 9. Add the required case configuration

### 9.1 Scalar diffusivity

`createDGFields.H` reads `constant/scalarTransportProperties` with
`IOdictionary`, then reads the coefficient using

```cpp
const scalar sD = sTransportProps.get<scalar>("diffusivity");
```

The dictionary body therefore contains, for example,

```foam
diffusivity 1e-5;
```

This is a plain scalar in the case's consistent units, not a dimensioned-scalar
entry. The current implementation uses one constant value. A temperature- or
composition-dependent coefficient needs a model evaluated at the current stage
and a consistent treatment of face/boundary coefficient values.

### 9.2 Numerical fluxes

Add scalar entries to the existing `system/dgSchemes` dictionary under
`fluxSchemes/fluxSolvers`:

```foam
scalarConvTermFlux HLLC;
scalarDiffTermFlux central;
```

These entries illustrate supported scalar paths; keep the NSF entries and any
required scheme coefficients. `HLLC` has an explicit `scalarTransport` branch in
the current CPU implementation. `ExactToro`, `Roe`, and `AUSM` reject generic
`scalarTransport`; copying the NSF convective choice indiscriminately can fail.

Term lookup appends `Flux` to the C++ term name. Thus `"scalarConvTerm"` and
`"scalarDiffTerm"` map to the two keys above. A second scalar equation should use
appropriate distinct term names/configuration where independent choices are
needed. A fallback such as `defaultConvective` must also support the equation
category it will receive.

### 9.3 Initial and restart state

Provide all required `rhos_dofN` files in the starting time directory, alongside
the NSF mode files. `s` is reconstructed, so a file containing only `s` is not a
replacement for conservative initialization.

For constant $s=s_0$, a consistent DG initial condition is obtained by multiplying
every density mode by $s_0$:

$$
(q_s)_{K,j}=s_0\rho_{K,j}.
$$

For a spatially varying scalar, initialize/project the product $\rho s$ in the
chosen basis; multiplying matching density/scalar modal coefficients element by
element does not generally give the coefficients of the product polynomial.
See the [DG field I/O guide](../../../../src/DGCoreFields/fields/dgField/README.md)
for the mode-file format.

### 9.4 Stability and boundedness

The existing shared time-step estimate uses flow wave speeds, polynomial order,
and enabled flow diffusion models. Adding `sD` to the residual does **not** add an
automatic scalar-diffusion time-step bound. Explicit scalar diffusion introduces
a restriction whose characteristic dependence is $\Delta t\propto h^2/D_s$;
its actual constant and order dependence depend on the spatial operator and time
scheme. Include or evaluate that restriction for the new solver, including local
pseudo-time stepping when enabled.

The current scalar residual also does not append the NSF artificial-diffusion
terms automatically. If scalar shock capturing or bounds are needed, design those
operators/limiters explicitly and check their interaction with density limiting.

## 10. Build files and implementation map

[Make/files](Make/files) currently contains the main scalar translation unit and
sets

```make
EXE = $(DG_APPBIN)/DGCompressibleScalarTransportFoam
```

For a new application, change the executable name and source filename as needed.
Headers inserted into `main()` are not independent translation units. Add any new
separately compiled `.C` files to `Make/files` and provide their include/library
requirements in `Make/options`.

The existing [CMakeLists.txt](CMakeLists.txt) provides an editor/IntelliSense object
target excluded from the default build; the executable's build workflow remains
`wmake`. Update that editor target too when changing translation units or include
paths. [Allwmake](Allwmake) first builds the shared derived function objects from
the base solver directory and then builds the scalar executable. Adjust its
application-specific naming if creating another solver.

| File | Added transport responsibility |
| --- | --- |
| [DGCompressibleScalarTransportFoam.C](DGCompressibleScalarTransportFoam.C) | Runs the extended NSF/scalar stage sequence |
| [createAdditionalConservativeFields.H](createAdditionalConservativeFields.H) | Declares `rhos` and `SRhos` |
| [createAdditionalPrimitiveFields.H](createAdditionalPrimitiveFields.H) | Declares `s` and `gradS` |
| [createDGFields.H](createDGFields.H) | Registers fields, initializes `s`, reads diffusivity |
| [updatePassiveScalarPrimitive.H](updatePassiveScalarPrimitive.H) | Reconstructs `s = rhos/rho` |
| [updatePassiveScalarGradient.H](updatePassiveScalarGradient.H) | Reconstructs `gradS` and handles physical-boundary gradient traces |
| [updateBC.H](updateBC.H) | Updates conservative boundary states and scalar primitive traces |
| [solveAuxiliaryEqn.H](solveAuxiliaryEqn.H) | Connects projected scalar gradients to derived gradients |
| [stateResiduals/assembleScalarEqnResiduals.H](stateResiduals/assembleScalarEqnResiduals.H) | Defines scalar convection/diffusion and submits its residual |
| [stateResiduals/assembleStageResiduals.H](stateResiduals/assembleStageResiduals.H) | Adds scalar assembly to the NSF cell loop |
| [advanceStage.H](advanceStage.H) | Reconstructs scalar state after the common RK/limiter update |

To add another passive scalar, repeat the field/gradient registrations, closures,
boundary handling, residual submission, and case configuration with consistent new
names. Multiple equations can share the time driver, but each needs its own
conservative residual and complete physical definition.

## 11. Checks for a completed extension

Useful checks after implementing a transport extension are:

- A uniform scalar with ordinary continuity and compatible boundaries remains
  uniform on a smooth flow; evaluate the effect of any density/scalar limiters.
- Pure advection transports a known profile with the expected direction and
  convergence under refinement.
- Diffusion of a smooth profile agrees with a reference solution and decreases
  gradients rather than amplifying them.
- The integral of `rhos` changes by the prescribed net boundary flux and volume
  source; in a closed domain without sources it is conserved to the expected
  numerical accuracy.
- Boundary tests distinguish prescribed scalar values from prescribed scalar
  fluxes, and serial/MPI runs use consistent processor traces.
- Restart preserves the conservative scalar state and reconstructs the same
  primitive relation.

These are checks to perform on implementation changes. Writing or reading this
guide does not establish that a particular scalar case, boundary model, or
stabilization choice has passed them.
