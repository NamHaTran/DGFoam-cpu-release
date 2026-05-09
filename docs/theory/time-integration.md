# Time Integration

This page describes the time-integration structure used in DGFoam.

After DG spatial discretization, the governing equations become a system of ordinary differential equations for the DG degrees of freedom.  
The time-integration module advances these DoFs from one time level to the next.

In DGFoam, time integration is managed by:

```text
src/DGMethod/dgTimeDiscretization/
```

The main classes are:

| Class | Role |
|---|---|
| `dgTimeDiscretization` | High-level driver for the explicit stage loop |
| `dgTimeScheme` | Base interface for runtime-selectable time schemes |
| Derived time schemes | Concrete schemes such as Euler, RK, and SSPRK variants |

The solver `DGCompressibleFoam` uses this layer to update the conservative DG fields:

\[
\rho,
\quad
\rho\mathbf{u},
\quad
E
\]

---

## 1. Semi-discrete DG system

After the DG spatial discretization, the governing equations can be written as:

\[
\mathbf{M}
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{R}(\mathbf{Q}_h)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}\) | DG mass matrix |
| \(\mathbf{Q}_h\) | Vector of DG DoFs |
| \(\mathbf{R}(\mathbf{Q}_h)\) | Residual from volume, surface, and source terms |

For one cell \(\Omega_e\), this becomes:

\[
\mathbf{M}^{e}
\frac{d\mathbf{Q}^{e}}{dt}
=
\mathbf{R}^{e}(\mathbf{Q}_h)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}^{e}\) | Local mass matrix |
| \(\mathbf{Q}^{e}\) | DoF vector in cell \(e\) |
| \(\mathbf{R}^{e}\) | Local residual vector |

The time scheme advances this ODE system.

---

## 2. Explicit update form

For an explicit scheme, the residual is evaluated from the current or intermediate stage state.

A simple explicit Euler update can be written as:

\[
\mathbf{Q}^{n+1}
=
\mathbf{Q}^{n}
+
\Delta t
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{Q}^{n})
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{Q}^{n}\) | Solution at the current time level |
| \(\mathbf{Q}^{n+1}\) | Solution at the next time level |
| \(\Delta t\) | Time-step size |
| \(\mathbf{M}^{-1}\mathbf{R}\) | Mass-projected residual |

In DGFoam, the residual assembly and the stage update are separated.

The solver assembles:

\[
\mathbf{R}^{(s)}
\]

for the current stage \(s\), then the time scheme applies the update.

---

## 3. General multi-stage form

For a multi-stage explicit method, the stage update can be written abstractly as:

\[
\mathbf{Q}^{(s+1)}
=
\mathcal{F}_s
\left(
\mathbf{Q}^{n},
\mathbf{Q}^{(0)},
\ldots,
\mathbf{Q}^{(s)},
\Delta t,
\mathbf{M}^{-1}\mathbf{R}^{(s)}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(s\) | Stage index |
| \(\mathbf{Q}^{(s)}\) | Current stage state |
| \(\mathbf{R}^{(s)}\) | Residual assembled from the current stage state |
| \(\mathcal{F}_s\) | Scheme-specific stage-update formula |

The base class `dgTimeScheme` does not hard-code one formula.  
Instead, concrete derived classes implement the actual formula for each scheme.

This design allows DGFoam to use different explicit schemes through the same solver workflow.

---

## 4. Runtime-selected time scheme

DGFoam uses a runtime-selectable time scheme.

The selected scheme is read from the `ddtSchemes` sub-dictionary in `dgSchemes`.

A typical dictionary form is:

```text
ddtSchemes
{
    scheme SSPRK3;
}
```

The selected scheme name is stored by `dgTimeDiscretization` and used to construct the concrete `dgTimeScheme`.

Conceptually:

```text
dgSchemes
    ↓
ddtSchemes
    ↓
scheme name
    ↓
dgTimeDiscretization
    ↓
runtime-selected dgTimeScheme
```

This keeps the solver independent from the specific time-integration formula.

---

## 5. Time-discretization driver

The class:

```cpp
dgTimeDiscretization
```

is the high-level driver.

It is responsible for:

- reading the selected time scheme,
- owning the runtime-selected `dgTimeScheme`,
- managing the current stage index,
- registering DG fields,
- storing residual buffers,
- clearing residuals before each stage,
- applying stage updates,
- supporting global or local pseudo-time steps.

The driver exposes functions such as:

| Function | Role |
|---|---|
| `loop()` | Advances the explicit stage loop |
| `registerField()` | Registers a DG field with the time scheme |
| `clearResiduals()` | Clears residual storage |
| `addResidual()` | Adds residual contribution to a field |
| `updateStage()` | Applies one explicit stage update |
| `setDeltaT()` | Sets global or cell-wise time-step values |
| `cellDeltaT()` | Returns the time increment for one cell |

---

## 6. Registered fields

Only fields registered with the time scheme are advanced by time integration.

For `DGCompressibleFoam`, the conservative fields are the main time-advanced variables:

\[
\rho,
\quad
\rho\mathbf{u},
\quad
E
\]

These fields are registered with the time-discretization object.

Primitive fields such as:

\[
p,
\quad
T,
\quad
\mathbf{u}
\]

are not independently advanced by the time scheme.  
They are reconstructed from the conservative fields after each update.

This is important because the conservative state is the authoritative state of the solver.

---

## 7. Residual buffers

For each registered field, the time scheme stores residual buffers.

For a scalar field:

\[
R_{\rho}^{(s)}
\]

For a vector field:

\[
\mathbf{R}_{\rho\mathbf{u}}^{(s)}
\]

For the energy field:

\[
R_{E}^{(s)}
\]

The residual buffers are indexed by:

```text
field
stage
cell
dof
```

Conceptually:

```text
rho residual
rhoU residual
E residual
```

are accumulated during residual assembly.

At the beginning of each stage, the residuals are cleared:

```text
clear residuals
    ↓
assemble mass residual
    ↓
assemble momentum residual
    ↓
assemble energy residual
    ↓
update stage
```

---

## 8. Stage loop in the solver

A physical time step is divided into one or more explicit stages.

The time-discretization driver controls the stage loop:

```text
while timeDiscretization.loop():

    prepare stage fields

    assemble residuals

    update stage
```

The first call to `loop()` starts a new physical time step, saves old fields, and sets the stage index to zero.

Later calls advance the stage index until all stages are completed.

Conceptually:

```text
time step n
    ↓
save old conservative fields
    ↓
stage 0
    ↓
stage 1
    ↓
...
    ↓
final stage
    ↓
time step n+1
```

---

## 9. Preparing stage fields

Before residual assembly, the solver must make sure that all stage input data are consistent.

In `DGCompressibleFoam`, the stage-preparation step performs operations such as:

```text
synchronize primitive fields
clear residuals
update boundary conditions
reset cached flux-solver states
```

The purpose is:

\[
\mathbf{Q}^{(s)}
\quad
\rightarrow
\quad
\text{consistent face states and primitive fields}
\]

This is necessary because flux computation uses primitive interface values such as:

\[
p,
\quad
T,
\quad
\mathbf{u}
\]

even though the time scheme advances conservative variables.

---

## 10. Residual assembly inside a stage

For each stage, the solver assembles the residuals from the current stage state.

A simplified residual assembly is:

```text
solve auxiliary gradients
assemble mass residual
assemble momentum residual
assemble energy residual
```

Mathematically:

\[
\mathbf{R}^{(s)}
=
\mathbf{R}_{c}^{(s)}
+
\mathbf{R}_{d}^{(s)}
+
\mathbf{R}_{s}^{(s)}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{R}_{c}^{(s)}\) | Convective residual at stage \(s\) |
| \(\mathbf{R}_{d}^{(s)}\) | Diffusive residual at stage \(s\) |
| \(\mathbf{R}_{s}^{(s)}\) | Source residual at stage \(s\) |

These residuals are added to the time-discretization object using the built-in residual interface.

---

## 11. Stage update

After residual assembly, the solver applies the stage update.

For each cell:

```text
timeDiscretization.updateStage(cellI)
```

Mathematically, this applies:

\[
\mathbf{Q}^{(s+1)}
=
\mathcal{F}_s
\left(
\mathbf{Q}^{n},
\mathbf{Q}^{(s)},
\Delta t_e,
\mathbf{M}^{-1}\mathbf{R}^{(s)}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\Delta t_e\) | Time increment used for cell \(e\) |
| \(\mathcal{F}_s\) | Scheme-specific explicit update |

The time increment can be either:

\[
\Delta t_e = \Delta t
\]

for global time stepping, or:

\[
\Delta t_e = \Delta t_e^{local}
\]

when local pseudo-time stepping is enabled.

On the final stage, the time scheme finalizes the physical time step for the cell.

---

## 12. Reconstruction after stage update

After the conservative fields are updated, derived fields must be rebuilt.

The updated conservative variables are:

\[
\rho,
\quad
\rho\mathbf{u},
\quad
E
\]

The velocity is reconstructed as:

\[
\mathbf{u}
=
\frac{\rho\mathbf{u}}{\rho}
\]

Then the thermophysical model updates:

\[
p,
\quad
T,
\quad
e,
\quad
a,
\quad
\gamma,
\quad
\mu,
\quad
\kappa
\]

Conceptually:

```text
updated conservative fields
        ↓
synchronize conservative fields
        ↓
rebuild velocity
        ↓
update thermodynamics
        ↓
synchronize thermo/primitive fields
```

This step is required before the next stage starts.

---

## 13. Limiters in the time loop

After a stage update, the limiter can correct the conservative DG fields.

Conceptually:

\[
\mathbf{Q}^{(s+1)}
\quad
\rightarrow
\quad
\mathcal{L}
\left(
\mathbf{Q}^{(s+1)}
\right)
\]

where \(\mathcal{L}\) is the limiter operation.

Because the limiter modifies the conservative state, primitive and thermodynamic fields must be reconstructed afterwards.

The workflow is:

```text
update conservative fields
        ↓
apply limiter
        ↓
synchronize conservative fields
        ↓
reconstruct primitive and thermo fields
```

This keeps the conservative and primitive layers consistent.

---

## 14. Global time step

With global time stepping, every cell uses the same time-step value:

\[
\Delta t_e
=
\Delta t
\quad
\text{for all cells}
\]

The time step is obtained from the OpenFOAM `Time` object:

```text
runTime.deltaTValue()
```

The solver may compute or update \(\Delta t\) before the stage loop.

A typical explicit stability condition has the form:

\[
\Delta t
\le
CFL
\frac{h}{|\mathbf{u}| + a}
\]

where:

| Symbol | Meaning |
|---|---|
| \(CFL\) | CFL number |
| \(h\) | Local mesh length scale |
| \(|\mathbf{u}|+a\) | Convective wave-speed estimate |

For DG methods, the stable time step also depends on polynomial order.

A common practical trend is:

\[
\Delta t
\propto
\frac{1}{2p+1}
\]

or more restrictively, depending on the method and problem type.

---

## 15. Local pseudo-time stepping

DGFoam can use cell-wise pseudo-time increments.

In that case:

\[
\Delta t_e
\ne
\Delta t
\]

The driver stores a list:

```text
localDeltaT
```

and the update for each cell uses:

\[
\Delta t_e
=
\text{cellDeltaT}(e)
\]

The OpenFOAM runtime clock still advances using the global minimum time step, while the explicit update may use capped local increments when local pseudo-time stepping is enabled.

This is mainly useful for steady-state acceleration or pseudo-time marching.

To avoid excessive local steps, the local pseudo-time step can be limited by a maximum ratio:

\[
\Delta t_e
\le
r_{\max}
\Delta t_{\min}
\]

where \(r_{\max}\) is the maximum allowed local/global pseudo-time-step ratio.

---

## 16. Residual output

The time-discretization manager can write residual information.

The implementation stores reference residual scales from warmup time steps.

Conceptually:

\[
\hat{R}_{i}^{(s)}
=
\frac{
|R_{i}^{(s)}|
}{
R_{i,ref}^{(s)}
}
\]

where:

| Symbol | Meaning |
|---|---|
| \(R_{i}^{(s)}\) | Current residual for DoF \(i\) at stage \(s\) |
| \(R_{i,ref}^{(s)}\) | Reference residual scale |
| \(\hat{R}_{i}^{(s)}\) | Normalized residual |

This makes residual output easier to compare across fields, components, stages, and DoFs.

---

## 17. Solver workflow

The time-integration workflow in `DGCompressibleFoam` can be summarized as:

```text
while runTime.loop():

    calculate deltaT

    while timeDiscretization.loop():

        prepare stage fields

        solve auxiliary gradient equations

        assemble mass residual

        assemble momentum residual

        assemble energy residual

        advance stage

    reset time-discretization driver

    write results
```

The important separation is:

```text
solver
    controls the workflow

PDE-term classes
    assemble residuals

time-discretization classes
    update registered conservative fields
```

This separation makes the solver easier to extend.

---

## 18. Adding a new time scheme

A new time scheme should be implemented as a derived class of:

```cpp
dgTimeScheme
```

The new class should provide:

| Functionality | Meaning |
|---|---|
| field registration | Store scalar/vector DG fields to be advanced |
| old-state storage | Save \(\mathbf{Q}^{n}\) |
| stage-state storage | Save or restore intermediate stages |
| residual storage | Store residuals for each field, stage, cell, and DoF |
| `updateStage()` | Apply the scheme-specific update formula |
| `finalizeTimeStep()` | Complete final-stage operations |
| runtime selection | Allow dictionary-based scheme selection |

The new scheme should follow the generic update structure:

\[
\mathbf{Q}^{(s+1)}
=
\mathcal{F}_s
\left(
\mathbf{Q}^{n},
\mathbf{Q}^{(0)},
...,
\mathbf{Q}^{(s)},
\Delta t,
\mathbf{M}^{-1}\mathbf{R}^{(s)}
\right)
\]

This keeps the main solver independent from the specific time-integration formula.

---

## 19. Implementation map

The time-integration implementation is connected to the following components:

| Component | Role |
|---|---|
| `dgTimeDiscretization` | High-level stage-loop manager |
| `dgTimeScheme` | Base interface for explicit time schemes |
| `dgTimeSchemes` | Concrete time-scheme implementations |
| `prepareStageFields.H` | Makes stage input fields consistent |
| `advanceStage.H` | Applies the stage update and reconstructs primitive fields |
| `calculateDeltaT.H` | Computes or updates the explicit time step |
| `dgResidual` | Provides residuals to the time-discretization layer |
| `limiterManager` | Corrects conservative stage states after update |
| `thermo->update()` | Reconstructs thermodynamic fields after conservative update |

---

## 20. Summary

The time-integration layer advances the DG semi-discrete system:

\[
\mathbf{M}
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{R}(\mathbf{Q}_h)
\]

using explicit stage-based schemes.

The main idea is:

```text
current stage state
        ↓
assemble residual
        ↓
apply mass projection
        ↓
update conservative DoFs
        ↓
reconstruct primitive and thermo fields
        ↓
move to next stage
```

In DGFoam, the solver does not hard-code a specific time-integration formula.  
Instead, it delegates the update to runtime-selectable `dgTimeScheme` classes through the `dgTimeDiscretization` driver.
