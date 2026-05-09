# Add a New Solver

This page explains how to add a new solver to DGFoam.

The recommended workflow is to start from the existing solver:

```text
applications/solvers/compressible/DGCompressibleFoam
```

and create a new solver directory beside it.

The existing solver is a good template because it already contains:

- DG mesh creation,
- DG field creation,
- conservative and primitive field synchronization,
- flux solver setup,
- time-discretization setup,
- auxiliary-gradient projection,
- residual assembly,
- explicit stage update,
- post-processing and output.

---

## 1. Where solvers are located

DGFoam applications are stored under:

```text
applications/
```

The current compressible solver is located at:

```text
applications/solvers/compressible/DGCompressibleFoam
```

The main solver file is:

```text
DGCompressibleFoam.C
```

The build files are:

```text
Make/files
Make/options
Allwmake
Allwclean
```

The top-level application build script is:

```text
applications/Allwmake
```

The top-level project build script calls:

```text
src/Allwmake
applications/Allwmake
```

So a new solver must be connected to `applications/Allwmake` if you want it to be built automatically by the root `Allwmake` script.

---

## 2. Recommended solver creation workflow

For a new solver, do not start from an empty directory.

Start by copying the existing solver:

```bash
cd $DG_APP/solvers/compressible
cp -r DGCompressibleFoam MyNewDGFoam
```

Then rename the main source file:

```bash
cd MyNewDGFoam
mv DGCompressibleFoam.C MyNewDGFoam.C
```

Then update:

```text
Make/files
Allwmake
Allwclean
```

and clean old build artifacts if needed:

```bash
wclean
```

---

## 3. Basic directory structure

A solver directory should have this structure:

```text
MyNewDGFoam/
├── MyNewDGFoam.C
├── Make/
│   ├── files
│   └── options
├── Allwmake
├── Allwclean
├── createDGMesh.H
├── createDGFields.H
├── createConservativeFields.H
├── createPrimaryFields.H
├── readSolverSettings.H
├── calculateDeltaT.H
├── prepareStageFields.H
├── solveAuxiliaryEqn.H
├── advanceStage.H
├── updateBC.H
├── synchConservative.H
├── synchPrimary.H
└── stateResiduals/
    └── assembleStageResiduals.H
```

Not every solver must keep all files, but this structure is a practical starting point.

For example:

- If the solver is inviscid, `solveAuxiliaryEqn.H` may be reduced or removed.
- If the solver does not need conservative-to-primitive reconstruction, `synchPrimary.H` may become simpler.
- If the solver has a different equation set, `stateResiduals/assembleStageResiduals.H` is usually the main file to rewrite.

---

## 4. Update `Make/files`

The existing `DGCompressibleFoam/Make/files` is simple:

```make
DGCompressibleFoam.C

EXE = $(DG_APPBIN)/DGCompressibleFoam
```

For the new solver, change it to:

```make
MyNewDGFoam.C

EXE = $(DG_APPBIN)/MyNewDGFoam
```

Important points:

- The first line is the main `.C` source file.
- `EXE` controls the final executable name.
- The executable should be written to `$(DG_APPBIN)`.
- Do not use an absolute path.

Correct:

```make
EXE = $(DG_APPBIN)/MyNewDGFoam
```

Avoid:

```make
EXE = /home/user/DGFoam/platforms/linux64GccDPInt32Opt/bin/MyNewDGFoam
```

Using `$(DG_APPBIN)` keeps the solver portable across machines and build modes.

---

## 5. Update `Make/options`

The existing solver links to OpenFOAM libraries and the main DGFoam libraries.

A typical `Make/options` file is:

```make
EXE_INC = \
    -I$(LIB_SRC)/finiteVolume/lnInclude \
    -I$(LIB_SRC)/meshTools/lnInclude \
    -I$(DG_THIRD_PARTY)/boost_1_88_0 \
    -I$(DG_SRC)/mesh/lnInclude \
    -I$(DG_SRC)/math/lnInclude \
    -I$(DG_SRC)/DGCoreFields/lnInclude \
    -I$(DG_SRC)/DGMethod/lnInclude \
    -I$(DG_SRC)/thermophysicalModels/lnInclude

EXE_LIBS = \
    -L$(DG_LIBBIN) \
    -lfiniteVolume \
    -lmeshTools \
    -lDGMesh \
    -lDGCoreFields \
    -lDGMethod \
    -lDGFluidThermophysicalModels
```

For most new compressible DG solvers, keep this file unchanged at first.

Only modify it when the new solver needs another library.

For example, if a new DGFoam library is added:

```make
EXE_INC += \
    -I$(DG_SRC)/myNewLibrary/lnInclude

EXE_LIBS += \
    -lMyNewLibrary
```

Before adding a new include path, check whether the header is already reachable through an existing `lnInclude` directory.

---

## 6. Update the local `Allwmake`

The current `DGCompressibleFoam/Allwmake` builds a local library first, then builds the solver.

Its structure is:

```bash
#!/bin/sh
set -e

APP_ROOT="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)"

cd "$APP_ROOT/derivedFunctionObjects"
wmake libso

cd "$APP_ROOT"
wmake
```

For a copied solver, check whether `derivedFunctionObjects` is still needed.

If the new solver still uses these function objects, keep this step.

If not, the new solver can use a simpler `Allwmake`:

```bash
#!/bin/sh
set -e

APP_ROOT="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)"

echo "==> Building MyNewDGFoam from $APP_ROOT"
cd "$APP_ROOT"
wmake
```

Make sure the script is executable:

```bash
chmod +x Allwmake
```

---

## 7. Update the local `Allwclean`

A simple `Allwclean` can be:

```bash
#!/bin/sh
set -e

APP_ROOT="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)"

cd "$APP_ROOT"
wclean
```

If the solver also builds local libraries, clean them too:

```bash
cd "$APP_ROOT/derivedFunctionObjects"
wclean libso

cd "$APP_ROOT"
wclean
```

Make sure the script is executable:

```bash
chmod +x Allwclean
```

---

## 8. Register the solver in `applications/Allwmake`

To build the solver automatically from the root `Allwmake`, add it to:

```text
applications/Allwmake
```

For example:

```bash
echo "==> Building compressible applications from $APP_ROOT/solvers/compressible/MyNewDGFoam"
"$APP_ROOT/solvers/compressible/MyNewDGFoam/Allwmake"
```

After this, the new solver is built by:

```bash
cd $DG_ROOT
./Allwmake
```

If you only want to build the new solver manually, this registration is optional.

Manual build:

```bash
cd $DG_APP/solvers/compressible/MyNewDGFoam
./Allwmake
```

---

## 9. Main solver file structure

The main solver file should follow the same high-level structure as `DGCompressibleFoam.C`.

A simplified structure is:

```cpp
#include "fvCFD.H"
#include "dgGeomMesh.H"
#include "dgField.H"
#include "dgExpr.H"
#include "dgMath.H"
#include "dgFluxSolverManager.H"
#include "dgTimeDiscretization.H"
#include "dgThermoConservative.H"
#include "dgConvectiveTerm.H"
#include "dgDiffusiveTerm.H"
#include "dgSourceTerm.H"
#include "dgResidual.H"
#include "auxEqnResidual.H"

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    #include "createDGMesh.H"
    #include "createDGFields.H"
    #include "readSolverSettings.H"
    #include "calculateDeltaT.H"

    while (runTime.run())
    {
        ++runTime;

        while (timeDiscretization.loop())
        {
            #include "prepareStageFields.H"
            #include "solveAuxiliaryEqn.H"
            #include "stateResiduals/assembleStageResiduals.H"
            #include "advanceStage.H"
        }

        timeDiscretization.reset();

        #include "calculateDeltaT.H"

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;
    return 0;
}
```

The purpose of this structure is to keep the main file readable.

Each included `.H` file handles one step of the solver algorithm.

---

## 10. Main solver stages

The current solver follows this logic:

```text
1. Create OpenFOAM time database
2. Create OpenFOAM fvMesh
3. Wrap fvMesh into dgGeomMesh
4. Create DG conservative fields
5. Create DG primitive fields
6. Create thermo model
7. Read DG solver settings
8. Create flux solver manager
9. Create time-discretization manager
10. Compute stable deltaT
11. For each time step:
    11.1 For each explicit stage:
        11.1.1 Prepare stage fields
        11.1.2 Update boundary data
        11.1.3 Solve auxiliary gradient equations
        11.1.4 Assemble residuals
        11.1.5 Advance conservative fields
    11.2 Reset time-discretization stage state
    11.3 Recompute deltaT
    11.4 Write fields
```

When adding a new solver, decide which steps remain unchanged and which steps must be rewritten.

Usually unchanged:

- `createTime.H`
- `createMesh.H`
- `createDGMesh.H`
- `readSolverSettings.H`
- `calculateDeltaT.H`, at least initially
- time-discretization stage loop

Usually modified:

- `createDGFields.H`
- `createConservativeFields.H`
- `createPrimaryFields.H`
- `synchConservative.H`
- `synchPrimary.H`
- `solveAuxiliaryEqn.H`
- `stateResiduals/assembleStageResiduals.H`

---

## 11. Creating fields

Field creation is usually split into several files.

### `createDGMesh.H`

This file creates the DG geometry layer on top of the OpenFOAM `fvMesh`.

It should usually remain unchanged unless the new solver needs a different DG geometry initialization.

Typical responsibility:

```text
fvMesh -> dgGeomMesh
```

The DG mesh stores:

- cell type information,
- reference cell data,
- basis functions,
- Gauss points,
- Jacobians,
- face connectivity,
- owner/neighbour relation.

---

### `createDGFields.H`

This file is the high-level field creation file.

It usually includes:

```cpp
#include "createConservativeFields.H"
#include "createPrimaryFields.H"
```

For a new solver, this is where you decide the field groups.

For example, a compressible solver may use:

```text
Conservative fields:
- rho
- rhoU
- rhoE

Primitive fields:
- p
- T
- U
```

An inviscid Euler solver may use the same conservative and primitive fields, but skip viscous auxiliary fields.

A scalar transport DG solver may use only:

```text
Conservative field:
- phi

Auxiliary fields:
- grad(phi), only if diffusion is included
```

---

### `createConservativeFields.H`

This file creates the fields that are advanced by the time-discretization scheme.

For a density-based compressible solver, these are usually:

```text
rho
rhoU
rhoE or E
```

These fields should be registered with the time-discretization manager if they are updated explicitly.

Developer rule:

> Only fields that are true solution unknowns should be advanced in `advanceStage.H`.

Derived fields should be rebuilt from the solution state instead.

---

### `createPrimaryFields.H`

This file creates fields that are useful for fluxes, thermo, and boundary conditions.

Typical examples:

```text
U
p
T
e
mu
kappa
```

These fields are usually derived from the conservative fields.

They should be synchronized after each stage or before residual assembly.

---

## 12. Synchronization files

### `synchConservative.H`

This file updates conservative fields from primitive or intermediate data.

Use it when the solver modifies primitive fields and needs to rebuild conservative variables.

### `synchPrimary.H`

This file updates primitive fields from conservative fields.

For a compressible solver, this usually means:

```text
rho, rhoU, rhoE -> U, p, T, thermo state
```

This step is important because convective fluxes, diffusive fluxes, limiters, artificial diffusion, and boundary conditions often use primitive variables.

### `prepareStageFields.H`

This file prepares the fields used at the current RK/Euler stage.

Typical work:

- copy or reconstruct stage input fields,
- synchronize primitive variables,
- update boundary values,
- reset residual storage,
- prepare limiter or artificial diffusion data.

---

## 13. Boundary condition update

Boundary updates are commonly isolated in:

```text
updateBC.H
```

For a new solver, check which fields need boundary values.

Typical compressible fields:

```text
rho
rhoU
rhoE
U
p
T
```

A common mistake is to update only conservative boundary values but forget primitive boundary values.

This can cause wrong fluxes even if the internal field values look correct.

Recommended order:

```text
1. Synchronize primitive fields from conservative fields
2. Update primitive boundary fields
3. Update conservative boundary fields if needed
4. Assemble face fluxes
```

The exact order depends on how the boundary classes are implemented.

---

## 14. Auxiliary equations

The file:

```text
solveAuxiliaryEqn.H
```

is used for LDG-style auxiliary-gradient projection.

For Navier-Stokes-Fourier, this is needed because viscous stress and heat flux require gradients such as:

```text
grad(U)
grad(T)
```

If the new solver is inviscid, this step can often be removed.

If the new solver has diffusion, this step should be kept or adapted.

Examples:

| Solver type | Auxiliary equation needed? |
|---|---|
| Euler equations | Usually no |
| Navier-Stokes-Fourier | Yes |
| Scalar advection | No |
| Scalar advection-diffusion | Yes |
| Heat equation | Yes |

When modifying this file, check:

- which gradients are needed,
- which fields are projected,
- which boundary values are used,
- whether the projected gradients are stored as `dgField`, `cellGaussField`, or another container.

---

## 15. Residual assembly

The most important file for a new solver is usually:

```text
stateResiduals/assembleStageResiduals.H
```

This file defines the semi-discrete PDE operator.

Conceptually, it builds:

```text
dUdt = residual(U)
```

For a conservation law, the structure is usually:

```text
residual = convective contribution
         + diffusive contribution
         + source contribution
```

In DGFoam, this is usually assembled with modules such as:

```text
dgConvectiveTerm
dgDiffusiveTerm
dgSourceTerm
dgResidual
auxEqnResidual
```

When creating a new solver, start from a minimal residual.

Recommended sequence:

1. Add only the convective term.
2. Run a simple smooth case.
3. Add source terms.
4. Add diffusive terms.
5. Add limiters or artificial diffusion.
6. Add full boundary condition support.

This makes debugging much easier.

---

## 16. Time update

The file:

```text
advanceStage.H
```

applies the explicit time update.

Usually, this file should not contain PDE-specific math.

It should only apply the update managed by:

```text
dgTimeDiscretization
```

A good design rule is:

> PDE physics belongs in residual assembly. Time marching belongs in `advanceStage.H` and `dgTimeDiscretization`.

This separation makes it easier to reuse the same time scheme for different solvers.

---

## 17. Time step calculation

The file:

```text
calculateDeltaT.H
```

computes the explicit time step.

For a compressible solver, this usually depends on:

```text
|U| + a
```

where `a` is the local speed of sound.

For a viscous solver, the time step may also depend on diffusive restrictions.

For a new solver, check whether the existing time-step formula is still valid.

Examples:

| Solver type | Time-step speed scale |
|---|---|
| Compressible Euler | `|U| + a` |
| Compressible Navier-Stokes | convective + viscous restrictions |
| Scalar advection | advection velocity |
| Heat equation | diffusion coefficient |

If the time step is too large, the solver may diverge even if the residual assembly is correct.

---

## 18. Adding a new equation variable

Suppose the new solver adds one extra conservative variable:

```text
rhoY
```

The minimum places to check are:

```text
createConservativeFields.H
createPrimaryFields.H
synchPrimary.H
synchConservative.H
prepareStageFields.H
updateBC.H
solveAuxiliaryEqn.H
stateResiduals/assembleStageResiduals.H
advanceStage.H
calculateDeltaT.H
```

Developer checklist:

- Is the field created with the correct type?
- Is the field read from disk or initialized internally?
- Is the field registered for time update?
- Is the residual storage created?
- Is the boundary condition updated?
- Is the field written to time directories?
- Is the field included in limiters or artificial diffusion if needed?
- Is the field included in parallel communication if needed?

---

## 19. Adding a new solver family

If the new solver belongs to a different family, create a new subdirectory.

Example:

```text
applications/solvers/scalarTransport/DGScalarTransportFoam
```

or:

```text
applications/solvers/incompressible/DGIncompressibleFoam
```

Then add the solver to:

```text
applications/Allwmake
```

Example:

```bash
echo "==> Building scalar transport applications from $APP_ROOT/solvers/scalarTransport/DGScalarTransportFoam"
"$APP_ROOT/solvers/scalarTransport/DGScalarTransportFoam/Allwmake"
```

This keeps the solver tree organized.

---

## 20. Case dictionary requirements

A new solver usually needs case-side dictionaries.

Typical OpenFOAM dictionaries:

```text
system/controlDict
system/fvSchemes
system/fvSolution
constant/polyMesh/
```

DGFoam-specific dictionaries may include:

```text
system/dgSchemes
system/dgSolution
constant/thermophysicalProperties
```

The exact names depend on how the solver reads settings.

When adding a new solver, also create a minimal tutorial case.

Recommended tutorial layout:

```text
tutorials/
└── MyNewDGFoam/
    └── simpleCase/
        ├── 0/
        ├── constant/
        └── system/
```

A tutorial case is important because it becomes the first regression test for the new solver.

---

## 21. Minimal development strategy

When creating a new solver, use the smallest possible case first.

Recommended order:

1. One-dimensional or quasi-one-dimensional mesh.
2. Low polynomial order, for example `p = 0` or `p = 1`.
3. No limiter.
4. No artificial diffusion.
5. Simple boundary conditions.
6. Short runtime.
7. Serial run first.
8. Parallel run only after serial behavior is correct.

This reduces the number of possible error sources.

---

## 22. Build commands

Build only the new solver:

```bash
cd $DG_APP/solvers/compressible/MyNewDGFoam
./Allwmake
```

Build all DGFoam libraries and applications:

```bash
cd $DG_ROOT
./Allwmake
```

Clean only the new solver:

```bash
cd $DG_APP/solvers/compressible/MyNewDGFoam
./Allwclean
```

Clean all DGFoam build outputs:

```bash
cd $DG_ROOT
./Allwclean
```

---

## 23. Run commands

After building, check whether the executable is visible:

```bash
which MyNewDGFoam
```

Expected result:

```text
$DG_APPBIN/MyNewDGFoam
```

Run the solver from a case directory:

```bash
cd /path/to/case
MyNewDGFoam
```

For parallel runs, follow the same OpenFOAM workflow:

```bash
decomposePar
mpirun -np 4 MyNewDGFoam -parallel
reconstructPar
```

Only test parallel mode after the serial case is stable.

---

## 24. Common compile errors

### Main source file not found

Error:

```text
could not open file MyNewDGFoam.C
```

Check:

```text
Make/files
```

The file name in `Make/files` must match the actual source file.

---

### Executable still has old name

Symptom:

```bash
which MyNewDGFoam
```

returns nothing, but `DGCompressibleFoam` still exists.

Check:

```text
Make/files
```

Make sure the executable target is:

```make
EXE = $(DG_APPBIN)/MyNewDGFoam
```

Then rebuild:

```bash
wclean
wmake
```

---

### Header file not found

Example:

```text
fatal error: dgField.H: No such file or directory
```

Possible causes:

- DGFoam environment is not sourced.
- `DG_SRC` is not defined.
- `Make/options` is missing the required `lnInclude` path.
- `wmakeLnInclude` was not run for the relevant library.

Check:

```bash
echo $DG_SRC
ls $DG_SRC/DGCoreFields/lnInclude
```

---

### Library not found during linking

Example:

```text
cannot find -lDGMethod
```

Possible causes:

- DGFoam libraries were not built.
- `DG_LIBBIN` is wrong.
- `Make/options` does not contain `-L$(DG_LIBBIN)`.

Check:

```bash
echo $DG_LIBBIN
ls $DG_LIBBIN
```

Then rebuild from the root:

```bash
cd $DG_ROOT
./Allwmake
```

---

### Runtime shared library error

Example:

```text
error while loading shared libraries: libDGMethod.so
```

Possible causes:

- `LD_LIBRARY_PATH` does not contain `DG_LIBBIN`.
- The environment was not sourced in the current terminal.

Fix:

```bash
source $DG_ROOT/etc/bashrc
```

Then check:

```bash
echo $LD_LIBRARY_PATH | tr ':' '\n' | grep DGFoam
```

---

## 25. Common runtime errors

### Solver diverges at the first step

Possible causes:

- wrong initial fields,
- wrong conservative-to-primitive conversion,
- wrong boundary values,
- time step too large,
- residual sign error,
- negative density or pressure,
- limiter disabled for a discontinuous case.

Recommended debug order:

1. Print min/max of conservative fields.
2. Print min/max of primitive fields.
3. Check boundary values before flux assembly.
4. Reduce `deltaT` manually.
5. Run with `p = 0` or `p = 1`.
6. Disable diffusion or source terms.
7. Add terms back one by one.

---

### Residual is zero

Possible causes:

- residual object was not filled,
- the wrong field was registered,
- flux assembly loop was not called,
- boundary faces were skipped,
- the case is initialized with a uniform steady state.

Debug checks:

- print residual before `advanceStage.H`,
- check number of internal and boundary faces,
- check selected flux solver from `dgSchemes`,
- check whether the residual is reset after assembly by mistake.

---

### Field is written but does not change

Possible causes:

- field is not registered with time-discretization manager,
- residual is not connected to the field,
- `advanceStage.H` updates a different field object,
- primitive field is written but conservative field is advanced.

Debug checks:

- print field min/max before and after `advanceStage.H`,
- check registered fields in `dgTimeDiscretization`,
- check if `synchPrimary.H` overwrites the written field.

---

## 26. Practical checklist for adding a solver

Use this checklist when adding a new solver.

### Directory and build

- [ ] Copy an existing solver directory.
- [ ] Rename the main `.C` file.
- [ ] Update `Make/files`.
- [ ] Check `Make/options`.
- [ ] Update local `Allwmake`.
- [ ] Update local `Allwclean`.
- [ ] Add the solver to `applications/Allwmake` if automatic build is needed.
- [ ] Run `wclean`.
- [ ] Run `wmake` or `./Allwmake`.

### Solver code

- [ ] Update solver description in the file header.
- [ ] Check included DGFoam headers.
- [ ] Create required conservative fields.
- [ ] Create required primitive fields.
- [ ] Register fields for time update.
- [ ] Update boundary condition handling.
- [ ] Update conservative-to-primitive synchronization.
- [ ] Update residual assembly.
- [ ] Update auxiliary equations if diffusion is used.
- [ ] Check time-step calculation.

### Case setup

- [ ] Create a minimal tutorial case.
- [ ] Check `controlDict` application name.
- [ ] Check `dgSchemes`.
- [ ] Check field files in the initial time directory.
- [ ] Run serial first.
- [ ] Compare against a simple expected result.
- [ ] Run parallel after serial validation.

---

## 27. Recommended first new solver types

The easiest new solvers to create from the current structure are:

### Euler-only compressible solver

This is the simplest modification of `DGCompressibleFoam`.

Changes:

- keep conservative and primitive fields,
- keep convective residual,
- remove or disable viscous/diffusive residual,
- remove or simplify auxiliary-gradient projection.

Good for testing:

- Sod shock tube,
- smooth isentropic vortex,
- supersonic wedge without viscosity.

---

### Scalar advection solver

This is useful for testing the DG infrastructure with one equation.

Changes:

- replace compressible conservative fields with one scalar field,
- define a scalar convective flux,
- simplify boundary conditions,
- simplify residual assembly,
- simplify time-step calculation.

Good for testing:

- basis functions,
- face flux assembly,
- limiter behavior,
- time-discretization logic.

---

### Scalar advection-diffusion solver

This is a good intermediate step before more complex viscous systems.

Changes:

- keep one scalar unknown,
- add auxiliary gradient projection,
- add diffusive residual,
- test boundary gradient handling.

Good for testing:

- LDG gradient projection,
- diffusive term assembly,
- Neumann and Dirichlet boundary behavior.

---

## 28. Design rule

When adding a new solver, keep the roles separated:

```text
Main .C file
    Controls execution flow only.

create*.H files
    Create mesh, fields, thermo, managers.

synch*.H files
    Convert between related field representations.

solveAuxiliaryEqn.H
    Computes projected gradients or auxiliary variables.

stateResiduals/assembleStageResiduals.H
    Defines the PDE residual.

advanceStage.H
    Applies the time update.

calculateDeltaT.H
    Computes stable explicit time step.
```

This makes the solver easier to debug and easier to extend later.

It also keeps DGFoam closer to the OpenFOAM style: the main solver file remains short, while implementation details are split into small included files.
