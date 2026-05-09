# Build System

This page explains how DGFoam is built, how the source tree is connected to OpenFOAM, and how the main libraries and applications depend on each other.

DGFoam follows the normal OpenFOAM build style. It uses shell build scripts such as `Allwmake` and `Allwclean`, and each buildable library or application contains a `Make/files` and `Make/options` pair.

---

## 1. Build philosophy

DGFoam is not built as a fully independent C++ project. It is built as an OpenFOAM extension.

This means that DGFoam depends on the OpenFOAM environment being loaded first. After that, the DGFoam environment file defines project-specific paths such as:

```bash
DG_ROOT
DG_SRC
DG_APP
DG_THIRD_PARTY
DG_LIBBIN
DG_APPBIN
```

The important idea is:

```text
OpenFOAM environment
        ↓
DGFoam environment
        ↓
DGFoam libraries
        ↓
DGFoam utilities and solvers
```

The build output also follows the active OpenFOAM build option through `WM_OPTIONS`. For example, if OpenFOAM is currently using an optimized double-precision build, DGFoam libraries and executables are placed under the matching platform directory.

```text
platforms/$WM_OPTIONS/lib
platforms/$WM_OPTIONS/bin
```

---

## 2. Environment setup

Before compiling DGFoam, load OpenFOAM first:

```bash
source /path/to/OpenFOAM/etc/bashrc
```

Then load the DGFoam environment:

```bash
source /path/to/DGFoam/etc/bashrc
```

The DGFoam environment script checks whether the OpenFOAM environment has already been loaded. If `WM_PROJECT_DIR` or `WM_OPTIONS` is missing, the script stops and asks the user to source OpenFOAM first.

After the script is sourced, it adds:

```bash
$DG_LIBBIN
```

to `LD_LIBRARY_PATH`, and:

```bash
$DG_APPBIN
```

to `PATH`.

Therefore, after a successful build, DGFoam applications such as `DGCompressibleFoam` can be called directly from the terminal.

---

## 3. Top-level build scripts

At the root of the repository, DGFoam provides:

```text
Allwmake
Allwclean
```

### `Allwmake`

The root `Allwmake` performs two main steps:

```text
1. Build libraries under src/
2. Build applications under applications/
```

Conceptually:

```bash
$DG_ROOT/src/Allwmake
$DG_ROOT/applications/Allwmake
```

This order is important because applications must be linked against the DGFoam libraries.

### `Allwclean`

The root `Allwclean` performs the reverse operation:

```text
1. Clean applications
2. Clean libraries
```

This is useful when the build tree must be reset completely.

---

## 4. Source library build order

The main source build script is:

```text
src/Allwmake
```

It first creates OpenFOAM-style symbolic include directories using:

```bash
wmakeLnInclude -f .
```

for the main source modules:

```text
src/mesh
src/math
src/DGCoreFields
src/thermophysicalModels
src/DGMethod
```

These `lnInclude` directories allow headers to be included in the standard OpenFOAM way.

After the include links are created, the libraries are built in this order:

```text
1. libDGCoreFields
2. libDGMesh
3. libDGFluidThermophysicalModels
4. libDGMethod
```

The order is not arbitrary. Later libraries depend on symbols and headers from earlier libraries.

A simplified dependency graph is:

```text
DGCoreFields
    ↓
DGMesh
    ↓
DGFluidThermophysicalModels
    ↓
DGMethod
```

In practice, some modules include headers from multiple places, so the dependency graph is not strictly linear. However, the build order above is the safe order used by the project.

---

## 5. Main libraries

### 5.1 `libDGCoreFields`

Source directory:

```text
src/DGCoreFields
```

Output library:

```text
$(DG_LIBBIN)/libDGCoreFields
```

Main responsibility:

```text
DG field data structures
```

This library contains the core field classes used by the DG solver. These classes provide the data containers for basis fields, Gauss fields, and cell/face-related DG field values.

Other modules use this library to store and access DG unknowns and reconstructed quantities.

---

### 5.2 `libDGMesh`

Source directory:

```text
src/mesh
```

Output library:

```text
$(DG_LIBBIN)/libDGMesh
```

Main responsibility:

```text
DG geometric mesh representation
```

This library contains the DG mesh layer built on top of the OpenFOAM mesh. It handles geometric cells, faces, reference cells, reference faces, and mesh tools used by DG field reconstruction and output.

Typical components include:

```text
dgGeomCell
dgGeomFace
dgRefCell
dgRefFace
dgGeomMesh
VTK/Lagrange output tools
```

This library links against `libDGCoreFields`, because mesh objects and field objects are connected in the DG discretization.

---

### 5.3 `libDGFluidThermophysicalModels`

Source directory:

```text
src/thermophysicalModels
```

Output library:

```text
$(DG_LIBBIN)/libDGFluidThermophysicalModels
```

Main responsibility:

```text
Thermodynamic, equation-of-state, energy, and transport models
```

This library contains the thermophysical model layer used by compressible DG solvers.

Typical model groups include:

```text
equation of state
thermodynamic law
energy model
transport law
conservative thermodynamic model
```

Examples of model implementations include:

```text
idealGas
pengRobinson
constantCp
sensibleInternalEnergy
Sutherland
powerVHS
```

This module allows the solver to compute physical quantities such as pressure, temperature, internal energy, viscosity, and thermal conductivity from the conservative DG variables.

---

### 5.4 `libDGMethod`

Source directory:

```text
src/DGMethod
```

Output library:

```text
$(DG_LIBBIN)/libDGMethod
```

Main responsibility:

```text
DG numerical method components
```

This is the main numerical-method library. It contains the reusable building blocks used by the solver.

Important groups include:

```text
Boundary fields
Convective flux solvers
Diffusive flux solvers
Artificial diffusion
Limiters
Troubled-cell detectors
Time discretization schemes
Mass projection
```

Examples of convective flux solvers include:

```text
HLLC
HLLE
AUSM
Roe
Lax-Friedrichs
Central
Exact Toro
```

Examples of time schemes include:

```text
Euler
RK4
SSPRK2
SSPRK3
SSPRK4
```

This library is where most DG algorithm extensions are added.

---

## 6. The `math` module

Source directory:

```text
src/math
```

The `math` module is included through its `lnInclude` directory and used by other libraries. In the current build script, `src/math` is linked with `wmakeLnInclude`, but it is not compiled as a separate `wmake libso` library.

Its role is to provide mathematical support code such as:

```text
basis functions
Gauss integration data
DG field math utilities
operators for cell and face Gauss fields
```

Because this module is heavily included by other libraries, changes in `src/math` can require rebuilding dependent libraries.

A safe rebuild after modifying `src/math` is:

```bash
./Allwclean
./Allwmake
```

For faster development, rebuilding only the affected downstream library may be enough, but a full rebuild is safer when header-only or template-heavy code is changed.

---

## 7. Application build order

The application build script is:

```text
applications/Allwmake
```

It builds utilities first, then the main compressible solver.

The utility build order is:

```text
1. prepareDGDecomposedMesh
2. dgToVTKLagrange
3. convertFoamResultsToDG
4. generateDGInitialFields
```

After that, it builds:

```text
applications/solvers/compressible/DGCompressibleFoam
```

The main solver has its own `Allwmake` script. This script first builds the solver-specific derived function objects as a shared library, then builds the solver executable.

```text
derivedFunctionObjects
        ↓
DGCompressibleFoam
```

---

## 8. Main solver executable

Solver directory:

```text
applications/solvers/compressible/DGCompressibleFoam
```

Executable output:

```text
$(DG_APPBIN)/DGCompressibleFoam
```

Main source file:

```text
DGCompressibleFoam.C
```

The solver links against the DGFoam libraries:

```text
libDGMesh
libDGCoreFields
libDGMethod
libDGFluidThermophysicalModels
```

and OpenFOAM libraries such as:

```text
finiteVolume
meshTools
```

The solver is therefore a relatively thin executable layer. Most reusable logic is kept inside the libraries under `src/`.

---

## 9. `Make/files`

Each buildable directory has a file:

```text
Make/files
```

This file tells `wmake` which source files must be compiled and what the output target is.

For a library, the target normally has the form:

```make
LIB = $(DG_LIBBIN)/libSomeLibrary
```

For an executable, the target normally has the form:

```make
EXE = $(DG_APPBIN)/SomeExecutable
```

Example pattern:

```make
someSourceFile.C

LIB = $(DG_LIBBIN)/libSomeLibrary
```

or:

```make
mainSolver.C

EXE = $(DG_APPBIN)/mainSolver
```

When adding a new `.C` file to a library, it must be added to the corresponding `Make/files`. Otherwise, the file will not be compiled.

---

## 10. `Make/options`

Each buildable directory also has:

```text
Make/options
```

This file controls include paths and link libraries.

A typical `Make/options` contains two important sections:

```make
EXE_INC = \
    -I/path/to/headers

LIB_LIBS = \
    -L/path/to/libs \
    -lsomeLibrary
```

For executables, the link section is commonly named:

```make
EXE_LIBS
```

The include section usually points to:

```text
OpenFOAM lnInclude directories
DGFoam lnInclude directories
thirdPartySources
```

The link section usually points to:

```text
OpenFOAM libraries
DGFoam libraries
```

For example, if a solver uses `dgGeomMesh`, its `Make/options` must include the DG mesh headers and link to `libDGMesh`.

---

## 11. Adding a new library source file

When adding a new implementation file to an existing library, the normal steps are:

```text
1. Place the .C and .H files in the correct source module.
2. Add the .C file to Make/files.
3. Make sure the header is reachable through lnInclude.
4. Add any required include path to Make/options.
5. Add any required linked library to Make/options.
6. Rebuild the affected library.
```

Example:

```bash
cd $DG_SRC/DGMethod
wmake libso
```

If the new code changes headers used by other modules, rebuild downstream modules or run a full rebuild:

```bash
cd $DG_ROOT
./Allwclean
./Allwmake
```

---

## 12. Adding a new solver

A new solver should normally be placed under:

```text
applications/solvers
```

For example:

```text
applications/solvers/compressible/MyNewDGSolver
```

A minimal solver directory should contain:

```text
MyNewDGSolver.C
Make/files
Make/options
```

The `Make/files` file should define the executable target:

```make
MyNewDGSolver.C

EXE = $(DG_APPBIN)/MyNewDGSolver
```

The `Make/options` file should include the required OpenFOAM and DGFoam headers and link against the required libraries.

After that, add the new solver build command to the appropriate `Allwmake` script.

---

## 13. Adding a new utility

Utilities are placed under:

```text
applications/utilities
```

A utility is built similarly to a solver:

```text
utilityName.C
Make/files
Make/options
```

The executable should be installed to:

```text
$(DG_APPBIN)
```

After adding the utility, update:

```text
applications/Allwmake
applications/Allwclean
```

so it is built and cleaned together with the rest of DGFoam.

---

## 14. Adding a new boundary condition or numerical model

Most reusable numerical models should be added to:

```text
src/DGMethod
```

For example:

```text
src/DGMethod/dgBoundaryFields
src/DGMethod/dgFluxSolvers
src/DGMethod/dgLimiters
src/DGMethod/dgTimeDiscretization
```

The general steps are:

```text
1. Add the new class files.
2. Register the class if it uses OpenFOAM-style runtime selection.
3. Add the .C file to src/DGMethod/Make/files.
4. Check include paths in src/DGMethod/Make/options.
5. Rebuild libDGMethod.
6. Rebuild the solver if needed.
```

Typical commands:

```bash
cd $DG_SRC/DGMethod
wmake libso

cd $DG_APP/solvers/compressible/DGCompressibleFoam
wmake
```

If the model is loaded dynamically at runtime, make sure the required library is available in `LD_LIBRARY_PATH`.

---

## 15. Cleaning the build

To clean the whole project:

```bash
cd $DG_ROOT
./Allwclean
```

This cleans applications first and libraries afterward.

To clean only applications:

```bash
cd $DG_APP
./Allwclean
```

To clean only source libraries:

```bash
cd $DG_SRC
./Allwclean
```

The source clean script also removes generated `lnInclude` directories from the main source modules.

---

## 16. Common build commands

### Full build

```bash
cd $DG_ROOT
./Allwmake
```

### Full clean and rebuild

```bash
cd $DG_ROOT
./Allwclean
./Allwmake
```

### Rebuild one library

```bash
cd $DG_SRC/DGMethod
wmake libso
```

### Rebuild the main solver

```bash
cd $DG_APP/solvers/compressible/DGCompressibleFoam
wmake
```

### Rebuild solver-specific function objects

```bash
cd $DG_APP/solvers/compressible/DGCompressibleFoam/derivedFunctionObjects
wmake libso
```

---

## 17. Typical build problems

### OpenFOAM environment is not loaded

Symptom:

```text
WM_PROJECT_DIR is missing
WM_OPTIONS is missing
```

Fix:

```bash
source /path/to/OpenFOAM/etc/bashrc
source $DG_ROOT/etc/bashrc
```

---

### DGFoam executable cannot be found

Symptom:

```text
DGCompressibleFoam: command not found
```

Possible causes:

```text
$DG_APPBIN is not in PATH
DGFoam environment was not sourced
The solver was not built successfully
```

Fix:

```bash
source $DG_ROOT/etc/bashrc
echo $DG_APPBIN
ls $DG_APPBIN
```

---

### Shared library cannot be loaded

Symptom:

```text
error while loading shared libraries
```

Possible causes:

```text
$DG_LIBBIN is not in LD_LIBRARY_PATH
DGFoam environment was not sourced
The required library was not built
```

Fix:

```bash
source $DG_ROOT/etc/bashrc
echo $LD_LIBRARY_PATH
ls $DG_LIBBIN
```

---

### Header file cannot be found

Possible causes:

```text
lnInclude was not generated
The include path is missing in Make/options
The header is in a directory not covered by wmakeLnInclude
```

Fix:

```bash
cd $DG_SRC
./Allwmake
```

or manually regenerate links for one module:

```bash
cd $DG_SRC/DGMethod
wmakeLnInclude -f .
```

Then check the corresponding `Make/options`.

---

### Undefined reference during linking

Possible causes:

```text
The .C file was not added to Make/files
The required library was not added to LIB_LIBS or EXE_LIBS
The libraries are linked in an unsuitable order
A downstream library was not rebuilt after an API change
```

Fix:

```text
1. Check Make/files.
2. Check Make/options.
3. Rebuild the library that owns the missing symbol.
4. Rebuild the dependent solver or utility.
```

---

## 18. Recommended development workflow

For small changes inside one `.C` file:

```bash
cd affected/module
wmake libso
```

or, for a solver:

```bash
cd solver/directory
wmake
```

For changes in headers, templates, inline functions, basis functions, or field classes:

```bash
cd $DG_ROOT
./Allwclean
./Allwmake
```

For adding a new model under `DGMethod`:

```bash
cd $DG_SRC/DGMethod
wmake libso

cd $DG_APP/solvers/compressible/DGCompressibleFoam
wmake
```

For changes in low-level mesh or field classes, a full rebuild is recommended because many modules may depend on those headers.

---

## 19. Summary

The DGFoam build system is organized around OpenFOAM's `wmake` workflow.

The main build chain is:

```text
source OpenFOAM
source DGFoam/etc/bashrc
./Allwmake
```

The main library chain is:

```text
libDGCoreFields
    ↓
libDGMesh
    ↓
libDGFluidThermophysicalModels
    ↓
libDGMethod
    ↓
DGCompressibleFoam
```

The most important files for developers are:

```text
Allwmake
Allwclean
Make/files
Make/options
etc/bashrc
```

Understanding these files is enough to add new source files, new utilities, new solvers, and new numerical models to DGFoam.
