# Environment Variables

This page explains the environment variables used by DGFoam.

The main setup file is:

```bash
etc/bashrc
```

DGFoam follows the OpenFOAM build environment. OpenFOAM must be loaded first, then DGFoam adds its own source paths, library paths, and executable paths.

---

## 1. Purpose

The DGFoam environment setup has three main purposes:

1. Define where the DGFoam source code is located.
2. Define where compiled libraries and executables are written.
3. Add DGFoam libraries and applications to the shell search paths.

Without this setup, `wmake` may not find DGFoam headers, the linker may not find DGFoam libraries, and the shell may not find DGFoam executables.

---

## 2. Loading order

The recommended loading order is:

```bash
source /path/to/OpenFOAM/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

DGFoam requires the OpenFOAM environment to be active. In particular, it expects:

```bash
WM_PROJECT_DIR
WM_OPTIONS
WM_COMPILE_OPTION
```

If OpenFOAM is not loaded, `etc/bashrc` stops and prints an error.

---

## 3. Main environment file

The main DGFoam environment file is:

```bash
$DG_ROOT/etc/bashrc
```

This file detects the DGFoam root directory automatically from the location of the script itself.

For example, if the file is located at:

```bash
/home/user/DGFoam/etc/bashrc
```

then:

```bash
DG_ROOT=/home/user/DGFoam
```

This avoids hard-coding the DGFoam path manually.

---

## 4. Main DGFoam variables

### `DG_ROOT`

Root directory of DGFoam.

```bash
DG_ROOT=/path/to/DGFoam
```

This is the top-level directory that contains:

```text
applications/
src/
etc/
test/
doc/
Allwmake
Allwclean
```

Most other DGFoam paths are built from `DG_ROOT`.

---

### `DG_SRC`

Source directory of DGFoam libraries.

```bash
DG_SRC=$DG_ROOT/src
```

Typical subdirectories are:

```text
src/mesh
src/math
src/DGCoreFields
src/DGMethod
src/thermophysicalModels
```

This variable is used heavily in `Make/options`.

Example:

```make
-I$(DG_SRC)/mesh/lnInclude
-I$(DG_SRC)/DGCoreFields/lnInclude
-I$(DG_SRC)/DGMethod/lnInclude
```

When adding a new module, use `$(DG_SRC)` instead of an absolute path.

---

### `DG_APP`

Application directory of DGFoam.

```bash
DG_APP=$DG_ROOT/applications
```

This directory contains solvers and utilities.

Typical layout:

```text
applications/
├── solvers/
│   └── compressible/
│       └── DGCompressibleFoam/
└── utilities/
    ├── prepareDGDecomposedMesh/
    ├── dgToVTKLagrange/
    ├── convertFoamResultsToDG/
    └── generateDGInitialFields/
```

---

### `DGFOAM_TUTORIALS`

Tutorial cases directory.

```bash
DGFOAM_TUTORIALS=$DG_ROOT/tutorials
```

Use this variable when copying or referencing tutorial cases without hard-coded absolute paths.

Example:

```bash
cp -r $DGFOAM_TUTORIALS/DGCompressibleFoam/forwardStep "$FOAM_RUN/"
```

---

### `DG_THIRD_PARTY`

Third-party source directory.

```bash
DG_THIRD_PARTY=$DG_ROOT/thirdPartySources
```

In the current source tree, this is used for external headers such as Boost.

Example from `Make/options`:

```make
-I$(DG_THIRD_PARTY)/boost_1_88_0
```

---

### `DG_LIBBIN`

Output directory for compiled DGFoam libraries.

```bash
DG_LIBBIN=$DG_ROOT/platforms/$WM_OPTIONS/lib
```

Example:

```bash
$DG_ROOT/platforms/linux64GccDPInt32Opt/lib
```

DGFoam libraries such as the following are written here:

```text
libDGMesh.so
libDGCoreFields.so
libDGMethod.so
libDGFluidThermophysicalModels.so
```

The exact directory depends on `WM_OPTIONS`, which is inherited from OpenFOAM. Therefore, optimized and debug builds are separated automatically.

---

### `DG_APPBIN`

Output directory for compiled DGFoam applications.

```bash
DG_APPBIN=$DG_ROOT/platforms/$WM_OPTIONS/bin
```

Example:

```bash
$DG_ROOT/platforms/linux64GccDPInt32Opt/bin
```

Executables such as the following are written here:

```text
DGCompressibleFoam
prepareDGDecomposedMesh
dgToVTKLagrange
convertFoamResultsToDG
generateDGInitialFields
```

`etc/bashrc` adds this directory to `PATH`, so the executables can be called directly from a case directory.

---

## 5. OpenFOAM variables used by DGFoam

DGFoam does not define the OpenFOAM build architecture itself. It inherits this from OpenFOAM.

| Variable | Meaning |
|---|---|
| `WM_PROJECT_DIR` | Root directory of the loaded OpenFOAM installation |
| `WM_OPTIONS` | Full build option string |
| `WM_COMPILE_OPTION` | Compile mode, usually `Opt` or `Debug` |
| `FOAM_SRC` or `LIB_SRC` | OpenFOAM source directory used in `Make/options` |

For example, if OpenFOAM is loaded in optimized mode, `WM_OPTIONS` may look like:

```bash
linux64GccDPInt32Opt
```

Then DGFoam libraries are written to:

```bash
$DG_ROOT/platforms/linux64GccDPInt32Opt/lib
```

---

## 6. Library path setup

`etc/bashrc` adds:

```bash
$DG_LIBBIN
```

to:

```bash
LD_LIBRARY_PATH
```

This is required at runtime because executables link against DGFoam shared libraries.

If `LD_LIBRARY_PATH` does not contain `DG_LIBBIN`, the executable may compile successfully but fail at runtime with an error similar to:

```text
error while loading shared libraries: libDGMethod.so: cannot open shared object file
```

---

## 7. Executable path setup

`etc/bashrc` adds:

```bash
$DG_APPBIN
```

to:

```bash
PATH
```

This allows running DGFoam applications directly:

```bash
DGCompressibleFoam
dgToVTKLagrange
prepareDGDecomposedMesh
```

Without this path, the shell may print:

```text
command not found: DGCompressibleFoam
```

---

## 8. Helper scripts

The `etc/` directory also contains helper scripts for switching between optimized and debug environments.

Current helper scripts are:

```text
etc/use-opt.sh
etc/use-debug.sh
etc/use-openfoam-opt.sh
etc/use-openfoam-debug.sh
```

### `use-opt.sh`

This script loads OpenFOAM in optimized mode and then loads DGFoam.

Conceptually, it does:

```bash
source OpenFOAM/etc/bashrc WM_COMPILE_OPTION=Opt
source DGFoam/etc/bashrc
```

Typical usage:

```bash
source $DG_ROOT/etc/use-opt.sh
```

### `use-debug.sh`

This script loads OpenFOAM in debug mode and then loads DGFoam.

Conceptually, it does:

```bash
source OpenFOAM/etc/bashrc WM_COMPILE_OPTION=Debug
source DGFoam/etc/bashrc
```

Typical usage:

```bash
source $DG_ROOT/etc/use-debug.sh
```

Use debug mode when checking segmentation faults, tracing construction/destruction, or using `gdb`. Debug builds are slower than optimized builds.

### `use-openfoam-opt.sh`

This script loads only OpenFOAM in optimized mode. It does not load the DGFoam environment.

### `use-openfoam-debug.sh`

This script loads only OpenFOAM in debug mode. It does not load the DGFoam environment.

---

## 9. Selecting the OpenFOAM installation

The helper scripts try to locate OpenFOAM in this order:

1. Use `DG_OPENFOAM_BASHRC` if it is defined.
2. Use the currently loaded OpenFOAM environment if `WM_PROJECT_DIR` is defined.
3. Try a default relative path:

```bash
$DG_ROOT/../OpenFOAM-v2412/etc/bashrc
```

For a custom OpenFOAM location, define:

```bash
export DG_OPENFOAM_BASHRC=/path/to/OpenFOAM-v2412/etc/bashrc
```

Then run:

```bash
source /path/to/DGFoam/etc/use-opt.sh
```

or:

```bash
source /path/to/DGFoam/etc/use-debug.sh
```

---

## 10. Recommended setup in `.bashrc`

A simple setup is:

```bash
source /path/to/OpenFOAM-v2412/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

A more flexible setup is:

```bash
export DG_OPENFOAM_BASHRC=/path/to/OpenFOAM-v2412/etc/bashrc
source /path/to/DGFoam/etc/use-opt.sh
```

For daily development, using `use-opt.sh` and `use-debug.sh` is convenient because the selected compile mode is explicit.

---

## 11. Checking the current environment

After sourcing DGFoam, check:

```bash
echo $DG_ROOT
echo $DG_SRC
echo $DG_APP
echo $DG_LIBBIN
echo $DG_APPBIN
echo $WM_OPTIONS
echo $WM_COMPILE_OPTION
```

Check whether the executable path is active:

```bash
which DGCompressibleFoam
```

Expected result:

```bash
/path/to/DGFoam/platforms/<WM_OPTIONS>/bin/DGCompressibleFoam
```

Check whether the library path is active:

```bash
echo $LD_LIBRARY_PATH | tr ':' '\n' | grep DGFoam
```

Expected result should contain:

```bash
/path/to/DGFoam/platforms/<WM_OPTIONS>/lib
```

---

## 12. Relation with `Make/options`

DGFoam `Make/options` files use the environment variables to avoid hard-coded paths.

Example include paths:

```make
-I$(DG_SRC)/mesh/lnInclude
-I$(DG_SRC)/math/lnInclude
-I$(DG_SRC)/DGCoreFields/lnInclude
-I$(DG_SRC)/DGMethod/lnInclude
-I$(DG_SRC)/thermophysicalModels/lnInclude
-I$(DG_THIRD_PARTY)/boost_1_88_0
```

Example library path:

```make
-L$(DG_LIBBIN)
```

Example linked libraries:

```make
-lDGMesh
-lDGCoreFields
-lDGMethod
-lDGFluidThermophysicalModels
```

Because of this, the environment must be loaded before running `wmake`.

---

## 13. Relation with `Allwmake`

The top-level build script uses `DG_ROOT` to build libraries and applications.

The main flow is:

```text
Allwmake
├── src/Allwmake
└── applications/Allwmake
```

The source build script creates `lnInclude` directories and builds the main DGFoam libraries.

The application build script then builds utilities and solvers.

This order is important because applications link against the libraries built under:

```bash
$DG_LIBBIN
```

---

## 14. Switching between optimized and debug builds

Optimized and debug builds should be treated as separate build modes.

For optimized mode:

```bash
source $DG_ROOT/etc/use-opt.sh
./Allwmake
```

For debug mode:

```bash
source $DG_ROOT/etc/use-debug.sh
./Allwmake
```

The output directories are different because `WM_OPTIONS` is different. This avoids mixing optimized and debug object files in the same directory.

---

## 15. Common problems

### OpenFOAM is not loaded

Error:

```text
Error: OpenFOAM environment is not loaded.
```

Cause:

`WM_PROJECT_DIR` or `WM_OPTIONS` is missing.

Fix:

```bash
source /path/to/OpenFOAM/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

or:

```bash
source /path/to/DGFoam/etc/use-opt.sh
```

### DGFoam executable is not found

Error:

```text
DGCompressibleFoam: command not found
```

Possible causes:

- DGFoam environment was not sourced.
- The solver was not built.
- `DG_APPBIN` is not in `PATH`.

Check:

```bash
echo $DG_APPBIN
echo $PATH | tr ':' '\n' | grep "$DG_APPBIN"
ls $DG_APPBIN
```

### DGFoam library is not found at runtime

Error:

```text
error while loading shared libraries: libDGMethod.so
```

Possible causes:

- `DG_LIBBIN` is not in `LD_LIBRARY_PATH`.
- Libraries were built in another `WM_OPTIONS` mode.
- The environment was changed after building.

Check:

```bash
echo $DG_LIBBIN
echo $LD_LIBRARY_PATH | tr ':' '\n' | grep "$DG_LIBBIN"
ls $DG_LIBBIN
```

### Header file is not found during compilation

Example error:

```text
fatal error: dgMesh.H: No such file or directory
```

Possible causes:

- `wmakeLnInclude` has not been run.
- `DG_SRC` is not defined.
- `Make/options` does not include the required `lnInclude` directory.

Fix:

```bash
source $DG_ROOT/etc/bashrc
./Allwmake
```

or manually:

```bash
cd $DG_SRC/mesh
wmakeLnInclude -f .
```

Then check `Make/options`.

### Mixing debug and optimized builds

Symptom:

- strange linker errors,
- old symbols are used,
- executable runs but behavior does not match the latest code.

Cause:

The code was built in one OpenFOAM mode, but the current shell is using another mode.

Check:

```bash
echo $WM_OPTIONS
echo $DG_LIBBIN
echo $DG_APPBIN
```

Fix:

```bash
./Allwclean
source $DG_ROOT/etc/use-opt.sh
./Allwmake
```

or for debug:

```bash
./Allwclean
source $DG_ROOT/etc/use-debug.sh
./Allwmake
```

---

## 16. Developer notes

When adding a new source module, avoid absolute paths.

Use:

```make
-I$(DG_SRC)/newModule/lnInclude
-L$(DG_LIBBIN)
```

Do not use:

```make
-I/home/user/DGFoam/src/newModule/lnInclude
-L/home/user/DGFoam/platforms/linux64GccDPInt32Opt/lib
```

This keeps the code portable across machines and across build modes.

When adding a new application, write the executable target to:

```make
EXE = $(DG_APPBIN)/myNewSolver
```

When adding a new library, write the library target to:

```make
LIB = $(DG_LIBBIN)/libMyNewLibrary
```

This is consistent with the rest of DGFoam.

---

## 17. Minimal checklist before building

Before running `wmake` or `Allwmake`, check:

```bash
echo $WM_PROJECT_DIR
echo $WM_OPTIONS
echo $DG_ROOT
echo $DG_SRC
echo $DG_LIBBIN
echo $DG_APPBIN
```

Then build:

```bash
./Allwmake
```

After building, check:

```bash
ls $DG_LIBBIN
ls $DG_APPBIN
which DGCompressibleFoam
```

If all checks pass, the DGFoam environment is ready.
