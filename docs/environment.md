# Environment Setup

This page explains how to load the DGFoam environment.

DGFoam is developed on top of **OpenFOAM**, so the OpenFOAM environment must be loaded first.  
After that, the DGFoam environment file can be sourced to define DGFoam-specific paths and make DGFoam libraries and applications available in the terminal.

---

## 1. Required sourcing order

The correct order is:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

For example:

```bash
source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc
source ~/OpenFOAM/DGFoam/etc/bashrc
```

The first command loads the OpenFOAM environment.  
The second command loads the DGFoam environment.

This order is important because DGFoam depends on OpenFOAM libraries, OpenFOAM environment variables, and the OpenFOAM `wmake` build system.

---

## 2. Source OpenFOAM first

Before using DGFoam, source the OpenFOAM environment:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

Example:

```bash
source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc
```

Check that OpenFOAM is loaded:

```bash
foamVersion
```

You can also check whether the OpenFOAM build system is available:

```bash
wmake -help
```

If these commands work, the OpenFOAM environment is ready.

---

## 3. Source DGFoam

After sourcing OpenFOAM, source the DGFoam environment file:

```bash
source /path/to/DGFoam/etc/bashrc
```

Example:

```bash
source ~/OpenFOAM/DGFoam/etc/bashrc
```

This file defines the DGFoam environment variables and updates the paths required to find DGFoam libraries and executables.

---

## 4. DGFoam environment variables

The DGFoam environment file defines several variables used by the build system and runtime environment.

| Variable | Meaning |
|---|---|
| `DG_ROOT` | Root directory of the DGFoam repository |
| `DG_SRC` | Source-code directory of DGFoam |
| `DG_APP` | Application directory of DGFoam |
| `DGFOAM_TUTORIALS` | Tutorial cases directory |
| `DG_THIRD_PARTY` | Third-party source directory used by DGFoam |
| `DG_LIBBIN` | Directory for compiled DGFoam libraries |
| `DG_APPBIN` | Directory for compiled DGFoam applications |

These variables allow DGFoam scripts, libraries, and applications to refer to repository locations without using hard-coded absolute paths.

---

## 5. Library and executable paths

After sourcing `etc/bashrc`, DGFoam updates the environment so that the terminal can find DGFoam libraries and executables.

Conceptually, the setup does the following:

```text
DGFoam libraries     -> added to library search path
DGFoam applications  -> added to executable search path
```

This allows DGFoam solvers to be run directly from the terminal after compilation.

For example, if a solver is compiled into the DGFoam application binary directory, the shell can find it without requiring the full path.

---

## 6. Recommended workflow

For each new terminal session, use the following workflow:

```bash
# 1. Source OpenFOAM
source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc

# 2. Source DGFoam
source ~/OpenFOAM/DGFoam/etc/bashrc

# 3. Go to DGFoam
cd ~/OpenFOAM/DGFoam

# 4. Compile or run DGFoam
./AllwmakeCPU
```

If DGFoam has already been compiled, you only need to source OpenFOAM and DGFoam before running DGFoam cases.

---

## 7. Add sourcing commands to `.bashrc`

If you do not want to source OpenFOAM and DGFoam manually every time, you can add the commands to your shell configuration file.

For example:

```bash
echo 'source ~/OpenFOAM/OpenFOAM-v2412/etc/bashrc' >> ~/.bashrc
echo 'source ~/OpenFOAM/DGFoam/etc/bashrc' >> ~/.bashrc
```

Then reload `.bashrc`:

```bash
source ~/.bashrc
```

After this, OpenFOAM and DGFoam will be loaded automatically when opening a new terminal.

> Note: This is convenient, but it also means that this OpenFOAM and DGFoam version will always be loaded by default.

---

## 8. Check the environment

After sourcing OpenFOAM and DGFoam, you can check the environment variables:

```bash
echo $DG_ROOT
echo $DG_SRC
echo $DG_APP
echo $DG_LIBBIN
echo $DG_APPBIN
```

You can also check whether OpenFOAM is active:

```bash
foamVersion
```

If these commands return valid paths and version information, the environment is loaded correctly.

---

## 9. Common problems

### `foamVersion: command not found`

This means OpenFOAM has not been sourced correctly.

Run:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

Then check again:

```bash
foamVersion
```

---

### `wmake: command not found`

This means the OpenFOAM build environment is not available.

Source OpenFOAM again:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
```

Then check:

```bash
wmake -help
```

---

### DGFoam solver command not found

This usually means the DGFoam environment has not been sourced, or DGFoam has not been compiled yet.

First, source DGFoam:

```bash
source /path/to/DGFoam/etc/bashrc
```

Then compile DGFoam if needed:

```bash
cd /path/to/DGFoam
./AllwmakeCPU
```

---

### DGFoam library not found at runtime

This usually means the DGFoam library path has not been added to the environment.

Source OpenFOAM and DGFoam again:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

Then run the solver again.

---

## 10. Summary

The most important point is the sourcing order:

```bash
source /path/to/OpenFOAM/OpenFOAM-vXXXX/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

OpenFOAM must be loaded first because DGFoam depends on OpenFOAM.  
DGFoam is loaded second to add DGFoam-specific paths, libraries, and applications.
